"""Run one source-ordered seed competition per partial assembly round.

Install only inside a private validation worker. Uses an existing ActiveMap
for reference projection and post-merge re-alignment. No input files are read.
"""


def limits(competition, preset):
    params = dict(preset.external_parameters)
    return competition.Limits(
        seed=preset.partial_seed_length,
        offset=params["assemblePartial.parameters.kOffset"],
        minimum_overlap=preset.minimum_partial_overlap,
        max_donors=params["assemblePartial.parameters.maxLeftParts"],
        max_matches=params["assemblePartial.parameters.maxLeftMatches"],
        allow_chimeras=params["align.parameters.allowChimeras"],
    )


def unique(rows, events, side):
    # The native lookup takes only the first qualifying target on each side.
    result = {}
    for row in rows:
        (i,), *_ = row
        if i in result:
            events["duplicate_" + side] += 1
        else:
            result[i] = row
    return result


class Stream:
    def __init__(
        self,
        active,
        *,
        fr,
        contexts,
        flanks,
        intervals,
        competition,
        preset,
        rebind,
        break_policy="release",
        factory=None,
        first_only=False,
    ):
        if break_policy not in ("release", "realign"):
            raise ValueError("Unknown long-indel policy")
        self.active = active
        self.fr = fr
        self.contexts = contexts
        self.flanks = flanks
        self.intervals = intervals
        self.core = competition
        self.cfg = limits(competition, preset)
        self.preset = preset
        self.rebind = rebind
        self.factory = factory or competition.Competition
        self.break_policy = break_policy
        self.first_only = first_only
        self.prior = active.compete
        self.events = active.events
        self.round = 0

    def project(self, plan, left, right, peers):
        k = plan.width
        i, r = plan.donor.source, plan.query.source
        normal = plan.shift >= 0 and plan.stop == len(plan.donor.bases)
        if normal:
            projected = self.active.probe(left, right, k)
            if projected is False:
                raise self.flanks.Conflict("shared reference")
            if projected is not None:
                return projected
            if i in peers.downstream or r in peers.upstream:
                return self.fr.project_both(left, right, k, peers)
            return None
        self.events["negative" if plan.shift < 0 else "contained"] += 1
        projected = self.intervals.project_placement(
            plan,
            self.contexts,
            flanks=self.flanks,
            assembly=self.fr.assembly_core,
            minimum=self.fr.guard.cap,
            cap=self.preset.max_partial_quality,
            fallback=self.rebind.placement
            if self.active.method != "alignment"
            else None,
            choose=lambda kind, leaders: min(leaders),
        )
        ordered = projected.ordered(self.rebind.core)
        if ordered is None:
            raise self.flanks.Unresolved("no ordered center")
        if len(ordered[0]) > 1 and self.active.method != "central":
            self.active.gather[i, r, k] = ordered
        t = projected.central
        return self.fr.Target(t.seq, t.quality, overlap=t.overlap)

    def candidates(self, left, right, locate, emit, genes=None, breaks=None, *, peers):
        self.round += 1
        if self.first_only and self.round > 1:
            return self.prior(left, right, locate, emit, genes, breaks, peers=peers)
        events = self.events
        donors = unique(left, events, "V")
        queries = unique(right, events, "J")
        names = genes or {}
        outcome = self.core.Outcome
        retry, release, commit = outcome.RETRY, outcome.RELEASE, outcome.COMMIT

        def fragment(row):
            (i,), ch, seq, _, edge = row
            chains = ("TRA", "TRD") if ch == "TRAD" else (ch,)
            return self.core.Fragment(
                i, seq, edge, frozenset(chains), names.get((i,), frozenset())
            )

        stream = self.factory((fragment(row) for row in donors.values()), self.cfg)

        def choose(plan):
            i, r, k = plan.donor.source, plan.query.source, plan.width
            li, _, v, va, ve = donors[i]
            ri, ch, j, a, b = queries[r]
            l = peers.active[i, "V", v]
            q = peers.active[r, "J", j]
            key = i, r, k
            events["attempts"] += 1
            normal = plan.shift >= 0 and plan.stop == len(v)
            if normal and len(v) - ve + b - k < -6:
                events["broader_seed"] += 1
            try:
                try:
                    target = self.project(plan, l, q, peers)
                except (self.flanks.Conflict, self.fr.assembly_core.Conflict):
                    events["retry"] += 1
                    return retry
                except self.flanks.Unresolved:
                    events["unresolved_release"] += 1
                    return release
                if target is None:
                    mates = peers.get((i, "V", v))
                    if mates and not self.fr.c.mate_compatible(
                        mates, peers[r, "J", j], v, j, k
                    ):
                        events["mate_retry"] += 1
                        return retry
                    if not peers.accepts(donors[i], ri, j, k, a) and not peers.rescue(
                        donors[i], ri, j, k, a
                    ):
                        events["aux_retry"] += 1
                        return retry
                if breaks and ((li, "V") in breaks or (ri, "J") in breaks):
                    events["long_gap"] += 1
                    if self.break_policy == "release":
                        events["break_release"] += 1
                        return release
                if target is not None:
                    peers.rebound[key] = target
                # Nonstandard placements are validated solely on the projected
                # center. Do not fabricate an anchor to force a suffix join.
                cdr = (v + j[k:])[va : plan.shift + a] if normal else None
                if not emit(li, ri, ch, v, j, va, ve, a, b, k, cdr):
                    events["validation_release"] += 1
                    return release
                events["committed"] += 1
                if not normal:
                    events["nonstandard_commit"] += 1
                return commit
            finally:
                peers.rebound.pop(key, None)
                self.active.gather.pop(key, None)

        for row in queries.values():
            stream.resolve(fragment(row), choose)
        events["truncated_rounds"] += int(stream.truncated)


def make_adapter(original, fr):
    """Consume an already-projected center *before* the legacy suffix check.

    The existing adapter tries to reconstruct a suffix and a CDR3 from the
    two old targets before reading peers.rebound. A negative shift or a fully
    contained query cannot be passed through that suffix-only precondition.
    """
    base = fr.flank_run

    class Projected(original):
        def pair(self, parts, used, locate, genes=None, breaks=None, *, peers):
            if self.mode != "both":
                raise ValueError("Expected the full two-flank validation adapter")
            active = [row for row in parts if row[0] not in used]
            if self.pending:
                genes = dict(genes or {})
                extra = []
                for bundle, names, vg, jg in self.pending:
                    token = bundle.ids
                    genes[token,] = frozenset(names)
                    for kind, index in bundle.roles().items():
                        t = bundle.targets[index]
                        if kind == "V":
                            anchor, edge, gene = t.begin, t.v_end, vg
                        else:
                            anchor, edge, gene = t.end, t.j_begin, jg
                        if anchor is None or edge is None:
                            self.stats["unrepresentable"] += 1
                            continue
                        if kind == "J":
                            points = [None] * 20
                            points[9], points[11], points[16], points[18] = (
                                t.begin,
                                t.v_end,
                                t.j_begin,
                                t.end,
                            )
                            peers[token, "J", t.seq] = points
                        extra.append(
                            (
                                token,
                                bundle.chain,
                                kind,
                                t.seq,
                                t.quality,
                                edge,
                                gene,
                                anchor,
                                0,
                            )
                        )
                active = extra + active
                peers = fr.guard.accepted(active)(peers, active)
                self.stats["queued"] += len(extra)
            self.pending = []
            lookup = {(r[0], r[2], r[3]): r for r in active}
            peers.mode = self.mode
            peers.active = lookup
            peers.rebound = {}
            state = base.Round()
            output = []
            stage = len(self.rounds) + 1

            def rows(side):
                return [
                    ((i,), ch, s, anchor, edge)
                    for i, ch, kind, s, _, edge, _, anchor, _ in active
                    if kind == side
                ]

            def emit(li, ri, ch, v, j, va, ve, a, b, k, cdr):
                i, r = li[0], ri[0]
                projected = peers.rebound.pop((i, r, k), None)
                if projected is not None:
                    self.stats["projected"] += 1
                    seq, q, marker = projected.seq, projected.quality, projected.overlap
                else:
                    if not cdr:
                        return False
                    left, right = lookup[i, "V", v], lookup[r, "J", j]
                    joined = base.combine(
                        fr.Target(v, left[4]), fr.Target(j, right[4]), k
                    )
                    stop = len(v) - k + a
                    quality = base.add_mate_quality(
                        peers, i, r, v, j, cdr, joined.quality[va:stop]
                    )
                    cdr, quality = peers.reconcile(r, cdr, quality)
                    seq = joined.seq[:va] + cdr + joined.seq[stop:]
                    q = joined.quality[:va] + quality + joined.quality[stop:]
                    marker = joined.overlap
                hit = self.mapping[seq] if seq in self.mapping else fr.observe.bind(seq)
                if not hit:
                    self.stats["missing"] += 1
                    return False
                vg, jg, x, y, begin, end, vtrim, jtrim, names = hit
                if x is None or y is None:
                    self.stats["missing"] += 1
                    return False
                target = fr.Target(
                    seq,
                    q,
                    x if vtrim else None,
                    y if jtrim else None,
                    begin,
                    end,
                    marker,
                )
                lo, hi = locate(ch, seq[x:y])
                if not fr.flank.n_covered(target, x, y, (x + lo, x + hi)):
                    self.stats["uncovered"] += 1
                    return False
                sources = base.members(i) + base.members(r)
                bundle = base.Bundle(sources, ch, (target,))
                state.commit(bundle)
                if len(sources) > 2:
                    self.stats["multi"] += 1
                if not target.cdr:
                    for role in bundle.roles():
                        self.stats["partial_" + str(stage) + role] += 1
                    self.pending.append((bundle, names, vg, jg))
                    return True
                output.append(
                    (
                        sources,
                        ch,
                        seq[begin:end],
                        q[begin:end],
                        (x - begin, y - begin),
                        (("V", vg), ("J", jg)),
                        False,
                    )
                )
                if len(sources) > 2:
                    self.stats["multi_cdr"] += 1
                return True

            fr.c.project(rows("V"), rows("J"), locate, emit, genes, breaks, peers=peers)
            used.update(state.consumed)
            self.rounds.append((len(state.accepted), len(output)))
            return output

    return Projected


def attach(active, **options):
    """Bind within a private worker immediately after assembly_adapter.install."""
    stream = Stream(active, **options)
    active.compete = stream.candidates
    stream.fr.candidates = active.dispatch
    stream.fr.Adapter = make_adapter(stream.fr.Adapter, stream.fr)
    return stream
