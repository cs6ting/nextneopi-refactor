"""Preserve both sides of a committed partial for second-round competition.

Install after endpoint_stream and before round_order. This optional adapter
runs only in a private worker. It observes the winning placements of incomplete
first-round products, never retries a failed pair or alters the competition.
"""

from collections import Counter


def ordered(projection, engine):
    """Retain target identity across ordering, including duplicate sequences."""
    rows = []
    for n, target in enumerate(projection.targets):
        evidence = tuple(
            engine.Evidence(h.kind, h.gene, h.alignment.score, h.alignment.r0)
            for h in target.hits
        )
        rows.append((n, target.seq, evidence))
    targets = tuple(projection.targets[n] for n, _ in engine.order_targets(rows))
    for n, target in enumerate(targets):
        if target.overlap is not None:
            return targets, n
    return None


class Reentry:
    def __init__(self, stream, query, normalize, linear):
        self.stream = stream
        self.query = query
        self.normalize = normalize
        self.linear = linear
        self.stats = Counter()

    def bind(self, token, roles, targets, center):
        """Rebuild V/J hits from the same ordered query used at commitment.

        Preserve C evidence already projected onto surviving targets. The next
        overlap needs a new marker, so discard the old marker after ordering.
        """
        flanks = self.stream.flanks
        variables, joining, v, j = self.query(tuple(t.seq for t in targets))
        if (
            not v
            or not j
            or v[0] not in variables[center]
            or j[0] not in joining[center]
        ):
            self.stats["missing_center"] += 1
            return None
        refreshed = []
        for n, t in enumerate(targets):
            hits = []
            for kind, genes, lane in (("V", v, variables[n]), ("J", j, joining[n])):
                for gene in genes:
                    h = lane.get(gene)
                    if h is None:
                        continue
                    if kind in self.linear and ("D" in h.path or "I" in h.path):
                        h = self.normalize(gene, h, t.seq)
                    hits.append(flanks.Hit(kind, gene.name, h, gene.sequence))
            hits.extend(h for h in t.hits if h.kind == "C")
            refreshed.append(flanks.Target(t.seq, t.quality, tuple(hits)))
        self.stats["restored"] += 1
        self.stats["multi_target"] += len(refreshed) > 1
        return flanks.Context(token, tuple(refreshed), {kind: center for kind in roles})

    def project(self, plan, target):
        s = self.stream
        try:
            p = s.intervals.project_placement(
                plan,
                s.contexts,
                flanks=s.flanks,
                assembly=s.fr.assembly_core,
                minimum=s.fr.guard.cap,
                cap=s.preset.max_partial_quality,
                fallback=s.rebind.placement if s.active.method != "alignment" else None,
                choose=lambda kind, leaders: min(leaders),
            )
        except (s.flanks.Unresolved, s.flanks.Conflict, s.fr.assembly_core.Conflict):
            self.stats["unresolved"] += 1
        else:
            t = p.central
            if (t.seq, t.quality, t.overlap) == (
                target.seq,
                target.quality,
                target.overlap,
            ):
                result = ordered(p, s.rebind.core)
                if result is not None:
                    return result
                self.stats["unordered"] += 1
            else:
                self.stats["mismatch"] += 1
        # A legacy suffix join may have been reconciled from mate quality.
        # In that case only the actual committed target is justified.
        self.stats["singleton_fallback"] += 1
        return (s.flanks.Target(target.seq, target.quality),), 0

    def preserve(self, pending, plan):
        bundle, _, _, _ = pending
        self.stats["pending"] += 1
        if bundle.ids != (plan.donor.source, plan.query.source):
            raise RuntimeError("Winning placement and first-round product disagree")
        roles = bundle.roles()
        if not roles:
            self.stats["terminal"] += 1
            return
        (target,) = bundle.targets
        targets, center = self.project(plan, target)
        context = self.bind(bundle.ids, roles, targets, center)
        if context is not None:
            self.stream.contexts[bundle.ids] = context

    def edge_rows(self, pending, peers):
        """Supplement the numeric-only queue for products with a physical edge."""
        for bundle, _, vg, jg in pending:
            if bundle.ids not in self.stream.contexts:
                continue
            for kind, index in bundle.roles().items():
                t = bundle.targets[index]
                if kind == "V":
                    edge, anchor, gene = t.v_end, t.begin, vg
                else:
                    edge, anchor, gene = t.j_begin, t.end, jg
                if edge is None or anchor is not None:
                    continue
                if kind == "J":
                    points = [None] * 20
                    points[9], points[11], points[16], points[18] = (
                        t.begin,
                        t.v_end,
                        t.j_begin,
                        t.end,
                    )
                    peers[bundle.ids, kind, t.seq] = points
                self.stats["edge_queue_" + kind] += 1
                yield (
                    bundle.ids,
                    bundle.chain,
                    kind,
                    t.seq,
                    t.quality,
                    edge,
                    gene,
                    None,
                    0,
                )

    def install(self):
        stream = self.stream
        if stream.round or getattr(stream, "reentry", None) is not None:
            raise ValueError("Install once before competition")
        stream.reentry = self
        controller = self

        class Recording:
            def __init__(self, index, owner):
                self.index = index
                self.owner = owner

            def __getattr__(self, name):
                return getattr(self.index, name)

            def resolve(self, query, decide):
                n = len(self.owner.pending)
                plan = self.index.resolve(query, decide)
                if len(self.owner.pending) != n:
                    if plan is None or len(self.owner.pending) != n + 1:
                        raise RuntimeError("Unexpected pending transition")
                    controller.preserve(self.owner.pending[-1], plan)
                return plan

        class Preserved(stream.fr.Adapter):
            def pair(self, parts, used, locate, genes=None, breaks=None, *, peers):
                if stream.round:
                    extra = list(controller.edge_rows(self.pending, peers))
                    if extra:
                        parts = extra + list(parts)
                    return super().pair(parts, used, locate, genes, breaks, peers=peers)
                factory = stream.factory
                stream.factory = lambda donors, cfg: Recording(
                    factory(donors, cfg), self
                )
                try:
                    return super().pair(parts, used, locate, genes, breaks, peers=peers)
                finally:
                    stream.factory = factory

        stream.fr.Adapter = Preserved
        return self


def attach(stream, *, assembly_realign, normalize_hits, paired_filter):
    survey = stream.rebind.survey
    rules = tuple(assembly_realign.Rule.read(stream.preset, survey, k) for k in "VJ")
    linear = tuple(k for k in "VJ" if survey.pan.read_rules[k].scoring[3] is None)

    def query(targets):
        return assembly_realign.query(
            targets,
            stream.rebind.rng,
            survey.search,
            stream.rebind.scope,
            survey=survey,
            edges=paired_filter,
            rules=rules,
        )

    return Reentry(stream, query, normalize_hits._normalize, linear).install()
