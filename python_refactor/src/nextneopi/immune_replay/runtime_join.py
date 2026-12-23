"""Assemble oriented RNA partials in source order, without external run state."""

from __future__ import annotations

from functools import lru_cache
from typing import NamedTuple

from . import (
    assembly,
    assembly_projection,
    assembly_realign,
    competition,
    d_projection,
    endpoint_reentry,
    fallback_query,
    fallback_target,
    intervals,
    joint_competition,
    normalize_hits,
    paired_direct,
    paired_filter,
    paired_projection,
    projection,
    round_order,
    runtime_constant,
    runtime_join_order,
    sequence_fallback,
    target_engine,
)

try:
    from numba import njit
except ImportError:
    _search = sequence_fallback._search
else:
    _search = njit(nogil=True)(sequence_fallback._search)


class _Projected:
    """Bind sequence-only scoring to one assembler without replacing module globals."""

    placement = staticmethod(paired_projection.placement)
    Projection = paired_projection.Projection
    Unresolved = paired_projection.Unresolved

    @staticmethod
    def _merge(a, b, delta, kind, limit, cap, marker=None):
        hit = paired_projection._merge(a, b, int(delta), kind, limit, cap, marker)
        if hit is not None and isinstance(delta, sequence_fallback.Offset):
            return hit._replace(score=delta.score)
        return hit


class _Source(NamedTuple):
    left: tuple | None
    right: tuple | None
    genes: frozenset


def _members(i):
    return i if isinstance(i, tuple) else (i,)


def _fragment(row, genes):
    chain = row[1]
    chains = ("TRA", "TRD") if chain == "TRAD" else (chain,)
    return competition.Fragment(row[0], row[3], row[5], frozenset(chains), genes)


def _input(role, context):
    selected = {}
    for row in role.parts:
        source, _, kind, seq, quality, edge, *_ = row
        if source != role.source or kind not in ("V", "J"):
            raise ValueError("Invalid partial source")
        if edge is None or kind in selected:
            continue
        if kind not in context.positions:
            raise ValueError("No corresponding target for the selected role")
        t = context.targets[context.positions[kind]]
        if (seq, quality) != (t.seq, t.quality):
            raise ValueError("Stale role target or quality")
        selected[kind] = row
    return _Source(selected.get("V"), selected.get("J"), role.genes)


def _annotations(result, center, constant=()):
    """Scores follow the retained V/J rank across all ordered targets."""
    variables, joining, v, j = result
    scores = tuple(
        (kind, gene.name, int(sum(lane[gene].score for lane in lanes if gene in lane)))
        for kind, genes, lanes in (("V", v, variables), ("J", j, joining))
        for gene in genes
    )
    spans = tuple(
        (kind, gene.name, lane[gene].r0, lane[gene].r1)
        for kind, genes, lanes in (("V", v, variables), ("J", j, joining))
        for gene in genes
        for lane in lanes
        if gene in lane
    )
    return scores + constant, joining[center][j[0]].q1, spans


def _read_paths(result, center, *, extra=None):
    """Retain paths on the junction and first mate, or one further target."""
    variables, joining, v, j = result
    mate = 0 if center else 1
    indices = (center, mate) if extra is None else (extra,)
    return tuple(
        (kind, gene.name, index == center, h.r0, h.r1, h.q0, h.q1, h.path)
        for kind, genes, lanes in (("V", v, variables), ("J", j, joining))
        for gene in genes
        for index, lane in enumerate(lanes)
        if index in indices and (h := lane.get(gene)) is not None
    )


class _Assembler:
    flanks = paired_projection

    def __init__(self, panel, preset, search, evidence=None):
        from nextneopi.immune_clonotypes import _align

        self.preset = preset
        self.evidence = evidence
        annotate = evidence is not None
        self.cfg = joint_competition.limits(competition, preset)
        params = dict(preset.external_parameters)
        prefix = "assemblePartial.parameters."
        self.identity = params[prefix + "minimalAlignmentMergeIdentity"]
        self.minimum = params[prefix + "mergerParameters.minimalOverlap"]
        if params[prefix + "mergerParameters.minimalMatchQualitySum"] != 0:
            raise ValueError("Unsupported minimum partial match quality sum")
        self.contexts = {}
        self.fallback = fallback_query.Queries(fallback_target)
        self.locate = d_projection.build(
            panel.segments.values(), panel.read_rules["D"], _align
        )
        rebind = search.rebind
        survey = rebind.survey
        rules = tuple(assembly_realign.Rule.read(preset, survey, k) for k in "VJ")
        linear = tuple(k for k in "VJ" if survey.pan.read_rules[k].scoring[3] is None)

        annotate_c = annotate and "C" in survey.pan.read_rules

        def query(seqs, observe=None):
            return assembly_realign.query(
                seqs,
                rebind.rng,
                survey.search,
                rebind.scope,
                survey=survey,
                edges=paired_filter,
                rules=rules,
                observe=observe,
            )

        @lru_cache(maxsize=60000)
        def realign(seqs, center):
            constant = ()

            def capture(variables, joining, rng):
                nonlocal constant
                constant = runtime_constant.joined(
                    survey, seqs, variables, joining, rng
                )

            result = query(seqs, capture if annotate_c else None)
            hit = assembly_projection.project(
                seqs,
                center,
                result,
                paired_direct.boundary,
                normalize_hits=normalize_hits,
                linear=linear,
            )
            if not annotate or not hit:
                return hit, None
            return hit, (
                *_annotations(result, center, constant),
                _read_paths(result, center),
                tuple(
                    (index, paths)
                    for index in range(len(seqs))
                    if index not in (center, 0 if center else 1)
                    and (paths := _read_paths(result, center, extra=index))
                ),
            )

        self.realign = realign
        self.reentry = endpoint_reentry.Reentry(
            self, query, normalize_hits._normalize, linear
        )

    def _offset(self, first, second):
        return sequence_fallback.placement(
            first.seq,
            second.seq,
            self.minimum,
            self.preset.minimum_partial_identity,
            search=_search,
        )

    def _project(self, plan):
        return intervals.project_placement(
            plan,
            self.contexts,
            flanks=_Projected,
            assembly=assembly,
            minimum=self.identity,
            cap=self.preset.max_partial_quality,
            fallback=self._offset,
            choose=lambda kind, leaders: min(leaders),
        )

    def _targets(self, plan, l, r):
        """Perform a cheap exact join only for two anchored single targets."""
        standard = plan.shift >= 0 and plan.stop == len(plan.donor.bases)
        if (
            standard
            and l[7] is not None
            and r[7] is not None
            and len(self.contexts[l[0]].targets)
            == len(self.contexts[r[0]].targets)
            == 1
        ):
            n = plan.width
            seq = l[3] + r[3][n:]
            if not seq[l[7] : plan.shift + r[7]]:
                return None
            cap = self.preset.max_partial_quality
            qual = (
                l[4][:-n]
                + bytes(
                    min(cap, a + b) for a, b in zip(l[4][-n:], r[4][:n], strict=True)
                )
                + r[4][n:]
            )
            t = paired_projection.Target(seq, qual, overlap=(plan.start, plan.stop))
            return (t,), 0
        # This also handles physical edges without a CDR3 boundary, containment
        # and negative shifts. Auxiliary targets can survive on either side.
        return endpoint_reentry.ordered(self._project(plan), target_engine)

    def _pending(self, plan, bundle, hit, ordered, center):
        roles = bundle.roles()
        if not roles:
            return None
        t = bundle.targets[0]
        # The fast path aligned one exact union. Recover projected constant
        # evidence only for the rare products that will enter a second pass.
        if len(ordered) == 1 and not ordered[0].hits:
            try:
                p = self._project(plan)
            except (
                paired_projection.Unresolved,
                paired_projection.Conflict,
                assembly.Conflict,
            ):
                p = None
            if p is not None and (p.central.seq, p.central.quality) == (
                t.seq,
                t.quality,
            ):
                ordered = (p.central,)
        token = bundle.ids
        context = self.reentry.bind(token, roles, ordered, center)
        if context is None:
            return None
        self.contexts[token] = context
        left = right = None
        if "V" in roles:
            left = (
                token,
                bundle.chain,
                "V",
                t.seq,
                t.quality,
                t.v_end,
                hit[0],
                t.begin,
                0,
            )
        if "J" in roles:
            right = (
                token,
                bundle.chain,
                "J",
                t.seq,
                t.quality,
                t.j_begin,
                hit[1],
                t.end,
                0,
            )
        return _Source(left, right, frozenset(hit[8]))

    def _decide(self, plan, sources, output, pending):
        outcome = competition.Outcome
        i, j = plan.donor.source, plan.query.source
        l, r = sources[i].left, sources[j].right
        try:
            result = self._targets(plan, l, r)
        except (paired_projection.Conflict, assembly.Conflict):
            return outcome.RETRY
        except paired_projection.Unresolved:
            return outcome.RELEASE
        if result is None:
            return outcome.RELEASE
        ordered, center = result
        hit, annotation = self.realign(tuple(t.seq for t in ordered), center)
        if not hit:
            return outcome.RELEASE
        vgene, jgene, x, y, begin, end, vtrim, jtrim, _ = hit
        c = ordered[center]
        t = assembly.Target(
            c.seq,
            c.quality,
            x if vtrim else None,
            y if jtrim else None,
            begin,
            end,
            c.overlap,
        )
        chain = r[1]
        a, b = self.locate(chain, t.seq[x:y])
        if not projection.n_covered(
            t,
            x,
            y,
            (x + a, x + b),
            minimum=self.preset.minimum_n_overlap,
            share=self.preset.minimum_n_overlap_share,
        ):
            return outcome.RELEASE
        ids = _members(i) + _members(j)
        if t.cdr:
            if annotation is not None:
                # Qualities belong to this observation, not to the cached
                # alignment of possibly identical sequence strings.
                mate = next((u for n, u in enumerate(ordered) if n != center), None)
                evidence = (
                    t.seq,
                    bytes(t.quality),
                    begin,
                    mate.seq if mate is not None else "",
                    bytes(mate.quality) if mate is not None else b"",
                    annotation[0],
                    annotation[1],
                    annotation[2],
                    annotation[3],
                )
                if annotation[4]:
                    # Cache paths but fetch the qualities from this product.
                    # An additional V or J can vote even when its target
                    # lies between the other mate and the junction.
                    others = tuple(
                        (index, ordered[index].seq, bytes(ordered[index].quality), paths)
                        for index, paths in annotation[4]
                    )
                    evidence += ((center, others),)
                self.evidence[ids] = evidence
            output.append(
                (
                    ids,
                    chain,
                    t.seq[begin:end],
                    t.quality[begin:end],
                    (x - begin, y - begin),
                    (("V", vgene), ("J", jgene)),
                    False,
                )
            )
        elif pending is not None:
            bundle = assembly.Bundle(ids, chain, (t,))
            restored = self._pending(plan, bundle, hit, ordered, center)
            if restored is not None:
                pending[ids] = restored
        return outcome.COMMIT

    def _pass(self, sources, *, first):
        index = competition.Competition(
            (
                _fragment(s.left, s.genes)
                for s in sources.values()
                if s.left is not None
            ),
            self.cfg,
        )
        queue = (
            round_order._Capture(index, runtime_join_order, live=True)
            if first
            else index
        )
        output = []
        pending = {} if first else None

        def decide(plan):
            return self._decide(plan, sources, output, pending)

        for s in sources.values():
            if s.right is not None:
                q = self.fallback.fragment(_fragment(s.right, s.genes))
                queue.resolve(q, decide)
        if not first:
            return output, None

        schedule = queue.schedule(sources)
        remaining = {}
        for token in schedule.ranks:
            if token in pending:
                remaining[token] = pending[token]
            elif token in sources:
                remaining[token] = sources[token]
        return output, remaining

    def run(self, parts):
        sources = {}
        for role, ctx in parts:
            if not role.parts or ctx is None or ctx.source != role.source:
                raise ValueError(
                    "Expected oriented partial roles and matching contexts"
                )
            if role.source in sources:
                raise ValueError("Each partial source must appear once")
            role, ctx = self.fallback.augment(role, ctx)
            self.contexts[role.source] = ctx
            sources[role.source] = _input(role, ctx)
        first, remaining = self._pass(sources, first=True)
        second, _ = self._pass(remaining, first=False)
        return first, second


def assemble(parts, panel, preset, search, evidence=None):
    """Return complete assembly rows grouped by pass, in receiver order.

    Inputs must be unique (role, context) pairs in FASTQ order. The caller
    applies the single-target C threshold before handing the evidence over.
    No input role, context, module hook, or search configuration is modified.
    If supplied, evidence[ids] receives (sequence, quality, CDR3 start,
    first other sequence or "", first other quality or b"", V/J/C scores,
    exclusive J alignment end, V/J reference spans, read paths). Only complete products
    are recorded.
    """
    if not parts:
        return [], []
    worker = _Assembler(panel, preset, search, evidence)
    try:
        return worker.run(parts)
    finally:
        worker.realign.cache_clear()
        worker.locate.cache_clear()
        worker.contexts.clear()
