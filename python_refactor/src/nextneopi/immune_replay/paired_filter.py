"""Paired V/J filtering for the ordered, two-orientation alignment replay.

The same generator drives ordinary and forced searches. The two edge extensions
are deterministic dynamic programs and consume no seeds. The public factory
wraps an existing search engine without changing its single-target methods.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from nextneopi import immune_seeded_alignment as kernel
from nextneopi.immune_seed_fast import mapper_seed_positions


@dataclass(frozen=True, slots=True)
class Cutoff:
    minimum: int
    relative: float
    limit: int

    def floor(self, top: int) -> int:
        return max(
            self.minimum, int(kernel.float32(top * kernel.float32(self.relative)))
        )


@dataclass(frozen=True, slots=True)
class FilterRules:
    variable: Cutoff
    joining: Cutoff
    tolerance: int
    window: int
    edge_v: int
    edge_j: int
    chimera: int
    allow_chimeras: bool
    smart: bool
    first_is_v: bool
    distances: tuple[int, int]

    @classmethod
    def from_profile(cls, preset, reads):
        opt = dict(preset.external_parameters)

        def option(field):
            return opt["align.parameters." + field]

        def threshold(kind):
            prefix = kind + "Parameters."
            return Cutoff(
                *(
                    option(prefix + k)
                    for k in ("minSumScore", "relativeMinScore", "maxHits")
                )
            )

        edge = preset.v_edge_realign_min_score
        return cls(
            threshold("v"),
            threshold("j"),
            preset.alignment_boundary_tolerance,
            preset.vj_overlap_window,
            edge if edge > 0 else reads["V"].minimum_score,
            reads["J"].minimum_score,
            option("minChimeraDetectionScore"),
            option("allowChimeras"),
            option("smartForceEdgeAlignments"),
            option("libraryStructure") == "R1V",
            (
                option("vParameters.parameters.mapperMinSeedsDistance"),
                option("vParameters.parameters.mapperMaxSeedsDistance"),
            ),
        )


def force_sides(left, right, size):
    """Inspect the whole union before applying the paired score/count cutoffs."""
    first = second = False
    for gene in left.keys() & right.keys():
        ends = left[gene].q1 == size
        begins = right[gene].q0 == 0
        first |= begins and not ends
        second |= ends and not begins
    return first, second


def separate(left, right, kind, minimum):
    """Drop the less advanced unshared end. Input dictionaries belong to this query."""
    if not left or not right or not left.keys().isdisjoint(right):
        return False
    if any(
        all(hit.score <= minimum for hit in group.values()) for group in (left, right)
    ):
        return False
    lhit, rhit = next(iter(left.values())), next(iter(right.values()))
    drop_left = lhit.r1 <= rhit.r1 if kind == "V" else lhit.r0 > rhit.r0
    (left if drop_left else right).clear()
    return True


def ranked_pairs(left, right, cutoff):
    """Sum both ends for each gene, then apply the inclusive score floor and cap."""
    rows = []
    for gene in dict.fromkeys((*left, *right)):
        a, b = left.get(gene), right.get(gene)
        total = (a.score if a is not None else 0) + (b.score if b is not None else 0)
        rows.append((gene, a, b, total))
    if not rows:
        return []
    rows.sort(key=lambda r: -r[3])
    floor = cutoff.floor(rows[0][3])
    return [r for r in rows[: cutoff.limit] if r[3] >= floor]


def _chains(gene):
    chains = getattr(gene, "chains", None)
    if chains:
        return chains
    return ("TRA", "TRD") if gene.chain == "TRAD" else (gene.chain,)


def _scope(rows):
    return {chain for gene, *_ in rows for chain in _chains(gene)}


def compatible(variable, joining):
    common = _scope(variable) & _scope(joining)
    if not common:
        return variable, joining
    return (
        [x for x in variable if not common.isdisjoint(_chains(x[0]))],
        [x for x in joining if not common.isdisjoint(_chains(x[0]))],
    )


@lru_cache(maxsize=2048)
def _prefix(ref, query, gap):
    """Free prefix on the reference, mandatory first base on the query.

    Use the full matrix. Row-major iteration and strict improvement select the
    first maximum. Traceback prefers diagonal, deletion, then insertion.
    """
    rows = [[j * gap for j in range(len(query) + 1)]]
    best = end_r = end_q = 0
    for i, base in enumerate(ref, 1):
        previous = rows[-1]
        row = [0]
        for j, letter in enumerate(query, 1):
            value = max(
                previous[j - 1] + kernel.scoring(base, letter),
                max(previous[j], row[-1]) + gap,
            )
            if value > best:
                best, end_r, end_q = value, i, j
            row.append(value)
        rows.append(row)
    i, j = end_r, end_q
    path = []
    while j:
        if i and rows[i][j] == rows[i - 1][j - 1] + kernel.scoring(
            ref[i - 1], query[j - 1]
        ):
            i -= 1
            j -= 1
            path.append("=" if ref[i] == query[j] else "X")
        elif i and rows[i][j] == rows[i - 1][j] + gap:
            i -= 1
            path.append("D")
        else:
            j -= 1
            path.append("I")
    return kernel.Alignment(i, end_r, 0, end_q, "".join(reversed(path)), best)


def joining_suffix(reference, target, start, gap):
    """Place an unsupported J on the left read, constrained by its best V."""
    if not 0 <= start <= len(target) or gap >= 0:
        raise ValueError("Invalid suffix origin or gap")
    h = _prefix(reference[::-1], target[start:][::-1], gap)
    return kernel.Alignment(
        len(reference) - h.r1,
        len(reference) - h.r0,
        len(target) - h.q1,
        len(target),
        h.path[::-1],
        h.score,
    )


@dataclass(frozen=True, slots=True)
class VariableEdge(kernel.Alignment):
    """Use absolute alignment coordinates as well as the legacy FR3 offset."""

    reference_end: int
    anchor: int | None

    @property
    def end(self):
        return self.q1


def variable_prefix(gene, target, origin, gap):
    h = _prefix(gene.sequence[origin:], target, gap)
    anchor = None
    if gene.anchor is not None and h.r0 <= gene.anchor - origin < h.r1:
        anchor = kernel._query_position(h, gene.anchor - origin)
    return VariableEdge(
        origin + h.r0, origin + h.r1, 0, h.q1, h.path, h.score, h.r1, anchor
    )


class _Edges(dict):
    """Carry the corresponding left target through the existing engine contract."""

    def __init__(self, left):
        super().__init__()
        self.left = left


def _fixed_right(sequence, rng, survey, rules, bounded):
    """Apply a fresh mapper pass with neither V flank allowed to float."""
    seeds = mapper_seed_positions(sequence, 0, rng, *rules.distances)
    limits = survey.pan.read_rules["V"]
    hits = []
    for item in survey.val.mappers["V"].map(sequence, seeds, 0):
        gene = survey.val.segments["V"][item.ref_id]
        hit = bounded(gene.sequence, sequence, item.anchors, 0, kernel)
        if hit.score >= limits.minimum_score:
            hits.append((gene, hit))
    if not hits:
        return {}
    hits.sort(key=lambda pair: -pair[1].score)
    floor = kernel.float32(hits[0][1].score * kernel.float32(limits.relative_score))
    if len(hits) > limits.max_hits:
        floor = max(floor, hits[limits.max_hits - 1][1].score)
    return {s: h for s, h in hits if h.score >= floor}


def paired_engine(
    base, survey, preset, *, bounded=None, on_force=None, fixed_search=None
):
    """Construct a drop-in Engine for search.replay after initializing the mapper.

    base is an engine class, survey is the initialized alignment backend.
    on_force(side, position, length, results) observes only the extra V calls.
    Unlike initial mapper calls, these are internal to combine_variable.
    """
    if bounded is None:
        from .bounded_path import align_bounded as bounded
    if fixed_search is None:
        # Custom pre-indexed backends can provide the fixed-flank operation
        # directly. The native seed index requires its own fixed score pass.
        if isinstance(survey.val.mappers["V"], kernel._CandidateMapper):
            from .fixed_edge import fixed_right as fixed_search
        else:
            fixed_search = _fixed_right
    rules = FilterRules.from_profile(preset, survey.pan.read_rules)

    class PairedEngine(base):
        def _repeat_v(self, seq, side, rng):
            before = self.position(rng)
            if side:
                # V already has a fixed left flank in this RNA profile.
                hits = dict(super().search("paired", "V", seq, 0, len(seq), rng, None))
            else:
                hits = fixed_search(seq, rng, survey, rules, bounded)
            if on_force is not None:
                on_force(side, before, len(seq), tuple(hits.items()))
            return hits

        def search(self, phase, kind, seq, begin, end, rng, allowed):
            if phase == "paired" and kind == "V" and rules.first_is_v and self._first:
                self._first = False
                return list(
                    fixed_search(seq[:end], rng, survey, rules, bounded).items()
                )
            return super().search(phase, kind, seq, begin, end, rng, allowed)

        _first = True

        def combine_variable(self, targets, hits, rng):
            self._first = True
            left, right = map(dict, hits)
            first, second = (False, False)
            if rules.smart and not rules.first_is_v:
                first, second = force_sides(left, right, len(targets[0]))
                if first:
                    left = self._repeat_v(targets[0], 0, rng)
                if second:
                    right = self._repeat_v(targets[1], 1, rng)
            split = separate(left, right, "V", rules.chimera)
            edges = _Edges(targets[0])
            for gene, hit in left.items():
                if gene in right or hit.q1 < len(targets[0]) - rules.tolerance:
                    continue
                start = survey.fr3.get(gene, -1)
                if start < 0:
                    continue
                extension = variable_prefix(gene, targets[1], start, survey.gap)
                if extension.score >= rules.edge_v:
                    edges[gene] = extension
                    right[gene] = extension
            return (
                ranked_pairs(left, right, rules.variable),
                edges,
                (first, second, split),
            )

        def mask(self, kind, hits):
            if kind != "J" or not hits or len(hits[0]) != 4:
                return super().mask(kind, hits)
            if rules.allow_chimeras:
                return None
            indexed = survey.val.joining_by_chain
            return set().union(*(indexed.get(c, ()) for c in _scope(hits))) or None

        def combine_joining(self, v, edge, flags, groups):
            left, right = map(dict, groups)
            split = separate(left, right, "J", rules.chimera)
            top = v[0][1] if v else None
            start = max(0, top.q1 - rules.window) if top else 0
            for gene, hit in right.items():
                if gene in left or hit.q0 > rules.tolerance:
                    continue
                extension = joining_suffix(gene.sequence, edge.left, start, survey.gap)
                if extension.score >= rules.edge_j:
                    left[gene] = extension
            j = ranked_pairs(left, right, rules.joining)
            if not rules.allow_chimeras:
                v, j = compatible(v, j)
            return v, j, edge, (*flags, split)

    return PairedEngine()
