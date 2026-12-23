"""Multi-target assembly-time V/J replay, opt-in for the dualpath adapter.

Searches share the target-bundle seed. Adjacent extensions then use deterministic
DP at the mapper's absolute thresholds, before applying the combined hit limits.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from nextneopi.immune_seeded_alignment import float32, scoring

from .search import search_joining


@dataclass(frozen=True)
class Rule:
    minimum: int
    relative: float
    maximum: int

    @classmethod
    def read(cls, preset, survey, kind):
        parameters = dict(preset.external_parameters)
        stem = f"align.parameters.{kind.lower()}Parameters."
        return cls(
            int(survey.pan.read_rules[kind].minimum_score),
            parameters[stem + "relativeMinScore"],
            parameters[stem + "maxHits"],
        )


def ranked(lanes, rule=None):
    """Rank by combined score. Compare against the floating-point relative limit."""
    scores = {}
    for lane in lanes:
        for gene, h in lane.items():
            scores[gene] = scores.get(gene, 0) + h.score
    order = sorted(scores, key=lambda s: (-scores[s], s.name))
    if rule is None or not order:
        return tuple(order)
    floor = float32(float32(scores[order[0]]) * float32(rule.relative))
    return tuple(s for s in order[: rule.maximum] if scores[s] >= floor)


def query(targets, start_rng, search, scope, *, survey, edges, rules, observe=None):
    """Search the entire ordered bundle, independently of the central target.

    The V/J sweep bounds are captured before extending either end. The V sweep
    extends onto the next target's prefix. The J sweep extends onto the previous
    target's suffix with the newly ranked V winner as the left boundary.
    An optional observer sees the original V/J hits after the last seed draw
    and before any adjacent-target extension.
    """
    if not targets:
        raise ValueError("missing targets")
    vr, jr = rules
    rng = start_rng(*targets)
    variables = [dict(search("V", seq, rng, 0, None)) for seq in targets]
    v = ranked(variables)
    joining = [{} for _ in targets]
    if not v:
        return variables, joining, (), ()
    last_v = max(i for i, lane in enumerate(variables) if lane)
    allowed = scope(v)
    for side in range(last_v, len(targets)):
        parent = variables[side].get(v[0])
        start = parent.q1 if parent else 0
        target = targets[side]

        def prefix(begin, end, seq=target):
            return list(search("J", seq[:end], rng, begin, allowed).items())

        joining[side] = dict(search_joining(start, len(target), prefix))
    j = ranked(joining)
    if not j:
        return variables, joining, ranked(variables, vr), ()

    if observe is not None:
        observe(variables, joining, rng)

    first_j = next(i for i, lane in enumerate(joining) if lane)
    match = scoring("A", "A")
    for side in range(1, first_j + 1):
        hit = joining[side].get(j[0])
        if hit is None or hit.q0 < vr.minimum // match:
            continue
        for gene in v:
            if gene in variables[side] or gene not in variables[side - 1]:
                continue
            origin = survey.fr3.get(gene, -1)
            if origin < 0:
                continue
            ext = edges.variable_prefix(
                gene, targets[side][: hit.q0], origin, survey.gap
            )
            if ext.score >= vr.minimum:
                variables[side][gene] = ext
    v = ranked(variables, vr)

    for side in range(last_v, len(targets) - 1):
        hit = variables[side].get(v[0])
        if hit is None or len(targets[side]) - hit.q1 < jr.minimum // match:
            continue
        for gene in j:
            if gene in joining[side] or gene not in joining[side + 1]:
                continue
            ext = edges.joining_suffix(gene.sequence, targets[side], hit.q1, survey.gap)
            if ext.score >= jr.minimum:
                joining[side][gene] = ext
    return variables, joining, v, ranked(joining, jr)


def make_realign(rebind, edges, preset, boundary, *, search=None):
    """Construct a drop-in replacement for variable_adapter.realign."""
    survey = rebind.survey
    rules = tuple(Rule.read(preset, survey, k) for k in ("V", "J"))
    lookup = survey.search if search is None else search

    @lru_cache(maxsize=60000)
    def realign(targets, center):
        variables, joining, v, j = query(
            targets,
            rebind.rng,
            lookup,
            rebind.scope,
            survey=survey,
            edges=edges,
            rules=rules,
        )
        if not v or not j:
            return ()
        a, b = v[0], j[0]
        x, y = variables[center].get(a), joining[center].get(b)
        if x is None or y is None:
            return ()
        begin = boundary(x, a.anchor) if a.anchor is not None else None
        end = boundary(y, b.anchor + 3) if b.anchor is not None else None
        return (
            a.name,
            b.name,
            x.q1,
            y.q0,
            begin,
            end,
            a.anchor is not None and x.r1 >= a.anchor - 3,
            b.anchor is not None and y.r0 <= b.anchor + 6,
            tuple(s.name for s in v),
        )

    return realign
