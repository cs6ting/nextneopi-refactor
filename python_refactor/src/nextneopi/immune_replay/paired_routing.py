"""Rank paired orientations before testing alignment-based overlap, in one library."""

from dataclasses import dataclass
from struct import pack, unpack


@dataclass(frozen=True)
class Route:
    index: int
    total: int
    constant: int
    diversity: int
    reason: str
    family: str = ""
    offset: int | None = None
    discard: int | None = None


def constant_winner(hits):
    left, right = hits
    genes = left.keys() | right.keys()
    if not genes:
        return None

    def score(gene):
        return sum(side[gene].score for side in hits if gene in side)

    return min(genes, key=lambda name: (-score(name), name))


def top_constant(hits):
    top = constant_winner(hits)
    if top is None:
        return 0, None, None
    score = sum(side[top].score for side in hits if top in side)
    return score, hits[0].get(top), hits[1].get(top)


def score_lane(lane, constant, diversity):
    v, j = lane[:2]
    return (v[0][3] if v else 0) + (j[0][3] if j else 0) + constant + diversity


def has_reference(lane, origins):
    variables, joining, _edge, _ = lane
    if variables:
        seg, a, b, _ = variables[0]
        if seg.anchor is not None:
            for hit in (a, b):
                if hit is None:
                    continue
                stop = (
                    hit.r1 if hasattr(hit, "r1") else origins[seg] + hit.reference_end
                )
                if stop >= seg.anchor + 3:
                    return True
    if joining:
        seg, a, b, _ = joining[0]
        if seg.anchor is not None:
            for hit in (a, b):
                if hit is None:
                    continue
                if hasattr(hit, "r0") and hit.r0 <= seg.anchor:
                    return True
                if not hasattr(hit, "r0"):
                    return None
    return False


def rank_hits(group, cut):
    return sorted(
        (row for row in group if row[3] >= cut),
        key=lambda item: (-item[3], item[0].name),
    )


def after_threshold(lane, gap, relative):
    v, j, edge, flags = lane
    if v:
        minimum = int(max(gap + v[0][3], unpack("f", pack("f", relative * v[0][3]))[0]))
        v = rank_hits(v, minimum)
    if j:
        j = rank_hits(j, int(j[0][3] + gap))
    return v, j, edge, flags


def withdraw(lane, kind, side):
    """Only the weaker side of the winning gene loses its alignment."""
    if kind == "C":
        return lane
    groups = list(lane)
    ix = 0 if kind == "V" else 1
    top, *rest = groups[ix]
    changed = list(top)
    changed[side + 1] = None
    changed[3] = changed[2 - side].score
    groups[ix] = rank_hits([tuple(changed), *rest], 0)
    return tuple(groups)


def route(
    lanes,
    targets,
    c_hits,
    d_scores,
    origins,
    project,
    identity,
    *,
    minimum,
    relative,
    threshold,
):
    """Choose the highest scoring lane once, keeping the earlier lane in ties."""
    ranked = []
    for lane, cs, ds in zip(lanes, c_hits, d_scores, strict=True):
        c, left, right = top_constant(cs)
        d = max(ds, default=0)
        ranked.append((score_lane(lane, c, d), c, d, left, right))
    side = max(range(len(ranked)), key=lambda d: ranked[d][0])
    score, c, d, ca, cb = ranked[side]
    result = (side, score, c, d)
    lane = lanes[side]
    if not any(lane[:2]):
        return Route(*result, "empty"), lane
    if score < minimum:
        return Route(*result, "low"), lane
    lane = after_threshold(lane, minimum - score, relative)
    active = has_reference(lane, origins)
    if active is not True:
        return Route(*result, "points" if active is False else "unsupported"), lane
    v, j = lane[:2]
    x, y = targets[side]
    for kind, group in (("V", v), ("J", j), ("C", [(None, ca, cb, c)])):
        if not group:
            continue
        _, a, b, _ = group[0]
        if a is None or b is None:
            continue
        if not hasattr(a, "r0") or not hasattr(b, "r0"):
            return Route(*result, "unsupported", kind), lane
        delta = project(a, b)
        if delta is None:
            continue
        start = max(delta, 0)
        other = max(-delta, 0)
        size = min(len(x.sequence) - start, len(y.sequence) - other)
        if size <= 0:
            continue
        estimate = identity(
            x.sequence[start : start + size],
            x.quality[start : start + size],
            y.sequence[other : other + size],
            y.quality[other : other + size],
        )
        if estimate < unpack("f", pack("f", threshold))[0]:
            drop = int(a.score > b.score)
            return Route(*result, "conflict", kind, delta, drop), withdraw(
                lane, kind, drop
            )
        return Route(*result, "merged", kind, delta), lane
    return Route(*result, "paired"), lane
