"""Convert a merged winner to a normalized single-target input for assembly."""

from . import normalize_hits, paired_direct, paired_roles
from .orientation import projection_role
from .paired_order import single_hits


def accepted_point(top, shift):
    if not top:
        return False
    gene, hit, *_ = top[0]
    return (
        gene.anchor is not None
        and paired_direct.boundary(hit, gene.anchor + shift) is not None
    )


def decide(i, targets, scored, minimum, *, limits=(5, 5)):
    index = max(range(len(scored)), key=lambda k: scored[k][0])
    total, _c, _d, lane = scored[index]
    v, j = lane[:2]
    empty = paired_roles.Roles
    if not (v or j):
        return empty(i, "no_hits")
    if total < minimum:
        return empty(i, "low")
    if not (accepted_point(v, -3) or accepted_point(j, 6)):
        return empty(i, "no_point")

    v = single_hits(v, total, minimum, limits[0])
    j = single_hits(j, total, minimum, limits[1])
    v, j, _, _ = normalize_hits.postprocess((v, j, {}, ()), (targets[index],))
    top = v[0] if v else None
    tail = j[0] if j else None
    if v and j:
        chains = paired_direct._chains(top[0]) & paired_direct._chains(tail[0])
        if len(chains) != 1:
            return empty(i, "unresolved_chain")
        chain = next(iter(chains))
    else:
        chain = (top or tail)[0].chain
    read = targets[index]
    point = paired_direct.target_points(top, tail, 0, sequence=read.sequence)
    mapped = paired_roles._target(read, point, top, tail, 0, None)
    begin, end, ve, js = mapped.begin, mapped.end, mapped.v_end, mapped.j_begin
    mode = projection_role(begin, end, ve, js)
    seq, qual = read.sequence, bytes(read.quality)
    if mode == "direct":
        span = (
            (ve if ve is not None else begin) - begin,
            (js if js is not None else end) - begin,
        )
        names = (("V", top[0].name), ("J", tail[0].name))
        return empty(
            i,
            mode,
            direct=(i, chain, seq[begin:end], qual[begin:end], span, names, False),
        )
    if mode not in {"V", "J"}:
        return empty(i, mode)
    ref, edge, anchor = (top, ve, begin) if mode == "V" else (tail, js, end)
    row = (i, chain, mode, seq, qual, edge, ref[0].name, anchor, ref[1].score)
    genes = frozenset(seg.name for seg, *_ in v)
    breaks = (
        frozenset([((i,), mode)])
        if paired_roles._loses_anchor(ref[1], anchor)
        else frozenset()
    )
    peers = {}
    if mode == "J":
        peers[i, mode, seq] = paired_roles._peer_points(
            mapped, tail, 0, paired_direct.boundary
        )
    return empty(i, "partial", parts=(row,), genes=genes, breaks=breaks, peers=peers)
