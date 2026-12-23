"""Normalize a winning unmerged pair before the first assembly round.

The caller resolves orientation, shared-hit conflicts and attempted mate
merges. The two reads must be in the same orientation as the selected lane.
A source that failed admission can still be *removed* from an earlier state.
"""

from dataclasses import dataclass, field
from itertools import groupby
from typing import NamedTuple

from nextneopi.immune_rna_anchors import PairedTargets

from . import paired_direct
from .assembly import Bundle, Target


@dataclass(frozen=True, slots=True)
class Roles:
    source: int
    status: str
    direct: tuple | None = None
    parts: tuple = ()
    genes: frozenset = frozenset()
    breaks: frozenset = frozenset()
    peers: dict = field(default_factory=dict)
    upstream: tuple | None = None
    downstream: tuple | None = None
    unanchored: tuple = ()


class _Read(NamedTuple):
    sequence: str
    quality: bytes


def _read(read):
    seq, quality = (read.sequence, read.quality) if hasattr(read, "sequence") else read
    if len(seq) != len(quality):
        raise ValueError("Sequence and quality length differ")
    return _Read(seq, bytes(quality))


def _loses_anchor(hit, point):
    """Path equivalent of immune_alignment_counts.loses_anchor for the RNA preset."""
    path = getattr(hit, "path", "")
    if point is None or ("III" not in path and "DDD" not in path):
        return False
    pos = start = hit.q0
    chunks = []
    score = 0
    for op, run in groupby(path):
        n = sum(1 for _ in run)
        following = pos + (0 if op == "D" else n)
        if op in "DI" and n > 2:
            chunks.append((score, start, pos))
            score, start = 0, following
        else:
            score += n * {"=": 5, "X": -11, "I": -21, "D": -21}[op]
        pos = following
    chunks.append((score, start, pos))
    _, start, end = max(chunks)
    return not start <= point <= end


def _target(read, point, v, j, side, fr3):
    x = v[side + 1] if v else None
    y = j[side + 1] if j else None
    ve = js = None
    vs = 0
    if x is not None and v[0].anchor is not None:
        if hasattr(x, "reference_end"):
            origin = fr3.get(v[0]) if fr3 is not None else None
            if origin is None:
                origin = dict(getattr(v[0], "points", ())).get("FR3Begin")
            stop = origin + x.reference_end if origin is not None and origin >= 0 else None
            vs = x.end
        else:
            stop, vs = x.r1, x.q1 - x.q0
        if (stop is not None and stop >= v[0].anchor - 3) or point.begin is not None:
            ve = point.v_end
    if y is not None and j[0].anchor is not None and y.r0 <= j[0].anchor + 6:
        js = point.j_start
    return Target(
        read.sequence, read.quality, ve, js, point.begin, point.end,
        v_span=vs,
        j_span=y.q1 - y.q0 if y is not None else 0,
        unaligned=x is None and y is None,
    )


def _peer_points(target, j, side, query_position):
    points = [None] * 20
    points[9], points[11] = target.begin, target.v_end
    points[16], points[18] = target.j_begin, target.end
    if j and j[side + 1] is not None:
        ref = j[0]
        stop = dict(getattr(ref, "points", ())).get("FR4End", len(ref.sequence))
        points[19] = query_position(j[side + 1], stop)
    return tuple(points)


def classify(
    i, lane, targets, *, accepted=True, fr3=None, query_position=None,
    minimum=0, c_score=0, d_score=0,
):
    """Classify one source. A rejected lane needs neither hits nor reads.

    By default the caller has already applied the score floor. To check here
    instead, supply minimum and the applicable optional scores. CDR3 boundaries
    use paired_direct.boundary, including deleted positions. query_position
    only overrides the projection of the auxiliary FR4 endpoint.
    """
    if not accepted:
        return Roles(i, "rejected")
    reads = tuple(map(_read, targets))
    decision = paired_direct.inspect_lane(
        i, reads, lane, c_score=c_score, d_score=d_score, minimum=minimum, fr3=fr3
    )
    if decision.row is not None:
        return Roles(i, "direct", direct=decision.row)
    v, j = paired_direct.leading_hits(lane)
    if not (v or j):
        return Roles(i, "no_hits")
    if decision.score < minimum:
        return Roles(i, "below_minimum")
    if decision.reason == "unresolved_chain":
        return Roles(i, decision.reason)
    points = decision.points or tuple(
        paired_direct.target_points(v, j, side, fr3=fr3, sequence=read.sequence)
        for side, read in enumerate(reads)
    )
    if not any(p.eligible for p in points):
        return Roles(i, "no_cdr3_part")
    if v and j:
        shared = paired_direct._chains(v[0]) & paired_direct._chains(j[0])
        if len(shared) != 1:
            return Roles(i, "unresolved_chain")
        chain = next(iter(shared))
    else:
        chain = (j or v)[0].chain
    mapped = tuple(
        _target(read, points[side], v, j, side, fr3) for side, read in enumerate(reads)
    )
    if any(t.junction for t in mapped):
        return Roles(i, "terminal")
    indices = Bundle((i,), chain, mapped).roles()
    rows, peers, missing = {}, {}, []
    project = query_position or paired_direct.boundary
    for kind, hit in (("V", v), ("J", j)):
        if kind not in indices:
            continue
        side = indices[kind]
        t = mapped[side]
        edge, anchor = (t.v_end, t.begin) if kind == "V" else (t.j_begin, t.end)
        if anchor is None or edge is None:
            missing.append((kind, side))
            continue
        rows[kind] = (
            i, chain, kind, t.seq, t.quality, edge, hit[0].name, anchor, hit[side + 1].score
        )
        other = 1 - side if kind == "V" else side
        pts = _peer_points(mapped[other], j, other, project)
        peers[i, kind, t.seq] = [(mapped[other].seq, pts)] if kind == "V" else pts
    if not rows:
        return Roles(i, "unanchored" if missing else "unresolved", unanchored=tuple(missing))
    genes = frozenset(
        seg.name for seg, *_ in lane[0]
        if not j or not paired_direct._chains(seg).isdisjoint(paired_direct._chains(j[0]))
    )
    breaks = frozenset(
        ((i,), kind)
        for side, t in enumerate(mapped)
        for kind, hit, anchor in (("V", v, t.begin), ("J", j, t.end))
        if hit and _loses_anchor(hit[side + 1], anchor)
    )
    return Roles(
        i, "partial", parts=tuple(rows.values()), genes=genes, breaks=breaks,
        peers=peers, upstream=rows.get("V") if len(rows) == 2 else None,
        downstream=rows.get("J") if len(rows) == 2 else None, unanchored=tuple(missing),
    )


def replace_sources(state, changes):
    """Replace whole sources in an ungrouped state, keeping the old state intact.

    An empty role removes all traces including stale extension and mate evidence.
    The caller must invalidate external assembly caches for every changed source.
    """
    direct, parts, extensions, genes, breaks, peers = state
    if any(k != r.source for k, r in changes.items()):
        raise ValueError("Role and source keys differ")
    changed = set(changes)
    old = direct.values() if isinstance(direct, dict) else direct
    complete = [r for r in old if r[0] not in changed]
    partial = [r for r in parts if r[0] not in changed]
    extension = [r for r in extensions if r[0] not in changed]
    names = {k: v for k, v in genes.items() if changed.isdisjoint(k)}
    gaps = {k for k in breaks if changed.isdisjoint(k[0])}
    anchors = {k: v for k, v in peers.items() if k[0] not in changed}
    up = {i: r for i, r in peers.upstream.items() if i not in changed}
    down = {i: r for i, r in peers.downstream.items() if i not in changed}
    for i, r in changes.items():
        if r.direct is not None:
            complete.append(r.direct)
        if r.parts:
            partial.extend(r.parts)
            names[i,] = r.genes
            gaps.update(r.breaks)
            anchors.update(r.peers)
            if r.upstream is not None:
                up[i] = r.upstream
            if r.downstream is not None:
                down[i] = r.downstream
    complete.sort(key=lambda r: r[0])
    partial.sort(key=lambda r: r[0])
    if isinstance(direct, dict):
        complete = {r[0]: r for r in complete}
    return complete, partial, extension, names, gaps, PairedTargets(anchors, up, down)
