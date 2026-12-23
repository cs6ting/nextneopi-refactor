"""Seeded alignment in which neither end permits local trimming."""

from itertools import pairwise


def flank(ref, query, width):
    """Return extension lengths and free gaps confined to the two edge bands."""
    if min(ref, query, width) < 0:
        raise ValueError("Invalid band or seed extent")
    nr = min(ref, query + width)
    nq = min(query, ref + width)
    fr = min(nr, max(0, 1 + width + min(width, ref - query)))
    fq = min(nq, max(0, 1 + width + min(width, query - ref)))
    return nr, nq, fr, fq


def align_bounded(ref, query, anchors, start, kernel):
    """Join both restricted flanks and interior gaps of a monotone seed path.

    Uses the same banded dynamic programming kernel as the V and J modules.
    Neither a best local endpoint nor post hoc score trimming is used.
    """
    word = kernel.WORD
    width = kernel.WIDTH
    if not anchors or not 0 <= start <= len(query):
        raise ValueError("Missing seeds or invalid start")
    parts = []
    r, q = anchors[0]
    nr, nq, fr, fq = flank(r, q - start, width)
    first = kernel._align_piece(
        ref, query, r - nr, r, q - nq, q, added=(fr, fq, "left")
    )
    parts.append(first)
    for (pr, pq), (r, q) in pairwise(anchors):
        if r < pr or q < pq:
            raise ValueError("Crossing anchors")
        skip = word if min(r - pr, q - pq) >= word else 0
        if r > pr + skip or q > pq + skip:
            parts.append(kernel._align_piece(ref, query, pr + skip, r, pq + skip, q))
    r, q = (x + word for x in anchors[-1])
    nr, nq, fr, fq = flank(len(ref) - r, len(query) - q, width)
    last = kernel._align_piece(
        ref, query, r, r + nr, q, q + nq, added=(fr, fq, "right")
    )
    parts.append(last)
    combined = kernel._join_seeded_path(parts, first.r0, last.r1, first.q0, last.q1)
    score = sum(
        kernel.GAP if op in "ID" else kernel.scoring(ref[i], query[j])
        for i, j, op in kernel._absolute_steps(combined)
    )
    return kernel.Alignment(first.r0, last.r1, first.q0, last.q1, combined.path, score)
