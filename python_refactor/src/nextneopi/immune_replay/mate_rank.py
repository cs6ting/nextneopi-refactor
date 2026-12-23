"""Rank both ends before choosing a placement in the initial paired search."""

from dataclasses import dataclass
from struct import pack, unpack


def _single(value):
    return unpack("f", pack("f", value))[0]


@dataclass(frozen=True)
class Placement:
    gene: str
    score: int
    overlap: int | None = None
    conflict_side: int | None = None


def top_hit(left, right):
    """Prefer the greatest total support, then the first gene in ID order."""
    genes = left.keys() | right.keys()
    if not genes:
        return None, 0
    totals = {
        k: sum(side[k].score for side in (left, right) if k in side) for k in genes
    }
    gene = min(genes, key=lambda k: (-totals[k], k))
    return gene, totals[gene]


def bridge(first, second, left, right, project, minimum):
    """Only a shared leading hit can place the right target inside the left.

    The caller supplies mappings indexed by the reference ID in a single
    library. A conflict identifies the side of that hit to remove. No
    reference of lower rank may be substituted. Other geometries are left
    to the multi-target assembler.
    """
    if not 0 <= minimum <= 1:
        raise ValueError("Expected an identity threshold between zero and one")
    gene, score = top_hit(left, right)
    if gene is None:
        return None
    unresolved = Placement(gene, score)
    if gene not in left or gene not in right:
        return unresolved
    a, b = left[gene], right[gene]
    delta = project(a, b)
    if delta is None:
        return unresolved
    size = len(first) - delta
    if not 0 < size <= min(len(first), len(second)):
        return unresolved
    matches = sum(x == y for x, y in zip(first[-size:], second[:size], strict=True))
    if _single(matches / size) < _single(minimum):
        return Placement(gene, score, conflict_side=int(a.score > b.score))
    return Placement(gene, score, size)


def partial_role(v_stop, anchor, v_end, j_start, *, j_visible, begin, end):
    """Classify a merged V/J target after mapping its reference points."""
    if begin is not None and end is not None:
        return "complete" if begin < end else "invalid"
    if not j_visible or end is None or j_start >= end:
        return "unresolved"
    if v_stop >= anchor - 3 and v_end <= j_start:
        return "junction"
    return "J"

