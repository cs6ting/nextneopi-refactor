"""Overlap between the suffix of a V reference and the prefix of its mate."""

from typing import NamedTuple

from .immune_seeded_alignment import scoring


class VEdge(NamedTuple):
    score: int
    end: int
    anchor: int | None
    reference_end: int


def v_prefix_alignment(
    reference: str, target: str, gap: int, anchor: int | None = None
) -> VEdge:
    """Align a target fixed on the left against a reference starting in FR3.

    Only the reference prefix is free. Preserve the first maximum in
    reference-major order. A deleted or uncovered anchor has no coordinate.
    """
    if gap >= 0:
        raise ValueError("A negative linear gap penalty is required")
    rows = [[gap * i for i in range(len(target) + 1)]]
    best = end = ref_end = 0
    for i, r in enumerate(reference, 1):
        prev = rows[-1]
        cur = [0]
        for j, q in enumerate(target, 1):
            value = max(prev[j - 1] + scoring(r, q), max(cur[-1], prev[j]) + gap)
            cur.append(value)
            if value > best:
                best, end, ref_end = value, j, i
        rows.append(cur)
    mapped = None
    if anchor is not None and 0 <= anchor < ref_end:
        i, j = ref_end, end
        while i > anchor and j:
            if rows[i][j] == rows[i - 1][j - 1] + scoring(
                reference[i - 1], target[j - 1]
            ):
                i -= 1
                j -= 1
                if i == anchor:
                    mapped = j
            elif rows[i][j] == rows[i - 1][j] + gap:
                i -= 1
            else:
                j -= 1
    return VEdge(best, end, mapped, ref_end)
