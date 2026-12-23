"""Compact projected suffixes before converting them into Python records."""

from numba import njit
from ._star_seed_array import project_exact_hits


@njit(cache=True, nogil=True)
def project_anchors(suffixes, genome_length, strand, intervals, limit,
                    offsets, lengths, junctions, overhang, junction_length):
    """Project small intervals in source order in one compiled call per read."""
    result = []
    for i in range(len(intervals)):
        first, last, width = intervals[i]
        if last - first > limit:
            continue
        hits = project_exact_hits(suffixes, genome_length, strand, first, last, width,
                                  offsets, lengths, junctions, overhang, junction_length, 1)
        for hit in hits:
            result.append((i, hit[0], hit[1], hit[2], hit[3], hit[4], hit[5]))
    return result


@njit(cache=True, nogil=True)
def restrict_to_windows(projected, bounds, backwards, bits):
    """Stable in-place filter. A split seed can land in a window on either arm."""
    kept = 0
    for i in range(len(projected)):
        key = 2 * projected[i, 0] + (projected[i, 5] != backwards)
        left, stop = bounds[key, 0], bounds[key, 1]
        if left == stop:
            continue
        first, second = projected[i, 1] >> bits, projected[i, 3]
        if not left <= first < stop and (second < 0 or not left <= (second >> bits) < stop):
            continue
        if kept != i:
            for col in range(projected.shape[1]):
                projected[kept, col] = projected[i, col]
        kept += 1
    return projected[:kept]
