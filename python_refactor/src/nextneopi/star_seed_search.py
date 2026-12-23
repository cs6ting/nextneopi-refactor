"""Suffix interval search shared by the scalar and packed-array seed readers."""

try:
    from numba.extending import register_jitable
except ImportError:
    def register_jitable(function):
        return function


@register_jitable
def _farthest(compare, genome, suffixes, query, strand, winner, width, edge, prior, older):
    """Search outward from a suffix with the winning prefix, on either side."""
    if edge[1] < width:
        inside, outside, known = winner, edge[0], edge[1]
    elif prior[1] < edge[1]:
        inside, outside, known = edge[0], prior[0], prior[1]
    else:
        inside, outside, known = prior[0], older[0], older[1]
    while abs(inside - outside) > 1:
        mid = (inside + outside) // 2
        _, common = compare(genome, suffixes, query, width, mid, strand, known)
        if common == width:
            inside = mid
        else:
            outside, known = mid, common
    return inside


@register_jitable
def longest_interval(compare, genome, suffixes, query, strand, first, last, known):
    """Use the two endpoint histories from maxMappableLength and findMultRange.

    Inputs and output use a half-open suffix interval. Each endpoint retains
    the two preceding ranks where its matched length strictly increased.
    """
    size = len(query)
    _, lo = compare(genome, suffixes, query, size, first, strand, known)
    _, hi = compare(genome, suffixes, query, size, last - 1, strand, known)
    left = left1 = left2 = (first, lo)
    right = right1 = right2 = (last - 1, hi)
    winner, width = left
    while left[0] + 1 < right[0]:
        winner = (left[0] + right[0]) // 2
        order, width = compare(genome, suffixes, query, size, winner, strand, min(left[1], right[1]))
        if width == size:
            break
        if order < 0:
            if width > left[1]:
                left2, left1 = left1, left
            left = winner, width
        else:
            if width > right[1]:
                right2, right1 = right1, right
            right = winner, width
    if width < size:
        winner, width = left if left[1] > right[1] else right
    lower = _farthest(compare, genome, suffixes, query, strand, winner, width, left, left1, left2)
    upper = _farthest(compare, genome, suffixes, query, strand, winner, width, right, right1, right2)
    return width, lower, upper + 1
