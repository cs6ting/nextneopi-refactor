"""Reproduce the unweighted sequence-only side-target overlap in partial RNA assembly.

The shorter target contributes a combined end seed. The match score and the
offset returned to the caller have distinct meanings for a contained match
found through the trailing seed. Do not change central or reference placements.
"""

from collections import Counter
from contextlib import contextmanager


def _search(longer, shorter, minimum, identity):
    n, m = len(longer), len(shorter)
    if m < minimum:
        return 0, 0, 0, False
    width = min(62, minimum)
    budget = int(width * (1.0 - identity) + 0.5)
    for i in range(n - width + 1):
        errors = 0
        for k in range(width):
            base = longer[i + k]
            if base != shorter[k] and base != shorter[m - width + k]:
                errors += 1
                if errors > budget:
                    break
        if errors > budget:
            continue
        # The prefix is tried first. Both tests score the actual intersection.
        for suffix in (False, True):
            shift = i + width - m if suffix else i
            a, b = max(shift, 0), max(-shift, 0)
            size = min(n - a, m - b)
            if size < minimum:
                continue
            mismatches = 0
            for k in range(size):
                mismatches += longer[a + k] != shorter[b + k]
            if 1.0 - mismatches / size >= identity:
                # o.bA, offsets 587-635. Clipping precedes the strand swap.
                return (
                    (min(shift, 0) if suffix else shift),
                    size,
                    mismatches,
                    suffix and shift > 0,
                )
    return 0, 0, 0, False


class Offset(int):
    """An ordinary displacement carrying the original overlap score."""

    def __new__(cls, value, size, mismatches, clipped):
        x = int.__new__(cls, value)
        x.size = size
        x.mismatches = mismatches
        x.clipped = clipped
        x.score = 2 * size - 7 * mismatches
        return x


def placement(first, second, minimum=20, identity=0.95, *, search=_search):
    if minimum <= 0 or not 0 < identity <= 1:
        raise ValueError("Invalid unweighted overlap configuration")
    swap = len(first) < len(second)
    long, short = (second, first) if swap else (first, second)
    offset, n, errors, clipped = search(
        long.encode("ascii"), short.encode("ascii"), minimum, identity
    )
    if not n:
        return None
    return Offset(-offset if swap else offset, n, errors, clipped)


@contextmanager
def applied(rebind, flanks, preset, *, accelerate=True):
    """Install on the in-memory validation worker only. Restore both hooks."""
    params = dict(preset.external_parameters)
    key = "assemblePartial.parameters.mergerParameters."
    if params[key + "minimalMatchQualitySum"] != 0:
        raise ValueError("Only the zero quality-sum threshold is supported")
    minimum = params[key + "minimalOverlap"]
    identity = preset.minimum_partial_identity
    search = _search
    if accelerate:
        from numba import njit

        search = njit(nogil=True)(_search)
    prior = rebind.placement
    combine = flanks._merge
    counts = Counter()

    def fallback(a, b):
        offset = placement(a.seq, b.seq, minimum, identity, search=search)
        counts["calls"] += 1
        if offset is not None:
            counts["placed"] += 1
            counts["clipped"] += int(offset.clipped)
        return offset

    def merge(a, b, delta, kind, limit, cap, marker=None):
        hit = combine(a, b, int(delta), kind, limit, cap, marker)
        if hit is not None and kind == "sequence" and isinstance(delta, Offset):
            return hit._replace(score=delta.score)
        return hit

    rebind.placement = fallback
    flanks._merge = merge
    try:
        yield counts
    finally:
        rebind.placement = prior
        flanks._merge = combine
