"""Quality-based splitting of assembled RNA targets in natural target order."""

from collections.abc import Sequence

from ..immune_contigs import ContigParameters
from ..immune_quality import _quality_island_edge


def _scan(quality, settings, *, protected_end=None, reverse=False):
    threshold = settings.trim_quality
    width = settings.trim_window
    n = len(quality)
    spans = []

    def boundary(start, rising):
        if start >= n:
            return n, False
        last, found = _quality_island_edge(quality, start, threshold, width, rises=rising)
        return last + 1, found

    # In reverse traversal the JVM resumes one position before the
    # transition, using that position as the exclusive upper bound.
    advance = int(reverse)
    start = 0
    if protected_end is not None:
        stop, _ = boundary(protected_end, False)
        spans.append((0, stop))
        start = stop + advance
    while start < n:
        left, found = boundary(start, True)
        if not found:
            break
        right, _ = boundary(left + advance, False)
        if right - left >= width:
            if spans and spans[-1][1] == left:
                spans[-1] = spans[-1][0], right
            else:
                spans.append((left, right))
        start = right + advance
    return spans


def segments(
    qualities: Sequence[int],
    settings: ContigParameters,
    *,
    body: tuple[int, int] | None = None,
) -> tuple[tuple[int, int], ...]:
    """Return retained half-open intervals of one continuous target.

    Pass decoded Phred values for the whole target. The target carrying
    CDR3 requires its half-open CDR3 interval as `body`. Other targets
    have no protected region. The minimum length applies after splitting
    and merging adjacent islands, and only to pieces outside the body.
    """
    if settings.trim_window <= 0 or settings.min_length <= 0 or settings.trim_quality < 0:
        raise ValueError("Invalid RNA trimming settings")
    if body is None:
        return tuple((a, b) for a, b in _scan(qualities, settings) if b - a >= settings.min_length)
    n = len(qualities)
    lo, hi = body
    if not 0 <= lo < hi <= n:
        raise ValueError("Invalid protected CDR3 interval")
    upstream = _scan(qualities[::-1], settings, protected_end=n - lo, reverse=True)
    downstream = _scan(qualities, settings, protected_end=hi)
    result = [(n - b, n - a) for a, b in upstream[:0:-1] if b - a >= settings.min_length]
    result.append((n - upstream[0][1], downstream[0][1]))
    result.extend((a, b) for a, b in downstream[1:] if b - a >= settings.min_length)
    return tuple(result)
