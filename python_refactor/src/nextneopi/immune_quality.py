"""Beta-score aggregation for clonotype and contig base qualities."""

from functools import lru_cache
from math import floor, log10

from scipy.optimize import brentq
from scipy.special import betainc


MAX_CLONE_SUPPORT = 255
MAX_CONSENSUS_QUALITY = 58
_SUPPORT_UNIT = 20 / 256
_ERROR_FLOOR = 10 ** (-MAX_CONSENSUS_QUALITY / 10)


@lru_cache(maxsize=1)
def beta_quality_weights():
    """Convert Phred scores to fixed-point evidence under the beta model."""
    weights = [0] * 4
    for quality in range(4, 80):
        error = 10 ** (-quality / 10)
        evidence = brentq(lambda value: betainc(value + 0.5, 0.5, 0.5) - error, 0, 30)
        weights.append(floor(evidence / _SUPPORT_UNIT + 0.5))
    return tuple(weights)


@lru_cache(maxsize=32768)
def beta_phred(matching, total):
    """Return the Phred-scaled probability that the base lacks majority support."""
    error = betainc(matching * _SUPPORT_UNIT + 0.5, (total - matching) * _SUPPORT_UNIT + 0.5, 0.5)
    if error < _ERROR_FLOOR:
        return MAX_CONSENSUS_QUALITY
    return floor(-10 * log10(error) + 0.5)


def _quality_island_edge(quality, start, threshold, size, *, rises):
    """Find a stable transition, returning its last preceding base and status."""
    scan_start, stop = start, len(quality)
    size = min(size, stop - start)
    required = size * threshold
    end = start + size
    score = sum(quality[start:end])

    if (score >= required) == rises:
        # Inspect preceding windows to distinguish a transition from the
        # continuation of the region found by the previous search.
        for rewind in range(1, size + 1):
            start -= 1
            end -= 1
            if start < 0:
                while end >= scan_start and (quality[end] >= threshold) == rises:
                    end -= 1
                return end, True
            score += quality[start] - quality[end]
            if (score >= required) != rises:
                for _ in range(size - rewind + 1):
                    if (quality[end] >= threshold) != rises:
                        break
                    end -= 1
                return end, True
        return end - 1, True

    while (score >= required) != rises and end < stop:
        score += quality[end] - quality[start]
        start += 1
        end += 1
    found = (score >= required) == rises
    end -= 1
    while end >= scan_start and (quality[end] >= threshold) == rises:
        end -= 1
    return end, found


def read_quality_island(quality, threshold, size):
    """Return the highest-Phred stable interval, with the earliest interval winning ties."""
    if threshold <= 0 or not quality:
        return 0, len(quality)
    if min(quality) >= threshold:
        return (0, len(quality)) if len(quality) >= size else (0, 0)
    islands = []
    start = 0
    while start < len(quality):
        left, found = _quality_island_edge(quality, start, threshold, size, rises=True)
        if not found:
            break
        right, _ = _quality_island_edge(quality, left + 1, threshold, size, rises=False)
        if right - left >= size:
            if islands and islands[-1][1] == left + 1:
                islands[-1] = islands[-1][0], right + 1
            else:
                islands.append((left + 1, right + 1))
        start = right + 1
    return max(islands, key=lambda bounds: sum(quality[bounds[0]:bounds[1]]), default=(0, 0))
