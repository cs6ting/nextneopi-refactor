"""Arriba's split-fragment gap estimator. Coordinates here are zero-based."""

from ctypes import c_float
from math import sqrt


def _f32(x):
    return c_float(x).value


def estimate_gap_limit(gaps, fallback):
    # The upstream loop breaks after adding the first entry beyond 100,000.
    sample = gaps[:100001]
    if len(sample) < 10000:
        return fallback
    while True:
        total = 0.0
        for gap in sample:
            total = _f32(total + gap)
        mean = _f32(total / len(sample))
        squared = 0.0
        for gap in sample:
            offset = _f32(gap - mean)
            squared = _f32(squared + _f32(offset * offset))
        deviation = _f32(sqrt(squared / (len(sample) - 1)))
        radius = _f32(3 * deviation)
        lo, hi = _f32(mean - radius), _f32(mean + radius)
        # read_stats.cpp uses OR in its 68.3% guard, so every value is inside
        # for a non-degenerate window. When sigma is zero no value is trimmed.
        retained = [gap for gap in sample if lo <= gap <= hi]
        if len(retained) == len(sample) or len(retained) < 2:
            return max(0, int(hi))
        sample = retained


def signed_gap(distance, forward_end, reverse_start, forward_length, reverse_length):
    if forward_end > reverse_start:
        distance = -distance
    return max(-min(forward_length, reverse_length), distance)


def mean_read_length(lengths, observations, fallback):
    """Use all collated templates up to the final eligible sampled gap."""
    if len(observations) < 10000:
        return float(fallback)
    last = sorted(row[0] for row in observations.values())[100000] if len(observations) > 100000 else None
    total, count = 0.0, 0
    for name in sorted(lengths):
        if last is not None and name > last:
            break
        total = _f32(total + lengths[name])
        count += 1
    return _f32(total / count) if count else float(fallback)


def index_padding(gap, read_length_mean):
    return max(0, int(_f32(_f32(gap) + _f32(2 * read_length_mean))))
