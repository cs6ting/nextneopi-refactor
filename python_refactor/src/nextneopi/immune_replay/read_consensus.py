"""Overlap identity and consensus for two ordered, oriented read targets."""

from struct import pack, unpack


def identity(first, quality_a, second, quality_b):
    """Weight each base by the less confident of its two observations."""
    if not first or not (len(first) == len(second) == len(quality_a) == len(quality_b)):
        raise ValueError("Expected a nonempty overlap with matching qualities")
    total = matched = equal = 0
    for a, u, b, v in zip(first, quality_a, second, quality_b, strict=True):
        weight = min(u, v)
        total += weight
        if a == b:
            matched += weight
            equal += 1
    return matched / total if total else equal / len(first)


def merge_ordered(left, right, size, minimum, algorithm, ceiling):
    """Keep the earlier base on equal-confidence disagreement. No random redraw."""
    if algorithm not in {"MaxSubtraction", "SumSubtraction"}:
        raise ValueError("This consensus supports quality subtraction only")
    if not 0 <= minimum <= 1 or ceiling < 1:
        raise ValueError("Invalid identity or quality threshold")
    a, x = left
    b, y = right
    if not (len(a) == len(x) and len(b) == len(y) and 0 < size <= min(len(a), len(b))):
        raise ValueError("Invalid target or intersection")
    overlap = a[-size:], x[-size:], b[:size], y[:size]
    if identity(*overlap) < unpack("f", pack("f", minimum))[0]:
        return None
    seq = []
    qual = []
    for p, u, q, v in zip(*overlap, strict=True):
        if p == q:
            seq.append(p)
            qual.append(
                min(ceiling, u + v) if algorithm == "SumSubtraction" else max(u, v)
            )
        else:
            seq.append(q if v > u else p)
            qual.append(max(1, abs(u - v)))
    return (
        a[:-size] + "".join(seq) + b[size:],
        tuple(x[:-size]) + tuple(qual) + tuple(y[size:]),
    )
