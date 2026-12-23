"""Numeric scans for short-read stitching over the mapped STAR genome."""

from numba import njit

from .star_junction_index import _MOTIF


def _motif_table():
    codes = bytearray(256)
    for ((a, b), (c, d)), code in _MOTIF.items():
        codes[(a << 6) | (b << 4) | (c << 2) | d] = code
    return bytes(codes)


_CODES = _motif_table()


@njit(cache=True, inline="always")
def _base(genome, origin, length, pos):
    return int(genome[origin + pos]) if 0 <= pos < length else 5


@njit(cache=True)
def extension(query, genome, origin, length, q, g, step, room, previous, used, maximum):
    """Return the last strict score improvement and edits at that position."""
    ceiling = min(maximum, 0.3 * (previous + room))
    available = len(query) - q if step > 0 else q + 1
    edits = score = best = distance = best_edits = 0
    for i in range(min(available, room)):
        read = query[q + step * i]
        ref = _base(genome, origin, length, g + step * i)
        if read == 5 or ref == 5:
            break
        if read == 4 or ref == 4:
            continue
        if read != ref:
            if used + edits >= ceiling:
                break
            edits += 1
            score -= 1
        else:
            score += 1
            if score > best and used + edits <= min(maximum, 0.3 * (previous + i + 1)):
                best, distance, best_edits = score, i + 1, edits
    return best, distance, best_edits


@njit(cache=True)
def gap_cut(query, genome, origin, length, q, g, width, stop, delta, penalties):
    """Score every candidate cut in order and left-flush noncanonical gaps."""
    shift = relative = 0
    while True:
        read = query[q + shift]
        left = _base(genome, origin, length, g + shift)
        right = _base(genome, origin, length, g + delta + shift)
        if read != right and right < 4 and read == left:
            relative -= 1
        if relative < -1 or width + shift <= 1:
            break
        shift -= 1

    relative = best = cut = motif = 0
    for offset in range(shift, stop):
        read = query[q + offset]
        relative += int(read == _base(genome, origin, length, g + offset))
        relative -= int(read == _base(genome, origin, length, g + offset + delta))
        donor = g + offset + 1
        code = 0
        if delta >= 21 and 0 <= donor and donor + delta <= length:
            start = origin + donor
            a, b = genome[start], genome[start + 1]
            c, d = genome[start + delta - 2], genome[start + delta - 1]
            if (a | b | c | d) < 4:
                code = _CODES[(a << 6) | (b << 4) | (c << 2) | d]
        adjusted = relative + (penalties[code] if delta >= 21 else 0)
        if offset == shift or adjusted > best:
            best, cut, motif = adjusted, offset, code

    donor = g + cut + 1
    left = right = 0
    while left <= 255:
        p = donor - left - 1
        base = _base(genome, origin, length, p)
        if base >= 4 or base != _base(genome, origin, length, p + delta):
            break
        left += 1
    while right <= 255:
        p = donor + right
        base = _base(genome, origin, length, p)
        if base >= 4 or base != _base(genome, origin, length, p + delta):
            break
        right += 1
    if not motif:
        cut -= left
        right += left
        left = 0
    return cut, motif, left, right


@njit(cache=True)
def gap_edits(query, genome, origin, length, q, g, gap, cut, delta):
    """Only charge neutral bases inside the gap between the two seeds."""
    edits = neutral = 0
    for offset in range(min(0, cut), max(gap, cut)):
        read = query[q + offset]
        ref = _base(genome, origin, length, g + offset + (delta if offset >= cut else 0))
        if read > 3 or ref > 3:
            neutral += int(0 <= offset < gap)
        elif read != ref:
            edits += 1
    return edits, neutral
