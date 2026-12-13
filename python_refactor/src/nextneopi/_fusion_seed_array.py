"""Index genomic and transcript 8-mers for repeated fusion realignment."""

import numpy as np
from numba import njit, types
from numba.typed import Dict


_SEED_LENGTH = 8
_SEED_MASK = (1 << (2 * _SEED_LENGTH)) - 1
_POSITION_BITS = 32
_POSITION_MASK = (1 << _POSITION_BITS) - 1


@njit(cache=True, nogil=True)
def index_seed_positions(target):
    positions = np.empty(max(0, len(target) - _SEED_LENGTH + 1), dtype=np.int64)
    code = length = count = 0
    for i, base in enumerate(target):
        if base >= 4:
            code = length = 0
            continue
        code = ((code << 2) | int(base)) & _SEED_MASK
        length += 1
        if length >= _SEED_LENGTH:
            positions[count] = (code << _POSITION_BITS) | (i + 1 - _SEED_LENGTH)
            count += 1
    positions = positions[:count]
    if count < 4096:
        positions.sort()
        return positions

    # Group by the 16-bit seed code. Each group is already in coordinate order.
    offsets = np.zeros(_SEED_MASK + 1, dtype=np.intp)
    for key in positions:
        offsets[key >> _POSITION_BITS] += 1
    start = 0
    for code in range(len(offsets)):
        width = offsets[code]
        offsets[code] = start
        start += width
    ordered = np.empty(count, dtype=np.int64)
    for key in positions:
        code = key >> _POSITION_BITS
        ordered[offsets[code]] = key
        offsets[code] += 1
    return ordered


@njit(cache=True, nogil=True)
def has_seeded_match(query, target, positions, minimum_score):
    # The original score is twice the number of exact matches minus the read length.
    required = (minimum_score + len(query) + 1) // 2
    # Each nonmatching or unaligned base can spoil at most one disjoint
    # seed. Search just those seeds when every passing match must have one.
    disjoint = len(query) // _SEED_LENGTH > len(query) - required
    evaluated = set()
    code = length = 0
    for i, base in enumerate(query):
        if base >= 4:
            code = length = 0
            continue
        code = ((code << 2) | int(base)) & _SEED_MASK
        length += 1
        if length < _SEED_LENGTH:
            continue
        if disjoint and (i + 1) % _SEED_LENGTH:
            continue
        begin = np.searchsorted(positions, code << _POSITION_BITS)
        stop = np.searchsorted(positions, (code + 1) << _POSITION_BITS)
        read_start = i + 1 - _SEED_LENGTH
        for packed in positions[begin:stop]:
            offset = (packed & _POSITION_MASK) - read_start
            if offset in evaluated:
                continue
            evaluated.add(offset)
            left, right = max(0, -offset), min(len(query), len(target) - offset)
            mismatches_allowed = right - left - required
            if mismatches_allowed < 0:
                continue
            for j in range(left, right):
                if query[j] >= 4 or query[j] != target[j + offset]:
                    mismatches_allowed -= 1
                    if mismatches_allowed < 0:
                        break
            if mismatches_allowed >= 0:
                return True
    return False


@njit(cache=True, nogil=True)
def homologous_by_sampled_words(query, target, threshold):
    """Count sampled query 16-mers present anywhere in the target strand."""
    if len(query) == 0:
        return False
    if threshold <= 0:
        return True
    width, stride = 16, 8
    word_mask = (1 << (2 * width)) - 1
    wanted = Dict.empty(key_type=types.int64, value_type=types.int64)
    code = length = possible = 0
    for end, base in enumerate(query):
        if base >= 4:
            code = length = 0
            continue
        code = ((code << 2) | int(base)) & word_mask
        length += 1
        start = end + 1 - width
        if length >= width and start % stride == 0 and start < len(query) - width:
            wanted[code] = wanted.get(code, 0) + 1
            possible += 1
    if possible * stride < threshold:
        return False

    code = length = matches = 0
    for base in target:
        if base >= 4:
            code = length = 0
            continue
        code = ((code << 2) | int(base)) & word_mask
        length += 1
        if length >= width and code in wanted:
            matches += wanted.pop(code)
            if matches * stride >= threshold:
                return True
    return False


@njit(cache=True, nogil=True)
def has_repeated_trimer(sequence, windows):
    next_position = np.zeros(64, dtype=np.intp)
    counts = np.zeros((len(windows), 64), dtype=np.intp)
    code = consecutive_bases = 0
    for end in range(len(sequence) - 1):
        base = sequence[end]
        if base >= 4:
            code = consecutive_bases = 0
            continue
        code = ((code << 2) | int(base)) & 63
        consecutive_bases += 1
        start = end - 2
        if consecutive_bases < 3 or start < next_position[code]:
            continue
        next_position[code] = start + 3
        for index, (first, last, limit) in enumerate(windows):
            if first <= start + 1 and start < last:
                counts[index, code] += 1
                if counts[index, code] >= limit:
                    return True
    return False
