"""Packed membership checks for the HLA panel's initial 17-base seeds."""

from itertools import accumulate

import numpy as np

try:
    from numba import njit
except ImportError:
    njit = None


_WIDTH = 17
_MULTIPLIER = np.uint64(0x9E3779B97F4A7C15)
_DIGITS = np.full(256, 4, dtype=np.uint8)
for _number, _base in enumerate(b"ACGT"):
    _DIGITS[_base] = _DIGITS[_base + 32] = _number


def _seed_address(code, mask):
    mixed = (code ^ (code >> np.uint64(17))) * _MULTIPLIER
    return np.int64((mixed >> np.uint64(32)) & np.uint64(mask))


if njit is not None:
    _seed_address = njit(cache=False, inline="always")(_seed_address)


def _build_table(data, digits, size):
    table = np.zeros(size, dtype=np.uint64)
    mask = size - 1
    for start in range(0, len(data), _WIDTH):
        code = np.uint64(0)
        for offset in range(_WIDTH):
            base = digits[data[start + offset]]
            if base >= 4:
                break
            code = (code << np.uint64(2)) | np.uint64(base)
        else:
            marker = code + np.uint64(1)
            position = _seed_address(code, mask)
            while table[position] and table[position] != marker:
                position = (position + 1) & mask
            table[position] = marker
    return table


def _read_candidates(data, offsets, table, digits, error_rate):
    candidates = np.zeros(len(offsets) - 1, dtype=np.bool_)
    mask = len(table) - 1
    for index in range(len(candidates)):
        start, end = offsets[index], offsets[index + 1]
        length = end - start
        pieces = length * error_rate // 100 + 1
        stride = length // pieces
        if stride < _WIDTH:
            candidates[index] = True
            continue
        for reverse in range(2):
            for anchor in range(0, stride * pieces, stride):
                code = np.uint64(0)
                for offset in range(_WIDTH):
                    if reverse:
                        base = 3 - np.int64(digits[data[end - 1 - anchor - offset]])
                    else:
                        base = digits[data[start + anchor + offset]]
                    if not 0 <= base < 4:
                        break
                    code = (code << np.uint64(2)) | np.uint64(base)
                else:
                    marker = code + np.uint64(1)
                    position = _seed_address(code, mask)
                    while table[position] and table[position] != marker:
                        position = (position + 1) & mask
                    if table[position]:
                        candidates[index] = True
                        break
            if candidates[index]:
                break
    return candidates


_compile_table = njit(cache=False)(_build_table) if njit is not None else None
_screen_batch = njit(cache=False)(_read_candidates) if njit is not None else None


def seed_table(seeds):
    if _compile_table is None:
        return None
    packed = np.frombuffer(b"".join(seeds), dtype=np.uint8)
    table_size = 1 << max(0, 2 * (len(packed) // _WIDTH) - 1).bit_length()
    return _compile_table(packed, _DIGITS, table_size)


def candidate_reads(sequences, table, error_rate):
    if table is None:
        return (True,) * len(sequences)
    offsets = np.fromiter(accumulate((len(sequence) for sequence in sequences), initial=0),
                          dtype=np.int64, count=len(sequences) + 1)
    bases = np.frombuffer(b"".join(sequences), dtype=np.uint8)
    return _screen_batch(bases, offsets, table, _DIGITS, error_rate)
