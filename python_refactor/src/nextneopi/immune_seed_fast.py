# SPDX-License-Identifier: Apache-2.0
# Numerical adaptation of immune_seed_sampling, based on MiLib 2.3.0
# Copyright (c) 2022 MiLaboratories Inc.
# WELL19937c adapted from Apache Commons Math, Copyright The Apache Software Foundation.
"""Optional compiled seed sampling for the existing V/J alignment code."""

from . import immune_seed_sampling as reference

try:
    import numpy as np
    from numba import njit
except ImportError:
    njit = None

MASK = (1 << 32) - 1
PREFIX = reference.nucleotide_alphabet_hash()
TRANSLATE = bytes(reference.ALPHABET_CODES.get(chr(i), 255) for i in range(256))


if njit is None:
    Well19937c = reference.Well19937c
    merged_read_seed = reference.merged_read_seed
    mapper_seed_positions = reference.mapper_seed_positions
else:

    @njit(cache=True)
    def _hash(encoded):
        value = 0
        # The alphabet fingerprint is one complete, little-endian block.
        for i in range(-4, len(encoded), 4):
            word = PREFIX
            if i >= 0:
                word = 0
                for j in range(min(4, len(encoded) - i)):
                    word |= encoded[i + j] << (8 * j)
            word = (word * 0xCC9E2D51) & MASK
            word = ((word << 15) | (word >> 17)) & MASK
            value ^= (word * 0x1B873593) & MASK
            if i + 4 <= len(encoded):
                value = ((value << 13) | (value >> 19)) & MASK
                value = (value * 5 + 0xE6546B64) & MASK
        value ^= len(encoded) + 4
        value = ((value ^ (value >> 16)) * 0x85EBCA6B) & MASK
        value = ((value ^ (value >> 13)) * 0xC2B2AE35) & MASK
        value ^= value >> 16
        if value >= 1 << 31:
            value -= 1 << 32
        return 31 * (31 + value)

    def merged_read_seed(sequence):
        if not isinstance(sequence, str) or not sequence.isascii():
            return reference.merged_read_seed(sequence)
        encoded = sequence.encode("ascii").translate(TRANSLATE)
        if 255 in encoded:
            return reference.merged_read_seed(sequence)
        return _hash(encoded)

    @njit(cache=True)
    def _init(hi, lo):
        pool = np.empty(624, np.int64)
        pool[0] = hi
        pool[1] = lo
        for i in range(2, 624):
            prev = pool[i - 2]
            if prev >= 1 << 31:
                prev -= 1 << 32
            pool[i] = (1812433253 * (prev ^ (prev >> 30)) + i) & MASK
        return pool

    @njit(cache=True)
    def _draw(pool, index):
        prev, prev2 = (index - 1) % 624, (index - 2) % 624
        x0 = pool[index]
        x1 = pool[(index + 70) % 624]
        x2 = pool[(index + 179) % 624]
        x3 = pool[(index + 449) % 624]
        tail = (pool[prev] & 0x80000000) | (pool[prev2] & 0x7FFFFFFF)
        z1 = (x0 ^ (x0 << 25) ^ x1 ^ (x1 >> 27)) & MASK
        z2 = (x2 >> 9) ^ x3 ^ (x3 >> 1)
        merged = z1 ^ z2
        top = (tail ^ z1 ^ (z1 << 9) ^ z2 ^ (z2 << 21) ^ merged ^ (merged >> 21)) & MASK
        pool[index] = merged
        pool[prev] = top
        pool[prev2] &= 0x80000000
        top ^= (top << 7) & 0xE46E1700
        top ^= (top << 15) & 0x9B868000
        return prev, top >> 1

    @njit(cache=True)
    def _sample(encoded, start, pool, index, minimum, bound, word):
        final = len(encoded) - word
        position = start
        result = []
        while True:
            for i in range(position, position + word):
                if encoded[i] > 3:
                    break
            else:
                result.append(position)
            if position == final:
                break
            index, value = _draw(pool, index)
            if bound & (bound - 1) == 0:
                delta = (bound * value) >> 31
            else:
                while value >= (1 << 31) // bound * bound:
                    index, value = _draw(pool, index)
                delta = value % bound
            position = min(position + minimum + delta, final)
        return result, index

    class Well19937c(reference.Well19937c):
        def __init__(self, seed):
            self.pool = _init((seed >> 32) & MASK, seed & MASK)
            self.index = 0

        def next_31bits(self):
            self.index, value = _draw(self.pool, self.index)
            return value

    def mapper_seed_positions(
        sequence, start, random, min_distance, max_distance, word=5
    ):
        if (
            type(random) is not Well19937c
            or not isinstance(sequence, str)
            or not sequence.isascii()
            or start < 0
            or word < 1
            or not 0 < min_distance <= max_distance <= 1 << 31
        ):
            return reference.mapper_seed_positions(
                sequence, start, random, min_distance, max_distance, word
            )
        if len(sequence) - word <= start:
            return []
        encoded = sequence.encode("ascii").translate(TRANSLATE)
        positions, random.index = _sample(
            encoded,
            start,
            random.pool,
            random.index,
            min_distance,
            max_distance - min_distance + 1,
            word,
        )
        return positions
