# SPDX-License-Identifier: Apache-2.0
# Python adaptation of the seed alignment methods in MiLib 2.3.0.
# Copyright (c) 2022 MiLaboratories Inc.
# WELL19937c adapted from Apache Commons Math, Copyright The Apache Software Foundation.
"""Seed sampling for the opt-in DNA junction verifier."""

MASK32 = (1 << 32) - 1
ALPHABET_CODES = {base: i for i, base in enumerate("AGCTNRYSWKMBDHV")}
REVERSAL = str.maketrans("AGCTNRYSWKMBDHV", "TCGANYRSWMKVHDB")


def signed32(value):
    value &= MASK32
    return value - (1 << 32) if value >= 1 << 31 else value


def rotate_left_32(word, width):
    word &= MASK32
    return ((word << width) | (word >> (32 - width))) & MASK32


def nucleotide_alphabet_hash():
    h = (~1 + (1 << 15)) & MASK32
    h ^= h >> 12
    h = (h * 5) & MASK32
    h ^= h >> 4
    h = (h * 2057) & MASK32
    return h ^ (h >> 16)


def murmur3_32(data):
    def mix(word):
        return (rotate_left_32(word * 0xCC9E2D51, 15) * 0x1B873593) & MASK32

    value = 0
    whole = len(data) // 4 * 4
    for begin in range(0, whole, 4):
        word = int.from_bytes(data[begin : begin + 4], byteorder="little")
        value ^= mix(word)
        value = (rotate_left_32(value, 13) * 5 + 0xE6546B64) & MASK32
    if whole != len(data):
        value ^= mix(int.from_bytes(data[whole:], byteorder="little"))
    value ^= len(data)
    value = ((value ^ (value >> 16)) * 0x85EBCA6B) & MASK32
    value = ((value ^ (value >> 13)) * 0xC2B2AE35) & MASK32
    return signed32(value ^ (value >> 16))


def merged_read_seed(sequence):
    coded = bytes(ALPHABET_CODES[base] for base in sequence)
    return 31 * (31 + murmur3_32(nucleotide_alphabet_hash().to_bytes(4, "little") + coded))


class Well19937c:
    """WELL19937c state and bounded draws from Apache Commons Math 3.6.1."""

    def __init__(self, seed):
        self.pool = [(seed >> 32) & MASK32, seed & MASK32]
        for i in range(2, 624):
            prev = signed32(self.pool[i - 2])
            self.pool.append((1812433253 * (prev ^ (prev >> 30)) + i) & MASK32)
        self.index = 0

    def next_31bits(self):
        pool, index = self.pool, self.index
        prev, prev2 = (index - 1) % 624, (index - 2) % 624
        x0, x1, x2, x3 = (
            pool[index],
            pool[(index + 70) % 624],
            pool[(index + 179) % 624],
            pool[(index + 449) % 624],
        )
        tail = (pool[prev] & 0x80000000) | (pool[prev2] & 0x7FFFFFFF)
        z1 = (x0 ^ (x0 << 25) ^ x1 ^ (x1 >> 27)) & MASK32
        z2 = (x2 >> 9) ^ x3 ^ (x3 >> 1)
        merged = z1 ^ z2
        top = (tail ^ z1 ^ (z1 << 9) ^ z2 ^ (z2 << 21) ^ merged ^ (merged >> 21)) & MASK32
        pool[index], pool[prev], pool[prev2] = merged, top, pool[prev2] & 0x80000000
        self.index = prev
        top ^= (top << 7) & 0xE46E1700
        top ^= (top << 15) & 0x9B868000
        return top >> 1

    def uniform(self, bound):
        value = self.next_31bits()
        if bound & (bound - 1) == 0:
            return (bound * value) >> 31
        while value >= (1 << 31) // bound * bound:
            value = self.next_31bits()
        return value % bound


def mapper_seed_positions(sequence, start, random, min_distance, max_distance, word=5):
    final = len(sequence) - word
    if final <= start:
        return []
    output = []
    position = start
    while position < final:
        if all(c in "ACGT" for c in sequence[position : position + word]):
            output.append(position)
        position += min_distance + random.uniform(max_distance - min_distance + 1)
    if all(c in "ACGT" for c in sequence[final:]):
        output.append(final)
    return output
