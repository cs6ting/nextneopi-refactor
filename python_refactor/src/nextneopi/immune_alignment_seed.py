"""Deterministic alignment sampling for the optional 4.7.0 replay."""

from .immune_seed_sampling import ALPHABET_CODES, REVERSAL

_MASK64 = (1 << 64) - 1


def alignment_seed_470(first: str, *remaining: str) -> int:
    """Use the original ordered targets before overlap merging.

    Each target contributes equally in both strand orientations. Reduce the
    two-level polynomial modulo 2**64, then return a signed JVM long.
    """
    seed = 1
    for target in (first, *remaining):
        strand = 1
        for base, opposite in zip(target, reversed(target.translate(REVERSAL))):
            strand = (
                31 * strand + ALPHABET_CODES[base] + ALPHABET_CODES[opposite]
            ) & _MASK64
        seed = (31 * seed + strand) & _MASK64
    return seed if seed < 1 << 63 else seed - (1 << 64)
