"""Prepare RNA mates before the ordered alignment pass."""

from nextneopi.immune_quality import read_quality_island
from nextneopi.immune_seed_sampling import ALPHABET_CODES, REVERSAL

try:
    from numba import njit
except ImportError:
    njit = None

_MASK = (1 << 64) - 1


def _scramble(value):
    value &= _MASK
    value = ((~value) + (value << 21)) & _MASK
    value ^= value >> 24
    value = (value * 265) & _MASK
    value ^= value >> 14
    value = (value * 21) & _MASK
    value ^= value >> 28
    return (value + (value << 31)) & _MASK


def resolve(sequence, quality):
    """Resolve each mate's Ns independently, before trimming or seeding."""
    if len(sequence) != len(quality):
        raise ValueError("Sequence and quality lengths differ")
    sequence = sequence.upper()
    if sequence.strip("AGCTN"):
        raise ValueError("The RNA read alphabet is ACGTN")
    if "N" not in sequence:
        return sequence, quality
    state = 1
    for a, b in zip(sequence, reversed(sequence.translate(REVERSAL)), strict=True):
        state = (31 * state + ALPHABET_CODES[a] + ALPHABET_CODES[b]) & _MASK
    bases = list(sequence)
    scores = bytearray(quality)
    for i, base in enumerate(sequence):
        if base == "N":
            state = _scramble(state + i)
            code = _scramble(state)
            if code >= 1 << 63:
                code -= 1 << 64
            bases[i] = "AGCT"[abs(code) % 4]
            scores[i] = 0
    return "".join(bases), bytes(scores)


def prepare(sequence, quality, preset):
    """Take already decoded Phred qualities and retain the clipped tips."""
    from nextneopi.immune_clonotypes import Read

    sequence, quality = resolve(sequence, quality)
    start, stop = read_quality_island(quality, preset.trim_quality, preset.trim_window)
    return Read(
        sequence[start:stop],
        tuple(quality[start:stop]),
        (sequence[:start], sequence[stop:]),
    )


def _placement(longer, shorter, q, r, width, minimum, identity):
    n, m = len(longer), len(shorter)
    allowed = int(width * (1.0 - identity) + 0.5)
    for i in range(n - width + 1):
        missed = 0
        for k in range(width):
            if longer[i + k] != shorter[k] and longer[i + k] != shorter[m - width + k]:
                missed += 1
                if missed > allowed:
                    break
        if missed > allowed:
            continue
        # Test the leading motif before the trailing one at each position.
        for trailing in range(2):
            size = min(i + width, m) if trailing else min(n - i, m)
            x = i + width - size if trailing else i
            y = m - size if trailing else 0
            match = total = 0
            for k in range(size):
                weight = min(q[x + k], r[y + k])
                total += weight
                if longer[x + k] == shorter[y + k]:
                    match += weight
            if match >= minimum and total and match / total >= identity:
                # A suffix match keeps its original score, but cannot put
                # the start of the short read to the right of the long one.
                return min(0, i + width - m) if trailing else i
    return n


if njit is not None:
    _placement = njit(nogil=True)(_placement)


def consensus(first, second, delta):
    """MaxSubtraction. Equal-quality conflicts retain the first argument."""
    bases = list(first.sequence)
    quality = list(first.quality)
    for j, (base, q) in enumerate(zip(second.sequence, second.quality, strict=True)):
        i = delta + j
        if not 0 <= i < len(bases):
            continue
        if base == bases[i]:
            quality[i] = max(q, quality[i])
        else:
            if q > quality[i]:
                bases[i] = base
            quality[i] = max(1, abs(q - quality[i]))
    if delta < 0:
        return type(first)(
            second.sequence[:-delta] + "".join(bases),
            second.quality[:-delta] + tuple(quality),
        )
    start = len(bases) - delta
    return type(first)(
        "".join(bases) + second.sequence[start:],
        tuple(quality) + second.quality[start:],
    )


def overlap(a, b, preset):
    """Return the preliminary consensus in the longer mate's comparison order."""
    longer, shorter = (
        (b.reverse(), a) if len(b.sequence) > len(a.sequence) else (a, b.reverse())
    )
    if len(shorter.sequence) < preset.minimum_mate_overlap:
        return None
    offset = _placement(
        longer.sequence.encode("ascii"),
        shorter.sequence.encode("ascii"),
        bytes(longer.quality),
        bytes(shorter.quality),
        min(62, preset.minimum_mate_overlap),
        preset.minimum_mate_match_quality,
        preset.minimum_mate_identity,
    )
    if offset == len(longer.sequence):
        return None
    return consensus(longer, shorter, offset)
