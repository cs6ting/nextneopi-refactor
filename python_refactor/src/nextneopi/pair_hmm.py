"""Three-state PairHMM forward likelihoods for DNA reads and candidate haplotypes."""

from dataclasses import dataclass
from math import exp, floor, frexp, inf, log, log10, pi

import numpy as np

try:
    from numba import njit
    from numba.extending import register_jitable
except ImportError:
    njit = None
    register_jitable = None


_ERROR = tuple(10.0 ** (-quality / 10) for quality in range(94))
_UNKNOWN = ord("N")
_PCR_CAPS = np.array([max(10, floor(41.5 - exp(n / (3 * pi)))) for n in range(21)], dtype=np.uint8)


def germline_log10(value):
    """Convert a positive normal float32 with the baseline image's split logarithm."""
    mantissa, exponent = frexp(value)
    if exponent > 0:
        mantissa *= 2
        exponent -= 1
    # Round each term in float32. One ULP in the terminal result can break a haplotype tie.
    power = np.float32(exponent)
    log_mantissa = np.float32(log(mantissa))
    low = power * np.float32(7.9034151668e-7) + np.float32(4.3429449201e-1) * log_mantissa
    return low + power * np.float32(3.0102920532e-1)


if register_jitable is not None:
    germline_log10 = register_jitable(inline="always")(germline_log10)


@dataclass(frozen=True)
class ReadLikelihoodInput:
    bases: bytes
    qualities: bytes
    insertion_qualities: bytes | None = None
    deletion_qualities: bytes | None = None
    gap_continuation: bytes | None = None

    def __post_init__(self) -> None:
        if not self.bases:
            raise ValueError("PairHMM requires a nonempty read")
        for values in (self.qualities, self.insertion_qualities, self.deletion_qualities, self.gap_continuation):
            if values is not None and (len(values) != len(self.bases) or max(values) >= len(_ERROR)):
                raise ValueError("PairHMM quality arrays require one Phred score (0–93) per read base")


def transition_rows(read: ReadLikelihoodInput):
    """Build the emission and state transitions for one read."""
    length = len(read.bases)
    transition_rows = []
    for base, quality, ins, deletion, continuation in zip(
        read.bases.upper(), read.qualities,
        read.insertion_qualities if read.insertion_qualities is not None else bytes([45]) * length,
        read.deletion_qualities if read.deletion_qualities is not None else bytes([45]) * length,
        read.gap_continuation if read.gap_continuation is not None else bytes([10]) * length,
        strict=True,
    ):
        base_error, ins_prob, del_prob, extension = (_ERROR[q] for q in (quality, ins, deletion, continuation))
        transition_rows.append((base, 1 - base_error, base_error / 3, max(1 - ins_prob - del_prob, 0.0),
                                ins_prob, del_prob, extension, 1 - extension))
    return np.asarray(transition_rows) if njit is not None else transition_rows


def read_likelihoods(read: ReadLikelihoodInput, haplotypes: tuple[bytes, ...]) -> tuple[float, ...]:
    """Score one read against each haplotype in input order, using log10 probabilities."""
    rows = transition_rows(read)
    return tuple(forward_likelihood(rows, haplotype.upper()) for haplotype in haplotypes)


def _forward_states(rows, haplotype, states) -> float:
    width = len(haplotype)
    last_match, last_insert, last_delete = states[0], states[1], states[2]
    match, insert, delete = states[3], states[4], states[5]
    # A read can start at any haplotype base. The padded first row holds the start prior.
    for j in range(width + 1):
        last_delete[j] = 1.0 / width
    scale = 0.0
    for base, match_prob, mismatch_prob, stay, ins_prob, del_prob, extend, close in rows:
        maximum = 0.0
        for j, candidate in enumerate(haplotype, 1):
            emission = match_prob if base == candidate or base == _UNKNOWN or candidate == _UNKNOWN else mismatch_prob
            match[j] = emission * (last_match[j - 1] * stay + last_insert[j - 1] * close + last_delete[j - 1] * close)
            insert[j] = last_match[j] * ins_prob + last_insert[j] * extend
            delete[j] = match[j - 1] * del_prob + delete[j - 1] * extend
            maximum = max(maximum, match[j], insert[j], delete[j])

        if maximum == 0:
            return -inf
        if maximum < 1e-100:
            factor = 1 / maximum
            scale += log10(maximum)
            for j in range(1, width + 1):
                match[j] *= factor
                insert[j] *= factor
                delete[j] *= factor
        match, last_match = last_match, match
        insert, last_insert = last_insert, insert
        delete, last_delete = last_delete, delete
        # Only the initial row has a nonzero deletion prior in the padded column.
        delete[0] = 0.0

    # A trailing deletion consumes no additional read and must not duplicate end paths.
    probability = residual = 0.0
    for j in range(width + 1):
        term = last_match[j] + last_insert[j] - residual
        updated = probability + term
        residual = (updated - probability) - term
        probability = updated
    return log10(probability) + scale if probability else -inf


_fast_states = njit(cache=True, nogil=True)(_forward_states) if njit is not None else None


def forward_likelihood(rows, haplotype: bytes) -> float:
    if not haplotype:
        raise ValueError("PairHMM requires a nonempty haplotype")
    width = len(haplotype) + 1
    if _fast_states is not None:
        return _fast_states(rows, haplotype, np.zeros((6, width)))
    return _forward_states(rows, haplotype, [[0.0] * width for _ in range(6)])


def _repeat_count(bases, unit_start, size, offset, direction):
    count = 0
    while 0 <= offset and offset + size <= len(bases):
        for i in range(size):
            if bases[unit_start + i] != bases[offset + i]:
                return count
        count += 1
        offset += direction * size
    return count


# Compile the scan inside the PCR kernel. Independent on-disk signatures for
# the two scan directions can race when multiple processes start on a cold cache.
_repetitions = register_jitable(_repeat_count) if register_jitable is not None else _repeat_count


def _pcr_qualities(bases):
    output = np.full(len(bases), 45, dtype=np.uint8)
    for boundary in range(1, len(bases)):
        size = 1
        forward = 1
        for candidate in range(1, min(8, len(bases) - boundary) + 1):
            count = _repetitions(bases, boundary, candidate, boundary, 1)
            if count > 1:
                size, forward = candidate, count
                break
        backward = _repetitions(bases, boundary, size, boundary - size, -1)
        output[boundary - 1] = _PCR_CAPS[min(20, forward + backward)]
    return output


_apply_pcr_model = njit(cache=True, nogil=True)(_pcr_qualities) if njit is not None else _pcr_qualities


def conservative_indel_qualities(bases: bytes) -> bytes:
    """Cap insertion and deletion qualities by local tandem-repeat length."""
    return _apply_pcr_model(bases).tobytes()
