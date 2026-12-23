"""Array evaluation of the short-read BAQ forward and backward recurrences."""

from math import log1p

import numpy as np
from numba import njit

MATCHES = np.array([symbol in (65, 67, 71, 84) for symbol in range(256)])


@njit(cache=True, nogil=True)
def _banded(reference, sequence, qualities, band, errors, gap_open, gap_extend):
    nr, nq = len(reference), len(sequence)
    band = max(abs(nr - nq), min(band, max(nr, nq)))
    width = min(nr, 2 * band + 1)
    starts = np.empty(nq, dtype=np.int32)
    sizes = np.empty(nq, dtype=np.int32)
    emission = np.zeros((nq, width))
    f = np.zeros((nq, width + 2, 3))
    scales = np.empty(nq)
    posterior = np.zeros((nq, 3), dtype=np.int32)
    posterior[:, 0] = -1

    stop = 1 / (2 * nq + 2)
    mm = (1 - 2 * gap_open) * (1 - stop)
    mi = md = gap_open * (1 - stop)
    im, ii = (1 - gap_extend) * (1 - stop), gap_extend * (1 - stop)
    dm, dd = 1 - gap_extend, gap_extend
    match_start = (1 - gap_open) / nr
    insert_start = 0.25 * gap_open / nr
    for i in range(nq):
        start, end = max(1, i + 1 - band), min(nr, i + 1 + band)
        starts[i], sizes[i] = start, end - start + 1
        error = np.float64(errors[qualities[i]])
        base = sequence[i]
        if i == 0:
            total = 0.0
            for j in range(1, sizes[i] + 1):
                ref_base = reference[start + j - 2]
                p = (1.0 if not MATCHES[base] or not MATCHES[ref_base]
                     else 1 - error if ref_base == base else error * 0.33333333333)
                emission[i, j - 1] = p
                match = p * match_start
                f[i, j, 0], f[i, j, 1] = match, insert_start
                total += match + insert_start
            scales[i] = total
            continue

        inv = 1 / scales[i - 1] if scales[i - 1] else 0.0
        mm_scaled, im_scaled, dm_scaled = mm * inv, im * inv, dm * inv
        mi_scaled, ii_scaled = 0.25 * mi * inv, 0.25 * ii * inv
        previous_shift = start - starts[i - 1]
        left_m = left_d = total = 0.0
        for j in range(1, sizes[i] + 1):
            ref_base = reference[start + j - 2]
            p = (1.0 if not MATCHES[base] or not MATCHES[ref_base]
                 else 1 - error if ref_base == base else error * 0.33333333333)
            emission[i, j - 1] = p
            above = j + previous_shift
            # The padded cells outside the previous band contribute zero.
            match = p * (mm_scaled * f[i - 1, above - 1, 0] + im_scaled * f[i - 1, above - 1, 1]
                         + dm_scaled * f[i - 1, above - 1, 2])
            insertion = mi_scaled * f[i - 1, above, 0] + ii_scaled * f[i - 1, above, 1]
            deletion = md * left_m + dd * left_d
            f[i, j, 0], f[i, j, 1], f[i, j, 2] = match, insertion, deletion
            left_m, left_d = match, deletion
            total += match + insertion + deletion
        scales[i] = total
    if np.any(scales == 0):
        return posterior

    last_scale = scales[nq - 1]
    end_probability = 0.0
    for j in range(1, sizes[nq - 1] + 1):
        end_probability += (f[nq - 1, j, 0] / last_scale) * stop + (f[nq - 1, j, 1] / last_scale) * stop
    if not end_probability:
        return posterior
    final = stop / last_scale / end_probability
    backward = np.zeros((width + 3, 2))
    updated = np.zeros_like(backward)
    for j in range(1, sizes[nq - 1] + 1):
        backward[j, 0] = backward[j, 1] = final
    for i in range(nq - 1, -1, -1):
        inv = 1 / scales[i]
        maximum = denominator = 0.0
        column, state = -1, 0
        for j in range(1, sizes[i] + 1):
            match = inv * f[i, j, 0] * backward[j, 0]
            insertion = inv * f[i, j, 1] * backward[j, 1]
            denominator += match + insertion
            if insertion > match:
                candidate, candidate_state = insertion, 1
            else:
                candidate, candidate_state = match, 0
            if candidate > maximum:
                maximum, column, state = candidate, starts[i] + j - 2, candidate_state
        if denominator:
            probability = min(1.0, maximum / denominator)
            phred = int(-4.343 * log1p(-probability) + 0.499) if probability < 1 else 99
            posterior[i, 0], posterior[i, 1], posterior[i, 2] = column, state, 99 if phred > 100 else phred
        if i == 0:
            break
        updated.fill(0)
        unscaled_right_del = 0.0
        inv_previous = 1 / scales[i - 1]
        shift = starts[i - 1] - starts[i]
        for j in range(sizes[i - 1], 0, -1):
            k = j + shift
            next_match = (emission[i, k] * backward[k + 1, 0]) if 0 <= k < sizes[i] else 0.0
            next_insert = 0.25 * backward[k, 1]
            match = mm * next_match + mi * next_insert + md * unscaled_right_del
            insertion = im * next_match + ii * next_insert
            deletion = (dm * next_match + dd * unscaled_right_del) if i > 1 else 0.0
            updated[j, 0], updated[j, 1] = match * inv_previous, insertion * inv_previous
            unscaled_right_del = deletion
        backward, updated = updated, backward
    return posterior


@njit(cache=True, nogil=True)
def _adjust(reference, sequence, qualities, band, errors, gap_open, gap_extend, blocks, window_start):
    states = _banded(reference, sequence, qualities, band, errors, gap_open, gap_extend)
    result = qualities.copy()
    for ref_start, query_start, length in blocks:
        stop = min(query_start + length, len(qualities))
        expected = ref_start - window_start - query_start
        best = 0
        for i in range(query_start, stop):
            if states[i, 1] == 0 and states[i, 0] == expected + i:
                best = max(best, states[i, 2])
            result[i] = min(result[i], best)
        best = 0
        for i in range(stop - 1, query_start - 1, -1):
            if states[i, 1] == 0 and states[i, 0] == expected + i:
                best = max(best, states[i, 2])
            result[i] = min(result[i], best)
    return result


def adjusted_qualities(reference, sequence, qualities, band, errors, gap_open, gap_extend, blocks, window_start):
    ref = np.frombuffer(reference.encode("ascii", errors="replace"), dtype=np.uint8)
    seq = np.frombuffer(sequence.encode("ascii", errors="replace"), dtype=np.uint8)
    result = _adjust(ref, seq, np.asarray(qualities, dtype=np.uint8), band, np.asarray(errors),
                     gap_open, gap_extend, np.asarray(blocks, dtype=np.int64), window_start)
    return result.tolist()


@njit(cache=True, nogil=True)
def _single_block(reference, sequence, qualities, errors, gap_open, gap_extend, offset):
    states = _banded(reference, sequence, qualities, 7, errors, gap_open, gap_extend)
    result = np.empty(len(qualities), dtype=np.uint8)
    best = 0
    for i in range(len(qualities)):
        if states[i, 1] == 0 and states[i, 0] == offset + i:
            best = max(best, states[i, 2])
        result[i] = min(qualities[i], best)
    best = 0
    for i in range(len(qualities) - 1, -1, -1):
        if states[i, 1] == 0 and states[i, 0] == offset + i:
            best = max(best, states[i, 2])
        result[i] = min(result[i], best)
    return result


def single_block_qualities(reference, sequence, qualities, errors, gap_open, gap_extend, offset):
    return _single_block(reference.encode("ascii", errors="replace"), sequence.encode("ascii", errors="replace"),
                         qualities, errors, gap_open, gap_extend, offset).tolist()
