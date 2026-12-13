"""Reuse PairHMM columns and reproduce the germline single-precision likelihoods."""

from collections import defaultdict
from functools import lru_cache
from math import log10
from os.path import commonprefix

import numpy as np

from .pair_hmm import forward_likelihood, germline_log10, njit, read_likelihoods, transition_rows

if njit is not None:
    from .germline_pair_hmm_vector import (
        add_product, fused_vector_likelihood, fused_vector_prefix_likelihoods, vector_likelihood,
        vector_prefix_likelihoods,
    )
else:
    from ctypes import CDLL, c_float

    vector_likelihood = vector_prefix_likelihoods = None
    fused_vector_likelihood = fused_vector_prefix_likelihoods = None
    _fused = CDLL(None).fmaf
    _fused.argtypes = (c_float, c_float, c_float)
    _fused.restype = c_float

    def add_product(left, right, total, fused):
        return np.float32(_fused(left, right, total)) if fused else total + left * right


_SCALED_PRIOR = np.float32(2. ** 120)
_MINIMUM_SCALED_RESULT = np.float32(1e-28)
_MINIMUM_NORMAL_FLOAT = np.float32(np.finfo(np.float32).tiny)
_SINGLE_ERRORS = np.asarray([10. ** float(-np.float32(q) / np.float32(10)) for q in range(94)], dtype=np.float32)


def _match_transitions():
    quality = -np.float32(.1) * np.arange(len(_SINGLE_ERRORS), dtype=np.float32)
    high, low = np.maximum.outer(quality, quality), np.minimum.outer(quality, quality)
    differences = high - low
    corrections = np.log10(1 + 10. ** (-.0001 * np.arange(80_001))).astype(np.float32)
    bins = (10_000 * differences + np.float32(.5)).astype(np.intp).clip(0, len(corrections) - 1)
    gap = 10. ** (high + np.where(differences < 8, corrections[bins], np.float32(0))).astype(float)
    # The original single-precision transition table uses this approximation to 1/ln(10).
    with np.errstate(divide="ignore"):
        return (10. ** (np.log1p(-np.minimum(1, gap)) * .434294)).astype(np.float32)


_SINGLE_STAY = _match_transitions()


def _single_rows(bases, qualities, insertion, deletion, continuation):
    rows = np.empty((len(bases), 8), dtype=np.float32)
    for i in range(len(bases)):
        error = _SINGLE_ERRORS[qualities[i]]
        extension = _SINGLE_ERRORS[continuation[i]]
        rows[i] = (np.float32(bases[i]), np.float32(1) - error, error / np.float32(3),
                   _SINGLE_STAY[insertion[i], deletion[i]], _SINGLE_ERRORS[insertion[i]],
                   _SINGLE_ERRORS[deletion[i]], extension, np.float32(1) - extension)
    return rows


def _single_forward(rows, haplotypes, prefixes, fused):
    height, width = len(rows), haplotypes.shape[1]
    reuse = len(haplotypes) > 1
    states = np.zeros((3, height + 1 if reuse else 2, width + 1), dtype=np.float32)
    match, insert, delete = states
    delete[0] = _SCALED_PRIOR / np.float32(width)
    log_prior = germline_log10(_SCALED_PRIOR) if fused else np.log10(_SCALED_PRIOR)
    result = np.empty(len(haplotypes))
    for h in range(len(haplotypes)):
        haplotype = haplotypes[h]
        start = prefixes[h] + 1
        for i in range(1, height + 1):
            previous, current = (i - 1, i) if reuse else ((i - 1) % 2, i % 2)
            pm, pi, pd = match[previous], insert[previous], delete[previous]
            m, x, d = match[current], insert[current], delete[current]
            base, correct, error, stay, ins, dele, extend, close = rows[i - 1]
            for j in range(start, width + 1):
                candidate = haplotype[j - 1]
                emission = correct if base == candidate or base == 78 or candidate == 78 else error
                match_or_insert = add_product(pi[j - 1], close, pm[j - 1] * stay, fused)
                matched = add_product(pd[j - 1], close, match_or_insert, fused) * emission
                inserted = add_product(pi[j], extend, pm[j] * ins, fused)
                deleted = add_product(d[j - 1], extend, m[j - 1] * dele, fused)
                # Flush subnormal state values without changing the worker's floating-point settings.
                m[j] = matched if matched >= _MINIMUM_NORMAL_FLOAT else np.float32(0)
                x[j] = inserted if inserted >= _MINIMUM_NORMAL_FLOAT else np.float32(0)
                d[j] = deleted if deleted >= _MINIMUM_NORMAL_FLOAT else np.float32(0)
            if not reuse:
                pd[0] = np.float32(0)
        terminal = height if reuse else height % 2
        match_sum = insert_sum = np.float32(0)
        for j in range(1, width + 1):
            match_sum += match[terminal, j]
            insert_sum += insert[terminal, j]
        probability = match_sum + insert_sum
        if probability >= _MINIMUM_SCALED_RESULT:
            result[h] = (germline_log10(probability) if fused else np.log10(probability)) - log_prior
        else:
            result[h] = np.nan
    return result


_make_single_rows = njit(cache=True, nogil=True)(_single_rows) if njit is not None else _single_rows
_single_probabilities = njit(cache=True, nogil=True)(_single_forward) if njit is not None else _single_forward
_NO_PREFIX = np.zeros(1, dtype=np.intp)


def _prefix_likelihoods(rows, haplotypes, prefixes):
    height, width = len(rows), haplotypes.shape[1]
    states = np.zeros((4, height + 1, width + 1))
    match, insert, delete, maxima = states
    delete[0] = 1. / width
    result = np.empty(len(haplotypes))
    for index in range(len(haplotypes)):
        haplotype = haplotypes[index]
        start = prefixes[index] + 1
        minimum = 1.
        for i in range(1, height + 1):
            base, match_prob, mismatch_prob, stay, ins_prob, del_prob, extend, close = rows[i - 1]
            for j in range(start, width + 1):
                candidate = haplotype[j - 1]
                emission = match_prob if base == candidate or base == 78 or candidate == 78 else mismatch_prob
                matched = emission * (match[i - 1, j - 1] * stay + insert[i - 1, j - 1] * close
                                      + delete[i - 1, j - 1] * close)
                inserted = match[i - 1, j] * ins_prob + insert[i - 1, j] * extend
                deleted = match[i, j - 1] * del_prob + delete[i, j - 1] * extend
                match[i, j], insert[i, j], delete[i, j] = matched, inserted, deleted
                maxima[i, j] = max(maxima[i, j - 1], matched, inserted, deleted)
            minimum = min(minimum, maxima[i, width])
        # The standard forward routine rescales any row below this limit.
        if minimum < 1e-100:
            result[index] = np.nan
            continue
        probability = residual = 0.
        for j in range(width + 1):
            term = match[height, j] + insert[height, j] - residual
            updated = probability + term
            residual = (updated - probability) - term
            probability = updated
        result[index] = log10(probability) if probability else -np.inf
    return result


_fast_prefix_likelihoods = njit(cache=True, nogil=True)(_prefix_likelihoods) if njit is not None else None


@lru_cache(maxsize=32)
def _groups(haplotypes):
    by_length = defaultdict(list)
    for index, bases in enumerate(haplotypes):
        by_length[len(bases)].append((bases.upper(), index))
    groups = []
    for width, members in by_length.items():
        members.sort()
        sequences, original_indices = zip(*members, strict=True)
        prefixes = [0, *(len(commonprefix(pair)) for pair in zip(sequences, sequences[1:]))]
        if width and sum(prefixes) >= width:
            sequences_array = np.frombuffer(b"".join(sequences), dtype=np.uint8).reshape(-1, width)
            groups.append((sequences, original_indices, sequences_array, np.asarray(prefixes)))
        else:
            groups.append((sequences, original_indices, None, None))
    return groups


def read_prefix_likelihoods(read, haplotypes):
    if _fast_prefix_likelihoods is None or len(haplotypes) < 3:
        return read_likelihoods(read, haplotypes)
    rows = transition_rows(read)
    scores = [0.] * len(haplotypes)
    for sequences, indices, sequence_array, prefixes in _groups(haplotypes):
        if sequence_array is None:
            for index, sequence in zip(indices, sequences, strict=True):
                scores[index] = forward_likelihood(rows, sequence)
        else:
            batch = _fast_prefix_likelihoods(rows, sequence_array, prefixes)
            for index, sequence, score in zip(indices, sequences, batch, strict=True):
                scores[index] = forward_likelihood(rows, sequence) if np.isnan(score) else score
    return tuple(scores)


def read_single_precision_likelihoods(read, haplotypes, *, fused=False):
    """Score with scaled float32 states and recompute extreme probabilities in double precision."""
    length = len(read.bases)
    rows = _make_single_rows(read.bases.upper(), read.qualities,
                             read.insertion_qualities or bytes([45]) * length,
                             read.deletion_qualities or bytes([45]) * length,
                             read.gap_continuation or bytes([10]) * length)
    scores = [0.] * len(haplotypes)
    double_rows = None
    vector_rows = None
    vector = fused_vector_likelihood if fused else vector_likelihood
    vector_prefix = fused_vector_prefix_likelihoods if fused else vector_prefix_likelihoods
    for sequences, indices, sequence_array, prefixes in _groups(haplotypes):
        width = len(sequences[0])
        if not width:
            raise ValueError("PairHMM requires a nonempty haplotype")
        # The full diagonal buffer stays within twice the scalar prefix buffer when the read fits.
        use_vector = vector is not None and min(length, width) >= 16
        if use_vector and (sequence_array is None or length <= width):
            if vector_rows is None:
                vector_rows = np.ascontiguousarray(rows.T)
            if sequence_array is not None:
                batch = vector_prefix(vector_rows, sequence_array, prefixes, _SCALED_PRIOR, _MINIMUM_SCALED_RESULT)
            else:
                batch = [vector(vector_rows, np.frombuffer(sequence, dtype=np.uint8),
                                _SCALED_PRIOR, _MINIMUM_SCALED_RESULT) for sequence in sequences]
        elif sequence_array is not None:
            batch = _single_probabilities(rows, sequence_array, prefixes, fused)
        else:
            batch = [_single_probabilities(rows, np.frombuffer(sequence, dtype=np.uint8)[None, :],
                                           _NO_PREFIX, fused)[0]
                     for sequence in sequences]
        for index, sequence, score in zip(indices, sequences, batch, strict=True):
            if np.isnan(score):
                if double_rows is None:
                    double_rows = transition_rows(read)
                score = forward_likelihood(double_rows, sequence)
            scores[index] = score
    return tuple(scores)
