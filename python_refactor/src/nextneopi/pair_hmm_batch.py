"""Conservative window batching for the optional single-precision CUDA backend."""

from collections import Counter
from contextvars import ContextVar
from functools import lru_cache
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np

from .germline_pair_hmm import (_make_single_rows, _SCALED_PRIOR, _MINIMUM_SCALED_RESULT,
                                read_single_precision_likelihoods)
from .pair_hmm import forward_likelihood, germline_log10, njit, transition_rows

_ACTIVE = ContextVar("pair_hmm_accelerator", default=None)


def enabled():
    return _ACTIVE.get() is not None


def run_cuda_shard(function, *args):
    """Limit acceleration to this explicitly opted-in shard, then restore the caller."""
    stats = Counter()
    token = _ACTIVE.set(stats)
    try:
        result = function(*args)
    finally:
        _ACTIVE.reset(token)
    trace = os.environ.get("NEXTNEOPI_PAIRHMM_TRACE")
    if trace:
        from tempfile import NamedTemporaryFile

        with NamedTemporaryFile(dir=trace, mode="w", prefix="shard-", delete=False) as stream:
            json.dump({"pid": os.getpid(), **stats}, stream)
        path = Path(stream.name)
        path.replace(path.with_suffix(".json"))
    return result


@lru_cache(maxsize=1)
def _kernel(pid):
    from .pair_hmm_cuda import Kernel
    return Kernel()


def _finish(probabilities):
    result = np.empty(probabilities.shape, dtype=np.float64)
    prior = germline_log10(_SCALED_PRIOR)
    for i in range(probabilities.shape[0]):
        for j in range(probabilities.shape[1]):
            p = probabilities[i, j]
            if p >= _MINIMUM_SCALED_RESULT:
                result[i, j] = germline_log10(p) - prior
            else:
                result[i, j] = np.nan
    return result


_finish_batch = njit(cache=True, nogil=True)(_finish) if njit is not None else _finish


def _rows(read):
    n = len(read.bases)
    return _make_single_rows(read.bases.upper(), read.qualities,
                             read.insertion_qualities or bytes([45])*n,
                             read.deletion_qualities or bytes([45])*n,
                             read.gap_continuation or bytes([10])*n)


def _offsets(lengths):
    result = np.empty(len(lengths)+1, dtype=np.int32)
    result[0] = 0
    np.cumsum(lengths, dtype=np.int32, out=result[1:])
    return result


def score_batch(inputs, candidates):
    """Maintain read order, candidate order and per-pair CPU underflow handling."""
    stats = _ACTIVE.get()
    if stats is None:
        raise RuntimeError("CUDA PairHMM was not selected for this shard")
    start = perf_counter()
    reads = list(inputs)
    n, h = len(reads), len(candidates)
    allocated = perf_counter()
    stats["input_s"] += allocated - start
    lengths = [len(read.bases) for read in reads]
    widths = [len(seq) for seq in candidates]
    pairs = n*h
    cells = sum(lengths)*sum(widths)
    stats["windows"] += 1
    stats["read_calls"] += n
    stats["pairs"] += pairs
    stats["cells"] += cells
    # Do not pay a PCIe round trip for tiny windows. Reads above the five-row
    # warp limit and unusual candidate sizes keep the original CPU path.
    tiny = pairs < 128 or cells < 1_000_000
    if (tiny or njit is None or not all(widths) or max(lengths) > 160 or max(widths) > 1 << 20
            or sum(widths) > 1 << 24 or h > 4096):
        result = [read_single_precision_likelihoods(read, candidates, fused=True) for read in reads]
        stats["cpu_pairs"] += pairs
        stats["cpu_s"] += perf_counter() - allocated
        stats["small_pairs" if tiny else "unsupported_pairs"] += pairs
        return result

    pre_init = perf_counter()
    kernel = _kernel(os.getpid())
    stats["init_s"] += perf_counter() - pre_init
    stats["arch"] = kernel.arch
    stats["gpu_windows"] += 1
    stats["max_pairs"] = max(pairs, stats["max_pairs"])
    sequences = tuple(seq.upper() for seq in candidates)
    haplotypes = b"".join(sequences)
    hstart = _offsets(widths)
    result = []
    for first in range(0, n, 1024):
        begin = perf_counter()
        part = reads[first:first+1024]
        rstart = _offsets(lengths[first:first+1024])
        rows = np.concatenate([_rows(read) for read in part])
        stats["prepare_s"] += perf_counter() - begin
        probs = kernel.launch(rows, haplotypes, rstart, hstart, stats)
        post = perf_counter()
        scores = _finish_batch(probs)
        for index in np.flatnonzero(np.isnan(scores).any(axis=1)):
            double_rows = transition_rows(part[index])
            for j in np.flatnonzero(np.isnan(scores[index])):
                scores[index, j] = forward_likelihood(double_rows, sequences[j])
                stats["double_pairs"] += 1
        result.extend(map(tuple, scores.tolist()))
        stats["post_s"] += perf_counter() - post
    stats["gpu_path_s"] += perf_counter() - allocated
    return result
