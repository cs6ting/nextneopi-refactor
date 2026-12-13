"""Batched seed intervals and suffix positions on a CUDA device."""

import numpy as np
from numba import cuda, njit

from .bwa_chaining import _QUERY_CODES, _bwa_partition, _repetitive_bases
from .bwa_gpu_kernels import MAX_INTERVALS, MAX_QUERY, positions, seeds

_CHUNK = 32_768
_THREADS = 128


@njit(cache=True, nogil=True)
def _collect_hits(intervals, counts):
    """Apply the CPU interval ordering and occurrence cap before locating rows."""
    repeats = np.zeros(len(counts), np.int64)
    offsets = np.zeros(len(counts) + 1, np.int64)
    for i, count in enumerate(counts):
        n_hits = 0
        for start, stop, lo, hi in intervals[i, :max(0, count)]:
            step = max(1, (hi - lo) // 500)
            n_hits += min(500, (hi - lo + step - 1) // step)
        offsets[i + 1] = offsets[i] + n_hits
    rows = np.empty(offsets[-1], np.int64)
    spans = np.empty((offsets[-1], 2), np.int16)
    for i, count in enumerate(counts):
        if count < 1:
            continue
        ordered = [(row[0], row[1], row[2], row[3]) for row in intervals[i, :count]]
        keys = [(row[0], row[1]) for row in ordered]
        if count > 2:
            _bwa_partition(ordered, keys)
        for j in range(1, count):
            row, key = ordered[j], keys[j]
            k = j
            while k > 0 and keys[k - 1] > key:
                ordered[k] = ordered[k - 1]
                keys[k] = keys[k - 1]
                k -= 1
            ordered[k], keys[k] = row, key
        repeats[i] = _repetitive_bases(ordered, 500)
        j = offsets[i]
        for start, stop, lo, hi in ordered:
            step = max(1, (hi - lo) // 500)
            for row in range(lo, min(hi, lo + 500 * step), step):
                rows[j] = row
                spans[j, 0], spans[j, 1] = start, stop
                j += 1
    return repeats, offsets, rows, spans


class CudaSeedSearch:
    def __init__(self, index):
        if not cuda.is_available():
            raise RuntimeError("The Python CUDA alignment engine requires an available NVIDIA CUDA device")
        words, self.size, self.primary, totals, first = index.rank_arguments()
        self.stride = index._stride
        self.words = cuda.to_device(words)
        self.samples = cuda.to_device(index._samples)
        self.totals = cuda.to_device(np.asarray(totals, dtype=np.int64))
        self.first = cuda.to_device(np.asarray(first, dtype=np.int64))
        self.intervals = cuda.device_array((_CHUNK, MAX_INTERVALS, 4), dtype=np.int64)
        self.counts = cuda.device_array(_CHUNK, dtype=np.int16)

    def blocks(self, sequences, width):
        for begin in range(0, len(sequences), _CHUNK):
            batch = sequences[begin:begin + _CHUNK]
            count = len(batch)
            encoded = np.full((count, MAX_QUERY), 4, dtype=np.uint8)
            lengths = np.zeros(count, dtype=np.int16)
            unsupported = np.zeros(count, dtype=bool)
            for i, sequence in enumerate(batch):
                if len(sequence) > MAX_QUERY:
                    unsupported[i] = True
                    continue
                codes = sequence.upper().encode("ascii", errors="replace").translate(_QUERY_CODES)
                lengths[i] = len(codes)
                encoded[i, :len(codes)] = np.frombuffer(codes, dtype=np.uint8)
            gpu_reads = cuda.to_device(encoded)
            gpu_lengths = cuda.to_device(lengths)
            gpu_counts, gpu_intervals = self.counts[:count], self.intervals[:count]
            seeds[(count + _THREADS - 1) // _THREADS, _THREADS](
                self.words, self.size, self.primary, self.totals, self.first,
                gpu_reads, gpu_lengths, gpu_intervals, gpu_counts)
            counts = gpu_counts.copy_to_host()
            counts[unsupported] = -1
            repeats, offsets, rows, spans = _collect_hits(gpu_intervals.copy_to_host(), counts)
            if len(rows):
                requested = cuda.to_device(rows)
                located = cuda.device_array_like(rows)
                positions[(len(rows) + _THREADS - 1) // _THREADS, _THREADS](
                    self.words, self.samples, self.size, self.primary, self.first, self.stride, requested, located)
                mapped = located.copy_to_host()
            else:
                mapped = rows
            for left in range(0, count, width):
                right = min(left + width, count)
                first, last = offsets[left], offsets[right]
                yield (batch[left:right], counts[left:right], repeats[left:right],
                       offsets[left:right + 1] - first, spans[first:last], mapped[first:last])
