"""Length-independent packed paired reads. No sentinel length or input count."""

import numpy as np
from numba import config, njit

from .paired_read_trimming import BASE_COMPLEMENT


if config.DISABLE_JIT:
    raise ImportError("Trim acceleration requires an enabled JIT")


def _one(seq, bounds, complement, i, hits):
    a, b, end = bounds[2 * i], bounds[2 * i + 1], bounds[2 * i + 2]
    first, second = b - a, end - b
    hits[i, 0] = hits[i, 1] = 0
    if min(first, second) < 30:
        return
    # Keep both zero offsets. Only the second direction can include zero
    # when the first read is exactly 30 and its mate is longer.
    for direction in range(2):
        for distance in range((first if direction == 0 else second) - 30):
            left = distance if direction == 0 else 0
            right = distance if direction else 0
            overlap = min(first - left, second - right)
            errors = 0
            # All examined overlaps are >=30, so the allowed difference
            # min(5, int(overlap*0.20)) is exactly 5.
            for j in range(min(50, overlap)):
                if seq[a + left + j] != complement[seq[end - right - 1 - j]]:
                    errors += 1
                    if errors > 5:
                        break
            if errors <= 5:
                hits[i, 0] = left - right
                hits[i, 1] = overlap
                return


_cpu_one = njit(inline="always")(_one)


@njit(cache=True, nogil=True)
def _cpu(seq, bounds, complement, hits):
    for i in range(len(hits)):
        _cpu_one(seq, bounds, complement, i, hits)


@njit(cache=True, nogil=True)
def _measure(seq, qual, bounds, hits, widths, primes, codes, duplicate_codes, stats, kept, reasons, hashes):
    for i in range(len(hits)):
        reason = 0
        h = np.int64(0)
        for m in range(2):
            a = bounds[2 * i + m]
            n = bounds[2 * i + m + 1] - a
            length = hits[i, 1] if hits[i, 0] < 0 else n
            kept[i, m] = length
            low = ns = 0
            for k in range(n):
                pos = a + k - bounds[2 * i]
                base = seq[a + k]
                h = (h + (int(duplicate_codes[base]) + pos) * int(primes[pos % len(primes)])) & 0xFFFFFFFF
                if k < length:
                    low += qual[a + k] < 48
                    ns += base == 78
            bad = 20 if low * 100 > 40 * length else 12 if ns > 5 else 16 if length < 15 else 0
            reason = max(reason, bad)
        reasons[i] = reason
        hashes[i] = h
        for part in range(2 if reason else 4):
            m = part % 2
            a = bounds[2 * i + m]
            n = bounds[2 * i + m + 1] - a if part < 2 else kept[i, m]
            widths[part] = max(widths[part], n)
            key = clean = 0
            for k in range(n):
                c = seq[a + k]
                q = int(qual[a + k]) - 33
                index = (int(c) & 7) * widths[4] + k
                stats[part, index] += 1
                stats[part, index + 8 * widths[4]] += q
                stats[part, -2] += q >= 20
                stats[part, -1] += q >= 30
                x = int(codes[c])
                if x > 3:
                    key = clean = 0
                else:
                    key = ((key << 2) | x) & 1023
                    clean += 1
                    if clean >= 5:
                        stats[part, 16 * widths[4] + key] += 1


def _cuda_search(seq, bounds, complement, hits):
    from . import trim_stream_cuda

    trim_stream_cuda.search(seq, bounds, complement, hits)


def evaluate(pairs, device):
    from . import paired_read_qc as qc

    seq = np.frombuffer(b"".join(r[1] for pair in pairs for r in pair), dtype=np.uint8)
    qual = np.frombuffer(b"".join(r[2] for pair in pairs for r in pair), dtype=np.uint8)
    sizes = np.fromiter((len(r[1]) for pair in pairs for r in pair), np.int64)
    bounds = np.empty(len(sizes) + 1, np.int64)
    bounds[0] = 0
    np.cumsum(sizes, out=bounds[1:])
    hits = np.empty((len(pairs), 2), np.int64)
    comp = np.frombuffer(BASE_COMPLEMENT, dtype=np.uint8)
    if device == "gpu":
        _cuda_search(seq, bounds, comp, hits)
    else:
        _cpu(seq, bounds, comp, hits)
    widths = np.zeros(5, np.int64)
    widths[4] = sizes.max()
    stats = np.zeros((4, 16 * int(widths[4]) + 1026), np.int64)
    kept = np.empty_like(hits)
    reasons = np.empty(len(pairs), np.int32)
    hashes = np.empty(len(pairs), np.uint32)
    _measure(
        seq,
        qual,
        bounds,
        hits,
        widths,
        qc._last_hash_weights().astype(np.int64),
        qc.BASE_CODES,
        qc.DUPLICATE_CODES,
        stats,
        kept,
        reasons,
        hashes,
    )
    return hits, widths, stats, kept, reasons, hashes, sizes.reshape(-1, 2)
