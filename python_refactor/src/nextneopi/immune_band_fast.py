# SPDX-License-Identifier: Apache-2.0
# Numerical adaptation of the seed alignment methods in MiLib 2.3.0.
# Copyright (c) 2022 MiLaboratories Inc.
"""Optional compiled banded alignment preserving the seeded aligner's traceback."""

from functools import lru_cache, wraps

try:
    import numpy as np
    from numba import njit
except ImportError:
    njit = None


def _band(ref, query, rl, rr, ql, qr, local_end, width, gap, weights):
    nr, nq = len(ref), len(query)
    left = max(width + max(0, nr - nq), rl, rr)
    right = max(width + max(0, nq - nr), ql, qr)
    previous = np.empty(nq + 1, np.int64)
    current = np.empty_like(previous)
    paths = np.empty((nr + 1, min(nq, left + right) + 1), np.uint8)
    best = best_r = best_q = 0
    for r in range(nr + 1):
        largest = -(2**31)
        start = max(0, r - left)
        stop = min(r + right, nq) + 1
        for q in range(start, stop):
            if r == 0 and q == 0:
                current[0] = 0
                continue
            score = -(2**62)
            op = 0
            # Prefer diagonal, then deletion, then insertion on equal scores.
            if r and q:
                a, b = ref[r - 1], query[q - 1]
                weight = weights[a, b]
                if weight == -128:
                    return None
                score = previous[q - 1] + weight
                op = 61 if a == b else 88  # = or X
            if r and q < r + right:
                free = (q == 0 and r <= rl) or (q == nq and r > nr - rr)
                deletion = previous[q] + (0 if free else gap)
                if deletion > score:
                    score, op = deletion, 68  # D
            if q > start:
                free = (r == 0 and q <= ql) or (r == nr and q > nq - qr)
                insertion = current[q - 1] + (0 if free else gap)
                if insertion > score:
                    score, op = insertion, 73  # I
            current[q] = score
            paths[r, q - start] = op
            if local_end and r and q and score > largest:
                largest = score
                if score > best:
                    best, best_r, best_q = score, r, q
        previous, current = current, previous
        if local_end and r and largest - (r - 1) * 5 < -1000:
            break

    if not local_end:
        best, best_r, best_q = previous[nq], nr, nq
    r, q = best_r, best_q
    r0 = q0 = 0
    pos = r + q
    result = np.empty(pos, np.uint8)
    while r or q:
        op = paths[r, q - max(0, r - left)]
        if op == 68:
            left_free = q == 0 and r <= rl
            right_free = q == nq and r > nr - rr
            r -= 1
            r0 += left_free
            best_r -= right_free
            if left_free or right_free:
                continue
        elif op == 73:
            left_free = r == 0 and q <= ql
            right_free = r == nr and q > nq - qr
            q -= 1
            q0 += left_free
            best_q -= right_free
            if left_free or right_free:
                continue
        else:
            r -= 1
            q -= 1
        pos -= 1
        result[pos] = op
    return r0, best_r, q0, best_q, result[pos:], best


if njit is not None:
    _band = njit(cache=True)(_band)


def make_align_band(original):
    """Use the original routine for unsupported inputs or absent Numba."""
    if njit is None:
        return original

    from .immune_seeded_alignment import GAP, WIDTH, WILDCARDS, Alignment, scoring

    weights = np.full((128, 128), -128, dtype=np.int8)
    for a in WILDCARDS:
        for b in WILDCARDS:
            weights[ord(a), ord(b)] = scoring(a, b)

    @lru_cache(maxsize=2048)
    @wraps(original)
    def align_band(ref, query, *, free_ref=(0, 0), free_query=(0, 0), local_end=False):
        if (
            isinstance(ref, str)
            and isinstance(query, str)
            and ref.isascii()
            and query.isascii()
            and len(free_ref) == len(free_query) == 2
            and all(type(n) is int and 0 <= n <= 2**31 for n in free_ref + free_query)
        ):
            result = _band(
                ref.encode(),
                query.encode(),
                *free_ref,
                *free_query,
                bool(local_end),
                WIDTH,
                GAP,
                weights,
            )
            if result is not None:
                r0, r1, q0, q1, path, score = result
                return Alignment(r0, r1, q0, q1, path.tobytes().decode("ascii"), score)

        return original(
            ref, query, free_ref=free_ref, free_query=free_query, local_end=local_end
        )

    return align_band
