# SPDX-License-Identifier: Apache-2.0
# Numerical adaptation of the MiLib 2.3.0 scorer in immune_seeded_alignment.
# Copyright (c) 2022 MiLaboratories Inc.
"""Optional batched scoring for V/J mapper candidates."""

try:
    import numpy as np
    from numba import njit
except ImportError:
    njit = None


if njit is not None:

    @njit(cache=True)
    def _score(pairs, seeds, length, begin, query_length, left, slots):
        # Store (offset,seed_index) as one integer with lexicographic order.
        stride = len(seeds)
        pairs.sort()
        high = previous = center = mode = pairs[-1] // stride
        size = largest = mode_count = count = 0
        for k in range(len(pairs) - 1, -1, -1):
            offset = pairs[k] // stride
            if high - offset > 2:
                high = offset
                size = mode_count = 0
            count = count + 1 if previous == offset else 1
            previous = offset
            if count >= mode_count:
                mode_count = count
                mode = offset
            size += 1
            if size > largest:
                largest = size
                center = mode
        first = np.searchsorted(seeds, max(center, begin))
        end = np.searchsorted(
            seeds, min(center + length, query_length) - 5, side="right"
        )
        if end - first < 2:
            return 0, 0.0, 0, 0
        empty = 1 << 60
        slots[first:end] = empty
        filled = 0
        for k in range(len(pairs) - 1, -1, -1):
            offset = pairs[k] // stride
            i = pairs[k] % stride
            if abs(offset - center) > 2 or i < first or i >= end:
                continue
            if slots[i] == empty:
                filled += 1
            if abs(slots[i] - center) > abs(offset - center):
                slots[i] = offset
        if filled < 2:
            return 0, 0.0, 0, 0
        after = prior = -1
        for i in range(end - 1, first - 1, -1):
            if slots[i] == empty:
                continue
            if after >= 0:
                a, b, c = slots[after], slots[prior], slots[i]
                if a != b and b != c and (a < b) != (b < c):
                    slots[prior] = empty
                    after, prior = -1, i
                    continue
            after, prior = prior, i

        missing = np.float32(-0.1)
        shift = np.float32(-0.3)
        score = np.float32(0.0)
        for i in range(first, end):
            score = np.float32(
                score + (missing if slots[i] == empty else np.float32(1.0))
            )
        prior = -1
        for j in range(end - first):
            i = first + j if left else end - 1 - j
            if slots[i] == empty:
                continue
            if prior < 0:
                prior = i
                continue
            distance = abs(i - prior) - 1
            displacement = abs(slots[i] - slots[prior])
            gain = np.float32(
                np.float32(1 + np.float32(displacement * shift))
                + np.float32(distance * missing)
            )
            if gain <= 0:
                slots[prior] = empty
                prior = i
                continue
            flank = prior - first if left else end - 1 - prior
            score = np.float32(score - np.float32(flank * missing))
            if left:
                break
        prior = -1
        for i in range(end - 1, first - 1, -1):
            if slots[i] == empty:
                continue
            if prior >= 0:
                if seeds[prior] - slots[prior] <= seeds[i] - slots[i]:
                    slots[i] = empty
                    continue
                score = np.float32(
                    score + np.float32(abs(slots[i] - slots[prior]) * shift)
                )
            prior = i
        return center, np.float64(score), first, end

    @njit(cache=True)
    def _map(ranges, index, lengths, seeds, begin, query_length, left, allowed, cutoff):
        # Group all occurrences by reference without allocating a Python list per hit.
        bounds = np.zeros(len(lengths) + 1, np.int64)
        for i in range(len(seeds)):
            for k in range(ranges[i, 0], ranges[i, 1]):
                ref = index[k, 0]
                if allowed[ref]:
                    bounds[ref + 1] += 1
        for i in range(len(lengths)):
            bounds[i + 1] += bounds[i]
        cursor = bounds.copy()
        pairs = np.empty(bounds[-1], np.int64)
        for i in range(len(seeds)):
            for k in range(ranges[i, 0], ranges[i, 1]):
                ref = index[k, 0]
                if allowed[ref]:
                    pairs[cursor[ref]] = (seeds[i] - index[k, 1]) * len(seeds) + i
                    cursor[ref] += 1
        slots = np.empty(len(seeds), np.int64)
        retained = []
        best = 0.0
        for ref in range(len(lengths) - 1, -1, -1):
            lo, hi = bounds[ref], bounds[ref + 1]
            if hi - lo < 2:
                continue
            center, score, first, end = _score(
                pairs[lo:hi], seeds, lengths[ref], begin, query_length, left, slots
            )
            if score >= 1.5 and score >= best * cutoff:
                best = max(best, score)
                anchors = [
                    (seeds[i] - slots[i], seeds[i])
                    for i in range(first, end)
                    if slots[i] != (1 << 60)
                ]
                retained.append((center, ref, score, anchors))
        return [r for r in retained if r[2] >= best * cutoff]


def accelerated_mapper(base, candidate):
    """Install in place of the private mapper before creating any panel."""
    if njit is None:
        return base

    class Mapper(base):
        def __init__(self, references, gene_kind):
            super().__init__(references, gene_kind)
            data = []
            self._ranges = {}
            for word, items in self.index.items():
                self._ranges[word] = (len(data), len(data) + len(items))
                data.extend(items)
            self._data = np.asarray(data, dtype=np.int64).reshape((-1, 2))
            self._lengths = np.asarray(list(map(len, references)), dtype=np.int64)

        def map(self, target, query_seeds, query_begin, allowed=None):
            if not len(query_seeds):
                return []
            ranges = np.asarray(
                [self._ranges.get(target[q : q + 5], (0, 0)) for q in query_seeds],
                dtype=np.int64,
            )
            mask = np.ones(len(self._lengths), np.bool_)
            if allowed is not None:
                mask.fill(False)
                for ref in allowed:
                    if 0 <= ref < len(mask):
                        mask[ref] = True
            hits = _map(
                ranges,
                self._data,
                self._lengths,
                np.asarray(query_seeds, dtype=np.int64),
                query_begin,
                len(target),
                self.floats_left,
                mask,
                self.relative_cutoff,
            )
            return [
                candidate(center, ref, score, tuple(anchors))
                for center, ref, score, anchors in hits
            ]

    Mapper.__module__ = base.__module__
    Mapper.__name__ = base.__name__
    Mapper.__qualname__ = base.__qualname__
    return Mapper
