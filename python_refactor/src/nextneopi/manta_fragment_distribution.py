"""Compute Manta's binned fragment-length quantiles and local probabilities."""

from bisect import bisect_right
from collections.abc import Mapping
from math import ceil, nan

import numpy as np


_QUANTILE_BINS = 1000


class FragmentDistribution:
    def __init__(self, counts: Mapping[int, int]):
        if any(size < 0 or count < 0 for size, count in counts.items()):
            raise ValueError("Fragment lengths and observation counts must be nonnegative")
        histogram = sorted((size, count) for size, count in counts.items() if count)
        self.sizes = tuple(size for size, _ in histogram)
        self.counts = tuple(count for _, count in histogram)
        self.total = sum(self.counts)
        cumulative = np.cumsum(self.counts, dtype=np.int64).astype(np.float32)
        self._cdf = cumulative * (np.float32(1) / np.float32(self.total)) if self.total else cumulative
        self._quantile_ends = np.rint(self._cdf * np.float32(_QUANTILE_BINS)).astype(int)

    def quantile(self, probability: float) -> int:
        if not 0 <= probability <= 1:
            raise ValueError("Expected a probability in [0, 1]")
        if not self.total:
            return 0
        index = max(1, ceil(np.float32(probability) * np.float32(_QUANTILE_BINS)))
        return self.sizes[int(np.searchsorted(self._quantile_ends, index))]

    def cdf(self, size: int) -> float:
        index = bisect_right(self.sizes, size) - 1
        return float(self._cdf[index]) if index >= 0 else 0.

    def pdf(self, size: int) -> float:
        if not self.total:
            return nan
        right = bisect_right(self.sizes, size)
        left = right - 1
        minimum = maximum = size
        count = 0
        for _ in range(min(5, len(self.sizes))):
            if left >= 0 and (right == len(self.sizes) or size - self.sizes[left] <= self.sizes[right] - size):
                minimum = self.sizes[left]
                count += self.counts[left]
                left -= 1
            else:
                maximum = self.sizes[right]
                count += self.counts[right]
                right += 1
        return float(np.float32(count) / (np.float32(self.total) * np.float32(1 + maximum - minimum)))

    def without_upper_tail(self, probability: float):
        cutoff = bisect_right(self.sizes, self.quantile(probability))
        return FragmentDistribution(dict(zip(self.sizes[:cutoff], self.counts[:cutoff], strict=True)))
