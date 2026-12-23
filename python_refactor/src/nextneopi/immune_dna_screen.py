"""Sparse paired-DNA screen for supplemental evidence only.

Python equivalent of validation/20261217-supervision/mix/{dnaref.py,scan.cpp}
with threshold 9. Primary alignment always inspects all input pairs.
"""
from collections import defaultdict

import numpy as np

from .coding_sequence import COMPLEMENT

try:
    from numba import njit
except ImportError:
    njit = None


_CODES = bytes("ACGT".find(chr(i)) % 256 for i in range(256))
_WORD = 10
_RADIUS = 48
_MASK = (1 << (2 * _WORD)) - 1


def _matches(sequence, offsets, locations):
    # Pack reference index and location with a stride larger than both
    # the anchor window and the query. Each key represents a single diagonal.
    first_last = {}
    run = key = 0
    for i, value in enumerate(sequence):
        if value > 3:
            key = run = 0
            continue
        run += 1
        key = ((key << 2) | value) & _MASK
        if run < _WORD:
            continue
        for j in range(offsets[key], offsets[key + 1]):
            ref, end = divmod(int(locations[j]), 2 * _RADIUS + 3)
            delta = ref * (len(sequence) + 2 * _RADIUS + 3) + end - i
            first = i
            if delta in first_last:
                start, last = first_last[delta]
                if i - last <= 32:
                    if i - start >= 8:
                        return True
                    first = start
            first_last[delta] = first, i
    return False


if njit is not None:
    _matches = njit(cache=True)(_matches)


class AnchorScreen:
    def __init__(self, panel):
        windows = set()
        for segment in panel.segments.values():
            if segment.kind not in ("V", "J") or segment.anchor is None:
                continue
            start = max(0, segment.anchor - _RADIUS)
            word = segment.sequence[start:segment.anchor + _RADIUS + 3]
            windows.update((word, word.translate(COMPLEMENT)[::-1]))
        by_word = defaultdict(list)
        for ref, sequence in enumerate(sorted(windows)):
            run = key = 0
            for i, value in enumerate(sequence.encode("ascii").translate(_CODES)):
                if value > 3:
                    key = run = 0
                    continue
                run += 1
                key = ((key << 2) | value) & _MASK
                if run >= _WORD:
                    by_word[key].append(ref * (2 * _RADIUS + 3) + i)
        offsets = np.zeros(_MASK + 2, dtype=np.int32)
        locations = []
        for key, rows in sorted(by_word.items()):
            offsets[key + 1] = len(rows)
            locations.extend(rows)
        np.cumsum(offsets, out=offsets)
        self.offsets = offsets
        self.locations = np.asarray(locations, np.int32)

    def matches(self, read):
        before, after = read.trimmed_tips
        sequence = (before + read.sequence + after).encode("ascii").translate(_CODES)
        return _matches(sequence, self.offsets, self.locations)
