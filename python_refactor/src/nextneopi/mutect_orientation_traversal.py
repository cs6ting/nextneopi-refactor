"""Account for overlapping mates in orientation counts as assembly advances."""

from bisect import bisect_left, bisect_right
from itertools import accumulate

import numpy as np

from .mutect_read_clip import clip_palindromic_end, mate_overlap


_MAX_REGION_SIZE = 300
_PROFILE_LOOKAHEAD = 100
_GAUSSIAN_RADIUS = 50


class OrientationTraversal:
    def __init__(self, counts, targets, length: int, padding: int):
        self.counts = counts
        self.length = length
        self.padding = padding
        self._targets = targets
        self._windows = []
        self._activity = []

    def add_window(self, pileup, reference: str) -> None:
        self._windows.append((pileup, reference))

    def add_activity(self, first, stop, active, details) -> None:
        positive = [position + 1 for position, site in details if site.active]
        self.add_active_positions(first, stop, active, positive)

    def add_active_positions(self, first, stop, active, positive) -> None:
        self._activity.append((first, stop, active, positive))

    def _call_times(self):
        # The iterator prepares the next padded assembly region before calling
        # the current one. The last evaluated locus still sees uncapped bases.
        firsts = [first for _, first, _ in self._targets]
        stops = [stop for _, _, stop in self._targets]
        offsets = tuple(accumulate((stop - first + 1 for first, stop in zip(firsts, stops, strict=True)), initial=0))
        previous = None
        target_offset = 0
        for first, stop, active, positive in self._activity:
            target_length = stop - first + 1
            def region_spans():
                cursor = 0
                for active_begin, active_end in (*active, (target_length, target_length)):
                    while cursor < active_begin:
                        end = min(cursor + _MAX_REGION_SIZE, active_begin)
                        yield cursor, end
                        cursor = end
                    if active_end > active_begin:
                        yield active_begin, active_end
                    cursor = active_end

            for begin, end in region_spans():
                left, right = first + begin, first + end - 1
                profile_end = left + _MAX_REGION_SIZE + _PROFILE_LOOKAHEAD - 1
                index = bisect_left(positive, profile_end - _GAUSSIAN_RADIUS)
                expanded_at = positive[index] + 1 if index < len(positive) else self.length + 1
                available = target_offset + min(stop + 1, profile_end + 1, expanded_at) - first
                padded_end = min(right + self.padding, self.length)
                target = bisect_right(firsts, padded_end) - 1
                after_padding = offsets[target] + min(padded_end, stops[target]) - firsts[target] + 1 if target >= 0 else 0
                next_locus = previous[2] + 1 if previous is not None else 0
                ready = max(next_locus, available, after_padding)
                if previous is not None and ready < offsets[-1]:
                    target = bisect_right(offsets, ready) - 1
                    called_at = firsts[target] + ready - offsets[target]
                    yield max(0, previous[0] - 1 - self.padding), previous[1], called_at
                previous = left, padded_end, ready
            target_offset += target_length

    def _caps(self, tumor, fetch_reference, chrom, call_times=None):
        caps = {}
        longest = max((read.query_length for read in tumor.reads), default=0)
        for padded_start, padded_end, called_at in self._call_times() if call_times is None else call_times:
            if called_at >= padded_end + longest:
                continue
            pending = {}
            for raw in tumor.fetch_unmodified(padded_start, padded_end):
                if (raw.reference_end <= called_at or not raw.is_paired or raw.mate_is_unmapped
                        or not 0 <= raw.next_reference_start < raw.reference_end):
                    continue
                read = (clip_palindromic_end(raw, fetch_reference, chrom, self.length)
                        if len(raw.cigartuples) != 1 else raw)
                mate = pending.pop(read.query_name, None)
                if mate is None:
                    pending[read.query_name] = read
                    continue
                overlap = mate_overlap(mate, read)
                if overlap is None:
                    continue
                first, second, offset1, offset2, size = overlap
                a = np.frombuffer(first.query_sequence.encode(), dtype=np.uint8)
                b = np.frombuffer(second.query_sequence.encode(), dtype=np.uint8)
                same = a[offset1:offset1 + size] == b[offset2:offset2 + size]
                for member, offset in ((first, offset1), (second, offset2)):
                    key = member.query_name, member.flag, member.reference_start
                    _, cutoffs = caps.setdefault(key, (member, np.full(member.query_length, self.length)))
                    # Store the first call that lowers each matching mate base.
                    span = cutoffs[offset:offset + size]
                    span[same] = np.minimum(span[same], called_at)
        return caps.values()

    def count_tile(self, tumor, fetch_reference, chrom, pileup, context, call_times):
        for read, cutoffs in self._caps(tumor, fetch_reference, chrom, call_times):
            pileup.remove_capped_bases(read, cutoffs)
        self.counts.add_window(pileup, context)

    def finish(self, tumor, fetch_reference, chrom) -> None:
        starts = [pileup.start for pileup, _ in self._windows]
        stops = [pileup.stop for pileup, _ in self._windows]
        for read, cutoffs in self._caps(tumor, fetch_reference, chrom):
            first = bisect_right(stops, read.reference_start)
            stop = bisect_left(starts, read.reference_end)
            for index in range(first, stop):
                self._windows[index][0].remove_capped_bases(read, cutoffs)
        for pileup, context in self._windows:
            self.counts.add_window(pileup, context)
