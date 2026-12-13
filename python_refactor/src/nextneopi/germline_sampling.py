"""Traverse dense HaplotypeCaller read starts with the shared Java random stream."""

from collections import Counter, deque
from bisect import bisect_left
from dataclasses import dataclass
from itertools import groupby, pairwise

from .germline_activity import (
    ACTIVITY_TILE_SIZE, ActivityTiles, _MAX_REGION, _RADIUS, _region_end, _smooth_activity, activity_probabilities,
)
from .mutect_evidence import eligible_read


ASSEMBLY_PADDING = 100
_CAPACITY = 50
_PROFILE_LOOKAHEAD = 100


def _padded_ranges(targets, length):
    left, right = 0, 0
    for _, start, stop in targets:
        start, stop = max(0, start - 1 - ASSEMBLY_PADDING), min(length, stop + ASSEMBLY_PADDING)
        if start > right:
            if left < right:
                yield left, right
            left, right = start, stop
        else:
            right = max(right, stop)
    if left < right:
        yield left, right


def _eligible_groups(source, contig, targets, length):
    def eligible(read):
        return eligible_read(read, length, minimum_mapq=20, excluded_flags=0x704, same_chromosome_mate=False)

    previous_stop = 0
    for start, stop in _padded_ranges(targets, length):
        for position, reads in groupby(source.fetch(contig, start, stop), key=lambda read: read.reference_start):
            if position < previous_stop:
                continue
            stack = list(reads)
            if len(stack) > _CAPACITY:
                valid = [read for read in stack if eligible(read)]
                if valid:
                    yield position, len(valid), max(read.reference_end for read in valid), valid
                continue
            # A short stack needs only its rightmost valid end and whether it has a second read.
            stack.sort(key=lambda read: read.reference_end or 0, reverse=True)
            valid = (read for read in stack if eligible(read))
            first = next(valid, None)
            if first is not None:
                count = 1 if next(valid, None) is None else 2
                yield position, count, first.reference_end, ()
        previous_stop = stop


def _read_key(read):
    return read.to_string()


@dataclass(frozen=True)
class DenseStart:
    position: int
    trigger: int
    keys: tuple[str, ...]
    stop: int


def dense_read_starts(source, contig, targets, length):
    """Collect over-capacity read starts and when traversal first needs their reservoir."""
    dense = []
    previous = [(-1, 0), (-1, 0)]
    covered_until = -1
    for position, count_at_start, stop, reads in _eligible_groups(source, contig, targets, length):
        # The pileup iterator peeks one read ahead in addition to the downsampler.
        trigger, count = previous[-1]
        if count == 1:
            trigger, _ = previous[0]
        if count_at_start > _CAPACITY:
            dense.append(DenseStart(position, trigger, tuple(map(_read_key, reads)), stop))
        previous[:] = previous[-1], (min(position, covered_until), count_at_start)
        covered_until = max(covered_until, stop)
    return dense


class SampledSource:
    def __init__(self, source, starts=(), random=None, *, selected=None):
        self.source = source
        self.starts = deque(starts)
        self.random = random
        self.selected = {} if selected is None else selected
        self._stops = {group.position: group.stop for group in self.starts}
        self._positions = tuple(sorted(self._stops))
        self._max_span = max((stop - start for start, stop in self._stops.items()), default=0)

    def __getattr__(self, name):
        return getattr(self.source, name)

    def fetch(self, contig, start, stop):
        seen = Counter()
        for read in self.source.fetch(contig, start, stop):
            retained = self.selected.get(read.reference_start)
            if retained is None:
                yield read
                continue
            key = _read_key(read)
            if seen[key] < retained[key]:
                seen[key] += 1
                yield read

    def sample_through(self, position):
        while self.starts and self.starts[0].trigger <= position:
            start = self.starts.popleft()
            retained = list(start.keys[:_CAPACITY])
            for total, read in enumerate(start.keys[_CAPACITY:], _CAPACITY + 1):
                replacement = self.random.integer(total)
                if replacement < _CAPACITY:
                    retained[replacement] = read
            self.selected[start.position] = Counter(retained)
            yield start

    def _overlapping_starts(self, start, stop):
        if start >= stop:
            return ()
        first = bisect_left(self._positions, start - self._max_span + 1)
        last = bisect_left(self._positions, stop, lo=first)
        return (position for position in self._positions[first:last] if start < self._stops[position])

    def activity_fetch_start(self, target_start, start):
        # Include short reads at any unsampled capped start, even if those reads
        # end before the tile. They still count towards the original stack cap.
        positions = self._overlapping_starts(start, start + 1)
        return max(target_start, next((position for position in positions if position not in self.selected), start))

    def window_selection(self, start, stop):
        """Snapshot sampled starts that could supply a read to this indexed fetch."""
        return {position: self.selected[position] for position in self._overlapping_starts(start, stop)
                if position in self.selected}

    def is_sampling_ready(self, position):
        return bool(self.starts and self.starts[0].trigger <= position)


def _activity(source, reference, contig, start, stop):
    raw = activity_probabilities(source, reference, contig, start, stop)
    return raw, _smooth_activity(raw)


def _tiled_regions(source, reference, contig, start, stop, next_start, length, pending):
    activity = ActivityTiles(source, reference, contig, start, stop,
                             fetch_start=lambda position: source.activity_fetch_start(start, position))
    first, last_state = start, start - 1
    for position in range(start, stop):
        lookahead = position + 1 if position + 1 < stop else next_start
        if source.is_sampling_ready(lookahead):
            yield None
            sampled = [group for group in source.sample_through(lookahead) if group.position < stop and group.stop > start]
            if sampled:
                activity.refresh(sampled[0].position, max(group.stop for group in sampled))
        while last_state - first + 1 >= _MAX_REGION + _PROFILE_LOOKAHEAD:
            end, active = activity.region_end(first)
            pending.append((first, end, active))
            first = end
        last_state = max(last_state, position + (_RADIUS if activity.is_active(position) else 0))
        if pending and position >= min(length, pending[0][1] + ASSEMBLY_PADDING):
            yield pending.popleft()
    while first < stop:
        end, active = activity.region_end(first)
        pending.append((first, end, active))
        first = end


def assembly_regions(source, reference, contig, targets, length):
    """Yield ready regions, with a barrier before the next reservoir consumes randomness."""
    pending = deque()
    traversal = [(start - 1, stop) for _, start, stop in targets]
    target_pairs = pairwise((*traversal, (length, length)))
    for (start, stop), (next_start, _) in target_pairs:
        if stop - start > ACTIVITY_TILE_SIZE:
            yield from _tiled_regions(source, reference, contig, start, stop, next_start, length, pending)
            continue
        raw, probability = _activity(source, reference, contig, start, stop)
        first, last_state = 0, -1
        # The iterator populates the next pileup before returning the current one.
        for offset in range(stop - start):
            position = start + offset
            lookahead = position + 1 if position + 1 < stop else next_start
            if source.is_sampling_ready(lookahead):
                yield None
                sampled = tuple(source.sample_through(lookahead))
                if any(group.position < stop and group.stop > start for group in sampled):
                    raw, probability = _activity(source, reference, contig, start, stop)
            while last_state - first + 1 >= _MAX_REGION + _PROFILE_LOOKAHEAD:
                end, active = _region_end(probability, first, len(raw))
                pending.append((start + first, start + end, active))
                first = end
            last_state = max(last_state, offset + (_RADIUS if raw[offset] > 0 else 0))
            if pending and position >= min(length, pending[0][1] + ASSEMBLY_PADDING):
                yield pending.popleft()
        while first < stop - start:
            end, active = _region_end(probability, first, len(raw))
            pending.append((start + first, start + end, active))
            first = end
    yield from pending
