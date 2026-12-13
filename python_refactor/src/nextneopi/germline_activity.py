"""Build the diploid single-sample HaplotypeCaller activity profile from a BAM."""

from collections import Counter, OrderedDict
from math import exp, log10, pi, sqrt

import numpy as np

from .diploid_genotypes import diploid_likelihoods
from .germline_allele_frequency import diploid_activity_probability
from .mutect_evidence import eligible_read
from .pair_hmm import njit


_MINIMUM_BASE_QUALITY = 10
_DELETION_QUALITY = 30
_SOFT_CLIP_QUALITY = 28
_MAX_READS_PER_ALIGNMENT_START = 50
_RADIUS = 50
_MIN_REGION = 50
_MAX_REGION = 300
ACTIVITY_TILE_SIZE = 16_384
_ALIGNED_BASES = frozenset((0, 7, 8))
_ADJACENT_EVENTS = frozenset((1, 2, 4))


def _ordered_activity_kernel():
    sigma = 17.0
    scale = sigma * sqrt(2 * pi)
    kernel = [exp(-offset * offset / (2 * sigma * sigma)) / scale for offset in range(-_RADIUS, _RADIUS + 1)]
    total = 0.0
    for weight in kernel:
        total += weight
    return np.asarray(kernel) / total


_ORDERED_KERNEL = _ordered_activity_kernel()


def _smooth_in_coordinate_order(raw):
    """Add Gaussian contributions in traversal order before choosing a cut site."""
    profile = np.zeros_like(raw)
    for position in np.flatnonzero(raw):
        start = max(0, position - _RADIUS)
        stop = min(len(raw), position + _RADIUS + 1)
        center = position - _RADIUS
        profile[start:stop] += raw[position] * _ORDERED_KERNEL[start - center:stop - center]
    return profile


_smooth_activity = njit(cache=True, nogil=True)(_smooth_in_coordinate_order) if njit is not None else _smooth_in_coordinate_order


def _base_likelihoods() -> np.ndarray:
    contributions = np.zeros((2, 94, 3))
    for quality in range(_MINIMUM_BASE_QUALITY + 1, 94):
        error = 10 ** (-quality / 10)
        correct, incorrect = log10(1 - error), log10(error / 3)
        scores = diploid_likelihoods([[correct], [incorrect]]).log10
        contributions[0, quality] = scores
        contributions[1, quality] = scores[::-1]
    return contributions


_LIKELIHOODS = _base_likelihoods()


def _accumulate_activity(scores, soft_clips, clipped_reads, reference, start, read_start, cigar, bases,
                         qualities, aligned_first, aligned_last):
    activity_stop = start + len(reference)
    left, read_offset = read_start, 0
    high_quality_clips = 0
    for quality in qualities[:aligned_first]:
        high_quality_clips += quality > _SOFT_CLIP_QUALITY
    for quality in qualities[aligned_last:]:
        high_quality_clips += quality > _SOFT_CLIP_QUALITY
    for index in range(len(cigar)):
        op, size = cigar[index]
        aligned = op == 0 or op == 7 or op == 8
        if aligned or op == 2:
            right = left + size
            for position in range(max(left, start), min(right, activity_stop)):
                relative = position - start
                if op == 2:
                    quality, alternate = _DELETION_QUALITY, 1
                else:
                    offset = read_offset + position - left
                    quality = qualities[offset]
                    alternate = int(bases[offset] != reference[relative])
                    for boundary, adjacent in ((left, index - 1), (right - 1, index + 1)):
                        if position != boundary or not 0 <= adjacent < len(cigar):
                            continue
                        event = cigar[adjacent, 0]
                        if event == 1 or event == 2 or event == 4:
                            alternate = 1
                        if event == 4 and quality > _MINIMUM_BASE_QUALITY:
                            soft_clips[relative] += high_quality_clips
                            clipped_reads[relative] += 1
                for genotype in range(3):
                    scores[relative, genotype] += _LIKELIHOODS[alternate, quality, genotype]
            left = right
        if aligned or op == 1 or op == 4:
            read_offset += size


_fast_accumulate_activity = njit(cache=True, nogil=True, boundscheck=True)(_accumulate_activity) if njit is not None else None


def _accumulate_aligned_read(scores, reference, start, read_start, bases, qualities):
    first = max(0, start - read_start)
    last = min(len(bases), start + len(reference) - read_start)
    for query in range(first, last):
        position = read_start + query - start
        alternate = int(bases[query] != reference[position])
        quality = qualities[query]
        for genotype in range(3):
            scores[position, genotype] += _LIKELIHOODS[alternate, quality, genotype]


_fast_aligned_read = njit(cache=True, nogil=True, boundscheck=True)(_accumulate_aligned_read) if njit is not None else None


def activity_probabilities(source, reference, contig: str, start: int, stop: int, *, fetch_start=None) -> np.ndarray:
    """Return one unsmoothed activity probability per zero-based pileup position."""
    length = reference.get_reference_length(contig)
    ref = np.frombuffer(reference.fetch(contig, start, stop).upper().encode("ascii"), dtype=np.uint8)
    scores = np.zeros((len(ref), 3))
    soft_clips = np.zeros(len(ref), dtype=int)
    clipped_reads = np.zeros(len(ref), dtype=int)
    at_start = Counter()
    for read in source.fetch(contig, start if fetch_start is None else fetch_start, stop):
        if not eligible_read(read, length, minimum_mapq=20, excluded_flags=0x704, same_chromosome_mate=False):
            continue
        left = read.reference_start
        if at_start[left] >= _MAX_READS_PER_ALIGNMENT_START:
            continue
        at_start[left] += 1
        if read.reference_end <= start:
            continue
        qualities = np.frombuffer(read.query_qualities, dtype=np.uint8)
        bases = np.frombuffer(read.query_sequence.upper().encode("ascii"), dtype=np.uint8)
        cigar = read.cigartuples
        if _fast_aligned_read is not None and len(cigar) == 1:
            _fast_aligned_read(scores, ref, start, left, bases, qualities)
            continue
        if _fast_accumulate_activity is not None:
            _fast_accumulate_activity(scores, soft_clips, clipped_reads, ref, start, left, np.asarray(cigar), bases,
                                      qualities, read.query_alignment_start, read.query_alignment_end)
            continue
        read_offset = 0
        high_quality_clipped_bases = (
            np.count_nonzero(qualities[:read.query_alignment_start] > _SOFT_CLIP_QUALITY)
            + np.count_nonzero(qualities[read.query_alignment_end:] > _SOFT_CLIP_QUALITY)
        )
        for i, (operation, size) in enumerate(cigar):
            if operation in _ALIGNED_BASES or operation == 2:
                right = left + size
                a, b = max(left, start), min(right, stop)
                if a < b and operation == 2:
                    scores[a - start:b - start] += _LIKELIHOODS[1, _DELETION_QUALITY]
                if a < b and operation in _ALIGNED_BASES:
                    offset = read_offset + a - left
                    qual = qualities[offset:offset + b - a]
                    alt = bases[offset:offset + b - a] != ref[a - start:b - start]
                    for boundary, adjacent, index in ((left, i - 1, a), (right - 1, i + 1, b - 1)):
                        if boundary != index or not 0 <= adjacent < len(cigar):
                            continue
                        event = cigar[adjacent][0]
                        if event in _ADJACENT_EVENTS:
                            alt[index - a] = True
                        if event == 4 and qual[index - a] > _MINIMUM_BASE_QUALITY:
                            soft_clips[index - start] += high_quality_clipped_bases
                            clipped_reads[index - start] += 1
                    scores[a - start:b - start] += _LIKELIHOODS[alt.astype(np.intp), qual]
                left = right
            if operation in _ALIGNED_BASES or operation in (1, 4):
                read_offset += size
    pl = np.floor((scores.max(axis=1, keepdims=True) - scores) * 10 + .5)
    probability = diploid_activity_probability(pl)
    clipped = (clipped_reads > 0) & (soft_clips > 6 * clipped_reads)
    # BandPass repeats the centered Gaussian for every state produced by a soft clip.
    probability[clipped] *= 1 + 2 * np.minimum(100, soft_clips[clipped] // clipped_reads[clipped])
    return probability


def _region_end(probability, start, max_stop):
    active = probability[start] > .002
    stop = min(start + _MAX_REGION, max_stop)
    changes = np.flatnonzero((probability[start:stop] > .002) != active)
    if len(changes):
        return start + int(changes[0]), active
    if active and stop - start == _MAX_REGION:
        candidates = np.arange(start + _MIN_REGION - 1, min(stop, max_stop - 1))
        valleys = candidates[(probability[candidates] < probability[candidates - 1])
                             & (probability[candidates] <= probability[candidates + 1])]
        if len(valleys):
            stop = int(valleys[::-1][probability[valleys[::-1]].argmin()]) + 1
    return stop, active


class ActivityTiles:
    """Calculate large target profiles on demand, including each tile's Gaussian halo."""

    def __init__(self, source, reference, contig, start, stop, *, fetch_start=None):
        self.source = source
        self.reference = reference
        self.contig = contig
        self.start = start
        self.stop = stop
        self.fetch_start = fetch_start
        self.raw = OrderedDict()
        self.smoothed = OrderedDict()

    def _bounds(self, position):
        start = self.start + (position - self.start) // ACTIVITY_TILE_SIZE * ACTIVITY_TILE_SIZE
        return start, min(self.stop, start + ACTIVITY_TILE_SIZE)

    def _read_activity(self, start, stop):
        fetch_start = self.fetch_start(start) if self.fetch_start is not None else start
        return activity_probabilities(self.source, self.reference, self.contig, start, stop, fetch_start=fetch_start)

    @staticmethod
    def _remember(cache, start, values):
        cache[start] = values
        if len(cache) > 4:
            cache.popitem(last=False)
        return values

    def _raw_tile(self, start, stop):
        if start in self.raw:
            self.raw.move_to_end(start)
            return self.raw[start]
        return self._remember(self.raw, start, self._read_activity(start, stop))

    def is_active(self, position):
        start, stop = self._bounds(position)
        return self._raw_tile(start, stop)[position - start] > 0

    def refresh(self, start, stop):
        """Recalculate only cached bases touched by a newly sampled read stack."""
        for tile, raw in self.raw.items():
            left, right = max(start, tile), min(stop, tile + len(raw))
            if left < right:
                raw[left - tile:right - tile] = self._read_activity(left, right)
        for tile, profile in tuple(self.smoothed.items()):
            left = max(tile, start - _RADIUS)
            right = min(tile + len(profile), stop + _RADIUS)
            if left < right:
                profile[left - tile:right - tile] = self._profile(left, right)

    def _raw_range(self, start, stop):
        parts = []
        while start < stop:
            left, right = self._bounds(start)
            end = min(right, stop)
            parts.append(self._raw_tile(left, right)[start - left:end - left])
            start = end
        return parts[0] if len(parts) == 1 else np.concatenate(parts)

    def _profile(self, start, stop):
        left, right = max(self.start, start - _RADIUS), min(self.stop, stop + _RADIUS)
        return _smooth_activity(self._raw_range(left, right))[start - left:stop - left].copy()

    def _profile_tile(self, start, stop):
        if start in self.smoothed:
            self.smoothed.move_to_end(start)
            return self.smoothed[start]
        return self._remember(self.smoothed, start, self._profile(start, stop))

    def region_end(self, start):
        tile, stop = self._bounds(start)
        if start + _MAX_REGION < stop or stop == self.stop:
            profile = self._profile_tile(tile, stop)
            end, active = _region_end(profile, start - tile, self.stop - tile)
            return tile + end, active
        profile = self._profile(start, min(self.stop, start + _MAX_REGION + 1))
        end, active = _region_end(profile, 0, self.stop - start)
        return start + end, active


def scan_germline_activity(source, reference, contig: str, start: int, stop: int) -> list[tuple[int, int]]:
    """Return candidate assembly windows relative to the requested interval."""
    if stop - start > ACTIVITY_TILE_SIZE:
        activity = ActivityTiles(source, reference, contig, start, stop)
        windows = []
        first = start
        while first < stop:
            end, active = activity.region_end(first)
            if active:
                windows.append((first - start, end - start))
            first = end
        return windows
    profile = _smooth_activity(activity_probabilities(source, reference, contig, start, stop))
    windows = []
    first = 0
    while first < len(profile):
        end, active = _region_end(profile, first, len(profile))
        if active:
            windows.append((first, end))
        first = end
    return windows
