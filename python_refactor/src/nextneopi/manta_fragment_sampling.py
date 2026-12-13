"""Collect Manta fragment-length statistics from a coordinate-sorted BAM."""

from collections import Counter
from dataclasses import dataclass

import numpy as np
import pysam

from .manta_fragment_distribution import FragmentDistribution


@dataclass(frozen=True)
class SampledFragments:
    distribution: FragmentDistribution
    reads: int
    paired: int
    paired_mapq_zero: int
    high_confidence_pairs: int
    converged: bool


class _PairFilter:
    def __init__(self):
        self.waiting = set()
        self.chromosome = None
        self.position = None
        self.at_position = 0

    def _acceptable_cigar(self, read):
        cigar = read.cigartuples or ()
        if read.is_reverse:
            cigar = reversed(cigar)
        matched = skipped = clipped = False
        for op, _ in cigar:
            if op in (0, 7, 8) and not clipped:
                matched = True
            elif op == 3 and not skipped:
                skipped = True
            elif op == 4:
                clipped = True
            else:
                return False
        return matched

    def is_observation(self, read):
        if (not read.is_paired or read.flag & 0xF0C or read.reference_id != read.next_reference_id
                or not read.mapping_quality or read.has_tag("SA") or not self._acceptable_cigar(read)):
            return False
        if self.chromosome != read.reference_id:
            self.waiting.clear()
            self.chromosome = read.reference_id
            self.position = None
        position = read.reference_start
        if self.position != position:
            self.position = position
            self.at_position = 0
        if not read.template_length:
            return False
        if position >= read.next_reference_start:
            mate = (read.query_name, not read.is_read1)
            if mate in self.waiting:
                self.waiting.remove(mate)
                return True
            if position > read.next_reference_start:
                return False
        if not self.at_position:
            self.at_position = 1
            if len(self.waiting) > 100_000:
                self.waiting.clear()
            if all(op != 3 for op, _ in read.cigartuples):
                self.waiting.add((read.query_name, read.is_read1))
        return False


def _orientation(read):
    start, mate = read.reference_start, read.next_reference_start
    forward, mate_forward = not read.is_reverse, not read.mate_is_reverse
    if not read.is_read1:
        start, mate, forward, mate_forward = mate, start, mate_forward, forward
    if forward == mate_forward:
        return "Fp" if (start < mate) == forward else "Fm"
    return "Rp" if abs(start - mate) <= 2 or (forward if start < mate else mate_forward) else "Rm"


def _fragment_length(read):
    length = abs(read.template_length) - sum(size for op, size in read.cigartuples if op == 3)
    if length <= 0:
        raise ValueError(f"Invalid template length in {read.query_name}")
    scale = 1
    while length > 1_000:
        scale *= 10
        length //= 10
    return length * scale


def _converged(previous, current):
    probability = np.float32(.05)
    while probability < 1:
        size = current.quantile(probability)
        if previous.quantile(probability) != size or abs(previous.cdf(size) - current.cdf(size)) >= np.float32(.001):
            return False
        probability += np.float32(.1)
    return True


def sample_fragment_lengths(source: pysam.AlignmentFile) -> SampledFragments:
    """Round-robin through chromosomes until Manta's fragment statistics stabilize."""
    highest = [-1] * len(source.references)
    filter_pairs = _PairFilter()
    histogram = Counter()
    orientations = Counter()
    buffered = Counter()
    pending = []
    small_oriented = abnormal = reads = paired = low_mapq = qualifying = observations = 0
    previous = None
    converged = False
    active = True

    def flush():
        nonlocal qualifying, observations, small_oriented, abnormal
        usable = small_oriented and 100 * abnormal < small_oriented
        if usable:
            histogram.update(buffered)
            observations += small_oriented
            qualifying += len(pending)
            for orientation in pending[:max(0, 100_000 - orientations.total())]:
                orientations[orientation] += 1
        buffered.clear()
        pending.clear()
        small_oriented = abnormal = 0
        return usable

    while active and not converged and observations <= 5_000_000:
        active = False
        for chrom, (contig, size) in enumerate(zip(source.references, source.lengths, strict=True)):
            while (start := highest[chrom] + 1) < size:
                stop_slice = False
                for read in source.fetch(contig, start, size):
                    position = read.reference_start + 1
                    if position < start:
                        continue
                    highest[chrom] = position
                    active = True
                    reads += 1
                    if read.is_paired:
                        paired += 1
                        low_mapq += not read.mapping_quality
                    if not filter_pairs.is_observation(read):
                        continue
                    orientation = _orientation(read)
                    pending.append(orientation)
                    if orientation != "Rp":
                        continue
                    length = _fragment_length(read)
                    buffered[length] += 1
                    small_oriented += 1
                    abnormal += length >= 5_000
                    if small_oriented < 1_000:
                        continue
                    if not flush():
                        highest[chrom] += max(1, size // 100)
                        break
                    if observations % 100_000 == 0:
                        current = FragmentDistribution(histogram)
                        converged = previous is not None and _converged(previous, current)
                        previous = current
                        stop_slice = True
                        break
                if highest[chrom] <= start:
                    highest[chrom] += max(1, size // 100)
                if stop_slice:
                    break
            if converged or observations > 5_000_000:
                break
    flush()
    if observations < 100 or orientations["Rp"] < int(np.float32(.9) * orientations.total()):
        raise ValueError("Insufficient high-confidence inward-facing pairs to estimate Manta fragment lengths")
    distribution = FragmentDistribution(histogram).without_upper_tail(.9995)
    return SampledFragments(distribution, reads, paired, low_mapq, qualifying, converged)
