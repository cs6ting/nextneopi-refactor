"""Select reads by alignment-start stride with Mutect2's mapping-quality rules."""

from bisect import bisect_left, bisect_right
from collections.abc import Callable, Iterable, Iterator
from copy import copy
from heapq import merge
from itertools import accumulate
from operator import itemgetter
from typing import TypeVar

import pysam

from .java_random import JavaRandom

_SUSPICIOUS_QUALITY = 50
_Read = TypeVar("_Read")


def _keep(reads, limit, random, alignment):
    if len(reads) <= limit:
        return reads
    retained = []
    for count, item in enumerate((item for item in reads if alignment(item).mapping_quality > _SUSPICIOUS_QUALITY), 1):
        if count <= limit:
            retained.append(item)
        elif (slot := random.integer(count)) < limit:
            retained[slot] = item
    return sorted(retained, key=lambda item: alignment(item).reference_start)


def downsample_reads(
    reads: Iterable[_Read], *, maximum_reads: int = 50, maximum_suspicious: int = 0,
    stride: int = 1, random: JavaRandom | None = None, alignment: Callable[[_Read], pysam.AlignedSegment] = lambda read: read,
) -> Iterator[_Read]:
    """Apply Mutect2's sampler to a combined coordinate-ordered stream of aligned reads."""
    if stride < 1:
        raise ValueError("Alignment-start stride must be positive")
    generator = random if random is not None else JavaRandom()
    limit = maximum_reads * stride if maximum_reads > 0 else (1 << 31) - 1
    suspicious_limit = maximum_suspicious * stride if maximum_suspicious > 0 else (1 << 31) - 1
    previous = (-1, -1)
    anchor = (-1, -1)
    pending = []
    suspicious = 0
    for item in reads:
        read = alignment(item)
        position = (read.reference_id, read.reference_start)
        if position[0] < 0 or position[1] < 0 or position < previous:
            raise ValueError("Mutect2 downsampling requires assigned, coordinate-ordered alignments")
        previous = position
        if position[0] != anchor[0] or position[1] >= anchor[1] + stride:
            if suspicious < suspicious_limit:
                yield from _keep(pending, limit, generator, alignment)
            anchor, pending, suspicious = position, [], 0
        suspicious += read.mapping_quality <= _SUSPICIOUS_QUALITY
        if suspicious < suspicious_limit:
            pending.append(item)
    if suspicious < suspicious_limit:
        yield from _keep(pending, limit, generator, alignment)


class SampledReads:
    """A coordinate lookup over one sample's reads retained in the current group of targets."""

    def __init__(self, reads: list[pysam.AlignedSegment], *, screening_length: int = 0):
        self.reads = reads
        self.screening_length = screening_length
        self.starts = tuple(read.reference_start for read in reads)
        self.ends = tuple(accumulate((read.reference_end for read in reads), max))

    def fetch_unmodified(self, start, stop):
        lower = bisect_right(self.ends, start)
        upper = bisect_left(self.starts, stop)
        return (self.reads[i] for i in range(lower, upper) if self.reads[i].reference_end > start)

    def fetch(self, contig, start, stop):
        # Genotyping may adjust base qualities on the reads returned by this query.
        return (copy(read) for read in self.fetch_unmodified(start, stop))


def _padded_target_groups(intervals, length, padding):
    group = []
    first = stop = 0
    for interval in intervals:
        start = max(0, interval[1] - 1 - padding)
        if group and start > stop:
            yield first, stop, group
            group = []
        if not group:
            first = start
        group.append(interval)
        stop = min(length, interval[2] + padding)
    if group:
        yield first, stop, group


def _position_order(item):
    read = item[1]
    return (read.reference_start, read.is_reverse, read.query_name or "*", read.flag, read.mapping_quality,
            read.next_reference_id, read.next_reference_start, read.template_length)


def sample_target_groups(tumor, normal, contig, intervals, length, padding, *, eligible, random,
                         screening_length=0):
    """Sample the shared coordinate stream once and return both sample views for each padded group."""
    previous_stop = -1
    retained = [[], []]
    for first, stop, group in _padded_target_groups(intervals, length, padding):
        def source(bam, sample):
            return ((sample, read) for read in bam.fetch(contig, first, stop)
                    if read.reference_start >= previous_stop)

        combined = merge(source(tumor, 0), source(normal, 1), key=_position_order)
        eligible_reads = (item for item in combined if eligible(item[1], length))
        # A long read can overlap two padded groups without being sampled twice.
        retained = [[read for read in reads if read.reference_end > first] for reads in retained]
        for sample, read in downsample_reads(eligible_reads, random=random, alignment=itemgetter(1)):
            retained[sample].append(read)
        yield (group, SampledReads(retained[0], screening_length=screening_length),
               SampledReads(retained[1], screening_length=screening_length))
        previous_stop = stop


def sample_target_tiles(tumor, normal, contig, groups, length, halo, *, eligible, random,
                        screening_length=0):
    """Sample the combined stream once, retaining only a tile and its assembly halo."""
    previous_stop = -1
    retained = [[], []]
    for first, stop, tiles in groups:
        def source(bam, sample):
            return ((sample, read) for read in bam.fetch(contig, first, stop)
                    if read.reference_start >= previous_stop)

        combined = merge(source(tumor, 0), source(normal, 1), key=_position_order)
        screened = (item for item in combined if eligible(item[1], length))
        sampled = iter(downsample_reads(screened, random=random, alignment=itemgetter(1)))
        pending = next(sampled, None)
        for left, right in tiles:
            lower, upper = max(0, left - halo), min(length, right + halo)
            retained = [[read for read in reads if read.reference_end > lower] for reads in retained]
            while pending is not None and pending[1].reference_start < upper:
                sample, read = pending
                if read.reference_end > lower:
                    retained[sample].append(read)
                pending = next(sampled, None)
            yield tuple(SampledReads(reads.copy(), screening_length=screening_length) for reads in retained)
        if pending is not None:
            # Advance the random stream even if no final tile needs this alignment.
            for _ in sampled:
                pass
        previous_stop = stop
