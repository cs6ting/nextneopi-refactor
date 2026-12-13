"""Share decoded BAM records between the calling passes over one WES batch."""

from bisect import bisect_left, bisect_right
from heapq import merge
from itertools import accumulate, islice, takewhile

import pysam


class ReadSpanHistory:
    """Track the deletion span limit at the time a buffered read is realigned."""

    MAX_INDEL_SIZE = 49
    INITIAL_READ_SIZE = 250
    BUFFER_PADDING = 200

    def __init__(self, samples, chrom: str, start: int, end: int):
        self.samples, self.chrom, self.start, self.end = samples, chrom, start, end
        self.positions = None
        self.limits = []

    def _load(self):
        self.positions = []
        max_span, max_read_size = self.MAX_INDEL_SIZE, self.INITIAL_READ_SIZE
        streams = (sample.fetch(self.chrom, self.start, self.end, multiple_iterators=True)
                   for sample in self.samples)
        for read in merge(*streams, key=lambda read: read.reference_start):
            if (read.is_unmapped or read.is_secondary or read.is_supplementary
                    or read.is_duplicate or read.is_qcfail or not read.query_length):
                continue
            span = sum(length for op, length in read.cigartuples or ()
                       if op == 2 and length <= self.MAX_INDEL_SIZE)
            read_size = read.query_length * 5 // 4
            if span > max_span or read_size > max_read_size:
                max_span = max(max_span, span)
                max_read_size = max(max_read_size, read_size)
                self.positions.append(read.reference_start)
                self.limits.append((max_span, max_read_size))

    def accepts(self, original: pysam.AlignedSegment, aligned: pysam.AlignedSegment) -> bool:
        extra_span = aligned.reference_length - aligned.query_length
        if extra_span <= self.MAX_INDEL_SIZE:
            return True
        _, span, _ = self._limits_for(original)
        return extra_span <= span

    def _limits_for(self, original: pysam.AlignedSegment) -> tuple[int, int, int]:
        if self.positions is None:
            self._load()
        edge = takewhile(lambda item: item[0] not in (0, 7, 8), original.cigartuples or ())
        buffer_pos = original.reference_start - sum(length for op, length in edge if op in (1, 4))
        index = 0
        span, read_size = self.MAX_INDEL_SIZE, self.INITIAL_READ_SIZE
        # A size increase extends the read buffer, which may expose another increase before this read is processed.
        while (next_index := bisect_right(self.positions, buffer_pos + self.BUFFER_PADDING + read_size + span,
                                          lo=index)) > index:
            index = next_index
            span, read_size = self.limits[index - 1]
        return buffer_pos, span, read_size

    def realignment_range(self, read: pysam.AlignedSegment) -> tuple[int, int]:
        position, span, read_size = self._limits_for(read)
        return max(0, position - span + 1), position + read_size + span + self.BUFFER_PADDING


class ReadWindow:
    def __init__(self, source: pysam.AlignmentFile, chrom: str, start: int, end: int, *,
                 pileup_start: int | None = None, span_history: ReadSpanHistory | None = None):
        self.source, self.chrom, self.start, self.end = source, chrom, start, end
        self.pileup_start = pileup_start
        self.span_history = span_history
        limit = 100_000
        reads = list(islice(source.fetch(chrom, start, end), limit + 1))
        self.reads = reads if len(reads) <= limit else None
        self.realignments: dict[tuple, pysam.AlignedSegment | None] | None = None
        if self.reads is not None:
            self.realignments = {}
            self.starts = tuple(read.reference_start for read in reads)
            self.stops = tuple(max(read.reference_start + 1, read.reference_end or 0) for read in reads)
            self.prefix_stops = tuple(accumulate(self.stops, max))

    def accepts_input_start(self, input_start: int, alignment_start: int) -> bool:
        # The ordered stream has already processed positions before its input record.
        return self.pileup_start is None or alignment_start >= input_start

    def keeps_for_pileup(self, read: pysam.AlignedSegment, input_start: int) -> bool:
        if not self.accepts_input_start(input_start, read.reference_start):
            return False
        if self.pileup_start is None or read.reference_start - read.query_length >= self.pileup_start:
            return True
        position = read.reference_start
        for operation, count in read.cigartuples or ():
            if operation in (0, 7, 8):
                break
            if operation in (1, 4):
                position -= count
        return position >= self.pileup_start

    def fetch(self, chrom: str, start: int, end: int):
        if self.reads is None or chrom != self.chrom or not self.start <= start <= end <= self.end:
            yield from self.source.fetch(chrom, start, end)
            return
        if start == end:
            return
        last = bisect_left(self.starts, end)
        first = bisect_right(self.prefix_stops, start, hi=last)
        for index in range(first, last):
            if self.stops[index] > start:
                yield self.reads[index]
