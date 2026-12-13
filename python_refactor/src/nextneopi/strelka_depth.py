"""Estimate the normal chromosome depth used by Strelka somatic WGS."""

from collections import Counter


_BIN_BASES = 16
_REJECTED_FLAGS = 0xF04


class _DepthHistogram:
    def __init__(self):
        self.bins = Counter()
        self.histogram = Counter()
        self.position = None
        self.reads = 0

    def _flush_before(self, stop):
        position = self.position
        while position < stop and self.bins:
            index = position // _BIN_BASES
            boundary = (index + 1) * _BIN_BASES
            right = min(stop, boundary)
            depth = (self.bins[index] + _BIN_BASES // 2) // _BIN_BASES
            if depth:
                self.histogram[depth] += right - position
            if right == boundary:
                self.bins.pop(index, None)
            position = right
        self.position = stop

    def reset_region(self):
        if self.position is not None:
            self._flush_before(self.position + 1)
        self.bins.clear()
        self.position = None

    def add(self, position, length):
        if self.position is None:
            self.position = position
        self._flush_before(position)
        stop = position + length
        while position < stop:
            index = position // _BIN_BASES
            right = min(stop, (index + 1) * _BIN_BASES)
            self.bins[index] += right - position
            position = right
        self.reads += 1

    def median(self):
        total = sum(self.histogram.values())
        if not total:
            return 0.0
        lower, upper = (total - 1) // 2, total // 2
        result = None
        for depth, count in sorted(self.histogram.items()):
            if result is None and lower < count:
                result = depth
            if upper < count:
                return (result + depth) / 2
            lower -= count
            upper -= count


def _segments(length):
    size = 2_000_000
    count = (length + size - 1) // size
    while count > 20:
        size *= 2
        count = (length + size - 1) // size
    step, extra = divmod(length, count)
    return [segment * step + min(segment, extra) for segment in range(count + 1)]


def chromosome_depth(source, chrom):
    """Sample balanced chromosome segments using the 2.9.10 convergence rule."""
    length = source.get_reference_length(chrom)
    if not length:
        return 0.0
    boundaries = _segments(length)
    heads = boundaries[:-1]
    empty = set()
    histogram = _DepthHistogram()
    previous = None
    converged = False
    for cycle in range(10):
        have_data = False
        for index, stop in enumerate(boundaries[1:]):
            if index in empty:
                continue
            start = heads[index]
            histogram.reset_region()
            read_count = 0
            reads = source.fetch(chrom, start, stop) if start < stop else ()
            for read in reads:
                if cycle and converged:
                    return histogram.median()
                position = read.reference_start
                if position < start:
                    continue
                read_count += 1
                if position >= heads[index]:
                    if read_count > 40_000 and position - start >= 10_000:
                        heads[index] = position
                        break
                    heads[index] = position + 1
                if read.flag & _REJECTED_FLAGS:
                    continue
                histogram.add(position, read.query_length)
                if histogram.reads % 1_000_000 == 0:
                    depth = histogram.median()
                    converged = previous is not None and abs(previous - depth) < .05
                    previous = depth
            # An exhausted segment with reads gets one empty pass. The reset on
            # that pass contributes the previous segment's final position.
            if read_count:
                have_data = True
            else:
                empty.add(index)
        if not have_data:
            break
    return histogram.median()
