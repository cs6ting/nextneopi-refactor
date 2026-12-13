"""Chromosome and local high-depth filters for Manta whole-genome calling."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from multiprocessing import get_context

import numpy as np
import pysam


GRAPH_DEPTH_FACTOR = 12
VCF_DEPTH_FACTOR = 3
EVIDENCE_DEPTH_FACTOR = 2 * VCF_DEPTH_FACTOR


class BinnedDepth:
    """Keep rounded 16-base depth and discard bins behind the alignment stream."""

    def __init__(self):
        self.bins = Counter()
        self.position = None

    def add(self, position, length):
        stop = position + length
        for block in range(position // 16, (stop + 15) // 16):
            left = max(position, block * 16)
            right = min(stop, (block + 1) * 16)
            self.bins[block] += right - left

    def at(self, position):
        return (self.bins.get(position // 16, 0) + 8) // 16

    def advance(self, stop, histogram=None):
        position = stop if self.position is None else self.position
        while position < stop and self.bins:
            block = position // 16
            end = min(stop, (block + 1) * 16)
            if histogram is not None and (depth := self.at(position)):
                histogram[depth] += end - position
            if end % 16 == 0:
                self.bins.pop(block, None)
            position = end
        self.position = stop


def _depth_segments(length):
    width = 2_000_000
    while (length + width - 1) // width > 20:
        width *= 2
    count = (length + width - 1) // width
    size, extra = divmod(length, count)
    return tuple((index * size + min(index, extra), (index + 1) * size + min(index + 1, extra))
                 for index in range(count))


def _nonzero_median(histogram):
    count = histogram.total()
    if not count:
        return 0.
    half = (count - 1) // 2
    previous = None
    n = 0
    for depth, amount in sorted(histogram.items()):
        n += amount
        if previous is None and n > half:
            previous = depth
        if n > count // 2:
            return (previous + depth) / 2
    raise AssertionError("Could not determine chromosome depth median")


def estimate_chromosome_depth(source, contig: str, length: int) -> float:
    """Sample chromosome segments and take the median of nonzero read depth."""
    if length <= 0:
        return 0.
    segments = list(_depth_segments(length))
    observed = 0
    previous = None
    converged = False
    histogram = Counter()
    depth = BinnedDepth()
    for cycle in range(10):
        pending = []
        for start, stop in segments:
            if depth.position is not None:
                depth.advance(depth.position + 1, histogram)
            depth = BinnedDepth()
            count_at_start = 0
            last_start = None
            for read in source.fetch(contig, start, stop):
                if cycle and converged:
                    return _nonzero_median(histogram)
                position = read.reference_start
                if position < start:
                    continue
                count_at_start += 1
                if count_at_start > 40_000 and position - start >= 10_000 and position != last_start:
                    pending.append((position, stop))
                    break
                last_start = position
                if read.flag & 0xF04:
                    continue
                length = read.query_length
                if not length:
                    raise ValueError(f"Manta depth requires mapped read sequences in {contig}")
                depth.advance(position, histogram)
                depth.add(position, length)
                observed += 1
                if observed % 1_000_000 == 0:
                    median = _nonzero_median(histogram)
                    converged = previous is not None and abs(previous - median) < .05
                    previous = median
            else:
                if last_start is not None:
                    pending.append((last_start + 1, stop))
        if not pending:
            break
        segments = pending
    return _nonzero_median(histogram)


def _depth_for_contig(fasta, normal, region):
    contig, length = region
    with pysam.AlignmentFile(str(normal), reference_filename=str(fasta)) as source:
        return contig, float(f"{estimate_chromosome_depth(source, contig, length):.2f}")


def chromosome_depths(fasta, normal, *, targets=None, workers=1):
    """Match the centesimal values used by the upstream chromosome-depth file."""
    with pysam.FastaFile(str(fasta)) as reference:
        regions = tuple(zip(reference.references, reference.lengths, strict=True))
    if targets is not None:
        with pysam.TabixFile(str(targets)) as bed:
            contigs = set(bed.contigs)
        regions = tuple(region for region in regions if region[0] in contigs)
    calculate = partial(_depth_for_contig, fasta, normal)
    if workers > 1 and len(regions) > 1:
        with ProcessPoolExecutor(max_workers=min(workers, len(regions)), mp_context=get_context("spawn")) as pool:
            return dict(pool.map(calculate, regions))
    return dict(map(calculate, regions))


def local_depth_reads(source, contig, start, stop, buffer, *, normal, cutoff, keep_unmapped=False):
    """Apply the running normal-sample depth filter used during edge rescans."""
    for read in source.fetch(contig, start, stop):
        position = read.reference_start
        if position >= stop:
            break
        if read.flag & 0x600 or (read.flag & 0x900 and not read.has_tag("SA")):
            continue
        if read.is_unmapped:
            if keep_unmapped:
                yield read
            continue
        if normal:
            left = max(position, start) - start
            right = min(position + (read.query_length or 0), stop) - start
            if right > left:
                buffer[left:right] += 1
        if position < start or buffer[position - start] <= cutoff:
            yield read


def local_depth_buffer(start, stop):
    return np.zeros(stop - start, dtype=np.uint32)
