"""Discover Manta breakpoint-graph shards from coordinate-sorted DNA alignments."""

from collections import Counter
from collections.abc import Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from heapq import merge
from itertools import repeat
from multiprocessing.util import Finalize
from pathlib import Path

import pysam

from .manta_depth import BinnedDepth, GRAPH_DEPTH_FACTOR
from .manta_fragment_distribution import FragmentDistribution
from .manta_fragment_sampling import sample_fragment_lengths
from .manta_graph import LocusGraph
from .manta_locus import observation_locus
from .manta_read_evidence import classify_pair, count_graph_read, pair_observation, semi_aligned_ends, single_read_observations


_BORDER = 5_000
_DENOISE_BATCH = 1_000
_REF_BUFFER = 500
_AMBIGUOUS = str.maketrans(dict.fromkeys("MRWSYKVHDBX", "N"))
_HASH_MASK = (1 << 64) - 1


def _bed_contig_order(names):
    """Reproduce unseeded CPython 2.7 string-set iteration for Manta's BED traversal."""
    def hash_name(name):
        values = name.encode("utf-8")
        value = values[0] << 7
        for base in values:
            value = (value * 1_000_003 ^ base) & _HASH_MASK
        hashed = value ^ len(values)
        return _HASH_MASK - 1 if hashed == _HASH_MASK else hashed

    def insert(table, key):
        hashed, _ = key
        mask = len(table) - 1
        index = hashed & mask
        perturb = hashed
        while table[index] is not None:
            index = (5 * index + perturb + 1) & mask
            perturb >>= 5
        table[index] = key

    table = [None] * 8
    for used, name in enumerate(names, 1):
        insert(table, (hash_name(name), name))
        if used * 3 >= len(table) * 2:
            old_table = table
            minimum_size = used * (4 if used <= 50_000 else 2)
            table = [None] * (1 << minimum_size.bit_length())
            for item in old_table:
                if item is not None:
                    insert(table, item)
    return [item[1] for item in table if item is not None]


def graph_scan_regions(reference_lengths: dict[str, int], bed: Path | None, *,
                       maximum_region: int = 12_000_000, maximum_group: int = 200_000):
    """Yield the original scan batches from an indexed WES BED or all reference contigs."""
    if min(maximum_region, maximum_group) <= 0:
        raise ValueError("Manta scan and batch lengths must be positive")

    def input_regions():
        if bed is None:
            for name, length in reference_lengths.items():
                yield name, 0, length
            return
        with pysam.TabixFile(str(bed)) as targets:
            for name in _bed_contig_order(targets.contigs):
                length = reference_lengths[name]
                for row in targets.fetch(name, 0, length, parser=pysam.asBed()):
                    yield name, max(0, row.start), min(length, row.end)

    batch = []
    batch_size = 0
    for name, start, stop in input_regions():
        length = stop - start
        if length <= 0:
            continue
        count = (length + maximum_region - 1) // maximum_region
        size, remainder = divmod(length, count)
        for segment in range(count):
            width = size + (segment < remainder)
            if batch and batch_size + width > maximum_group:
                yield tuple(batch)
                batch, batch_size = [], 0
            batch.append((name, start, start + width))
            batch_size += width
            start += width
    if batch:
        yield tuple(batch)


@dataclass(frozen=True)
class FragmentRanges:
    proper_pair: tuple[int, int]
    breakpoint_maxima: tuple[int, int]

    @classmethod
    def from_distribution(cls, distribution: FragmentDistribution):
        return cls((distribution.quantile(.01), distribution.quantile(.99)),
                   (distribution.quantile(.75), distribution.quantile(.9)))


def _eligible_reads(source, contig, start, stop, ranges, sequence, offset, minimum_mapq, minimum_size, counts):
    proper_pair = ranges.proper_pair if ranges is not None else None
    for read in source.fetch(contig, start, stop):
        if counts is not None:
            # A boundary-spanning read contributes to the scanned background
            # even when its start excludes it from this shard's graph evidence.
            supports = count_graph_read(read, proper_pair, counts, minimum_mapq, minimum_size, sequence, offset)
            if supports and read.reference_start >= start:
                yield read, ranges
            continue
        if read.reference_start < start:
            continue
        if read.flag & 0x604 or read.mapping_quality < minimum_mapq:
            continue
        split = read.has_tag("SA") and isinstance(read.get_tag("SA"), str)
        if read.flag & 0x900 and not split:
            continue
        if (split or (proper_pair is not None and classify_pair(read, proper_pair).supports_graph)
                or any(op in (1, 2) and size >= minimum_size for op, size in read.cigartuples or ())
                or (minimum_size <= 100 and max(semi_aligned_ends(read, sequence, offset)) >= 8)):
            yield read, ranges


def _wgs_graph_reads(sources, statistics, counts, region, sequence, offset, minimum_mapq, minimum_size, cutoff):
    contig, start, stop = region
    streams = [zip(repeat(sample), source.fetch(contig, start, stop))
               for sample, source in enumerate(sources)]
    metrics = tuple(count if count is not None else Counter() for count in counts)
    depth = BinnedDepth()
    for sample, read in merge(*streams, key=lambda item: item[1].reference_start):
        if read.flag & 0x604 or (read.flag & 0x900 and not read.has_tag("SA")):
            continue
        position = read.reference_start
        depth.advance(position)
        if sample == 0 and read.query_length:
            depth.add(position, read.query_length)
        if depth.at(position) > cutoff:
            continue
        ranges = statistics[sample]
        proper_pair = ranges.proper_pair if ranges is not None else None
        if count_graph_read(read, proper_pair, metrics[sample], minimum_mapq, minimum_size, sequence, offset) and position >= start:
            yield read, ranges


def _add_region(graph, reference, sources, statistics, lengths, region, minimum_mapq, minimum_size, counts,
                cutoff=None):
    contig, start, stop = region
    size = lengths[contig]
    offset = max(0, start - _REF_BUFFER)
    sequence = reference.fetch(contig, offset, min(size, stop + _REF_BUFFER)).upper().translate(_AMBIGUOUS)
    if cutoff is None:
        streams = (_eligible_reads(source, contig, start, stop, ranges, sequence, offset, minimum_mapq,
                                  minimum_size, metrics)
                   for source, ranges, metrics in zip(sources, statistics, counts, strict=True))
        reads = merge(*streams, key=lambda item: item[0].reference_start)
    else:
        reads = _wgs_graph_reads(sources, statistics, counts, region, sequence, offset, minimum_mapq, minimum_size, cutoff)
    clean_at = start + _BORDER if start else 0
    clean_stop = stop - _BORDER if stop < size else stop

    def advance(position):
        nonlocal clean_at
        ready = min(clean_stop, position - _BORDER + 1)
        while clean_at + _DENOISE_BATCH <= ready:
            graph.clean_region(contig, clean_at, clean_at + _DENOISE_BATCH)
            clean_at += _DENOISE_BATCH
        if position - _BORDER >= clean_stop and clean_at < clean_stop:
            graph.clean_region(contig, clean_at, clean_stop)
            clean_at = clean_stop

    for read, ranges in reads:
        advance(read.reference_start)
        alignment = (read.reference_start, read.reference_end)
        for candidate in single_read_observations(read, lengths, sequence, offset, minimum_mapq=minimum_mapq,
                                                  minimum_size=minimum_size):
            graph.add(observation_locus(candidate, alignment))
        if ranges is not None:
            candidate = pair_observation(read, lengths, proper_pair_maximum=ranges.proper_pair[1],
                                         breakpoint_maxima=ranges.breakpoint_maxima, minimum_size=minimum_size)
            if candidate is not None:
                graph.add(observation_locus(candidate, alignment))
    advance(stop + _BORDER)


class _GroupedFetch:
    """Stream adjacent, disjoint BED ranges with one BAM seek per group."""

    def __init__(self, source, contig, start, stop):
        self.source = source
        self.stream = source.fetch(contig, start, stop)
        self.pending = None
        self.crossing = []

    def fetch(self, contig, start, stop):
        if self.stream is None:
            yield from self.source.fetch(contig, start, stop)
            return
        # Include boundary-spanning records again, in original BAM order.
        retained = []
        for read, end in self.crossing:
            if end > start:
                yield read
                if end > stop:
                    retained.append((read, end))
        read = self.pending
        if read is None:
            read = next(self.stream, None)
        while read is not None and read.reference_start < stop:
            # htslib assigns a one-base span to a zero-span alignment.
            end = read.reference_end or read.reference_start + 1
            if end > start:
                yield read
                if end > stop and len(retained) <= 8192:
                    retained.append((read, end))
            read = next(self.stream, None)
        self.pending = read
        if len(retained) > 8192:
            # Bound the number of BAM buffers held at extreme depth.
            self.stream = None
            retained.clear()
        self.crossing = retained


def _region_inputs(sources, regions):
    if not isinstance(regions, tuple) or not all(isinstance(src, pysam.AlignmentFile) and src.is_bam
                                                 for src in sources):
        for region in regions:
            yield sources, region
        return
    i = 0
    while i < len(regions):
        contig, start, stop = regions[i]
        j = i + 1
        while j < len(regions):
            chrom, left, right = regions[j]
            if chrom != contig or not stop <= left <= stop + 4096 or right - start > 65536 or left >= right:
                break
            stop = right
            j += 1
        group = sources if j == i + 1 else tuple(_GroupedFetch(src, contig, start, stop) for src in sources)
        for k in range(i, j):
            yield group, regions[k]
        i = j


def estimate_graph_shard(reference: pysam.FastaFile, sources: Sequence[pysam.AlignmentFile],
                         statistics: Sequence[FragmentRanges | None], regions: Iterable[tuple[str, int, int]], *,
                         minimum_mapq: int = 15, minimum_size: int = 8,
                         minimum_weight: int = 9, counts: Sequence[Counter] | None = None,
                         chromosome_depth=None) -> LocusGraph:
    """Build an unfinalized graph from half-open intervals and indexed BAMs."""
    if not sources or len(sources) != len(statistics):
        raise ValueError("Expected a fragment distribution for every input BAM")
    lengths = dict(zip(sources[0].references, sources[0].lengths, strict=True))
    graph = LocusGraph(lengths, minimum_weight=minimum_weight)
    metrics = (None,) * len(sources) if counts is None else counts
    for inputs, region in _region_inputs(sources, regions):
        cutoff = None if chromosome_depth is None else GRAPH_DEPTH_FACTOR * chromosome_depth.get(region[0], 0.)
        _add_region(graph, reference, inputs, statistics, lengths, region, minimum_mapq, minimum_size, metrics, cutoff)
    return graph


def _open_scan_inputs(stack, fasta, bams):
    reference = stack.enter_context(pysam.FastaFile(str(fasta)))
    sources = tuple(stack.enter_context(pysam.AlignmentFile(str(path), reference_filename=str(fasta)))
                    for path in bams)
    return reference, sources


def _scan_batch(reference, sources, statistics, count_reads, chromosome_depth, regions):
    counts = tuple(Counter() for _ in sources) if count_reads else None
    # Manta archives only nonempty loci and assigns dense IDs when they are read back.
    graph = estimate_graph_shard(reference, sources, statistics, regions, counts=counts, chromosome_depth=chromosome_depth)
    return list(enumerate(locus for _, locus in graph)), counts


_scan_worker_inputs = None


def _prepare_scan_worker(fasta, bams, statistics, count_reads, chromosome_depth):
    global _scan_worker_inputs
    with ExitStack() as stack:
        reference, sources = _open_scan_inputs(stack, fasta, bams)
        _scan_worker_inputs = reference, sources, statistics, count_reads, chromosome_depth
        Finalize(None, stack.pop_all().close, exitpriority=10)


def _scan_worker_batch(regions):
    if _scan_worker_inputs is None:
        raise RuntimeError("The Manta graph worker has no input handles")
    return _scan_batch(*_scan_worker_inputs, regions)


def _discover_graph(fasta, normal, tumor, bed, workers, count_reads, *,
                    chromosome_depth=None, paired_samples=(True, True)):
    bams = (normal, tumor)
    fragment_models = []
    with pysam.FastaFile(str(fasta)) as reference:
        lengths = dict(zip(reference.references, reference.lengths, strict=True))
    for path, paired in zip(bams, paired_samples, strict=True):
        if not paired:
            fragment_models.append(None)
            continue
        with pysam.AlignmentFile(str(path), reference_filename=str(fasta)) as source:
            fragment_models.append(sample_fragment_lengths(source).distribution)
    distributions = tuple(FragmentRanges.from_distribution(model) if model is not None else None
                          for model in fragment_models)
    batches = tuple(graph_scan_regions(lengths, bed))
    if not batches:
        raise ValueError("The Manta scan contains no callable regions")
    graph = LocusGraph(lengths)
    total = tuple(Counter() for _ in bams)

    def collect(shards):
        for index, (loci, counts) in enumerate(shards):
            if index == 0:
                graph.seed(loci)
            else:
                for _, locus in loci:
                    graph.add(locus)
            if counts is not None:
                for sample, batch_counts in zip(total, counts, strict=True):
                    sample.update(batch_counts)

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers, initializer=_prepare_scan_worker,
                                 initargs=(fasta, bams, distributions, count_reads, chromosome_depth)) as pool:
            collect(pool.map(_scan_worker_batch, batches))
    else:
        with ExitStack() as stack:
            reference, sources = _open_scan_inputs(stack, fasta, bams)
            collect(_scan_batch(reference, sources, distributions, count_reads, chromosome_depth, batch) for batch in batches)
    graph.finish()
    return graph, distributions, total, tuple(fragment_models)


def discover_paired_wes_graph(fasta: Path, normal: Path, tumor: Path, bed: Path, *, workers: int = 1) -> LocusGraph:
    """Build and finalize a paired exome graph from indexed normal and tumor BAMs."""
    graph, _, _, _ = _discover_graph(fasta, normal, tumor, bed, workers, False)
    return graph


def discover_paired_wes_graph_evidence(fasta: Path, normal: Path, tumor: Path, bed: Path, *, workers: int = 1):
    """Return the graph, fragment ranges and background counts from the same BAM scans."""
    return _discover_graph(fasta, normal, tumor, bed, workers, True)[:3]


def discover_paired_wes_calling_inputs(fasta: Path, normal: Path, tumor: Path, bed: Path, *, workers: int = 1):
    """Return the graph and read statistics needed for candidate scoring."""
    return discover_calling_inputs(fasta, normal, tumor, bed, workers=workers)


def discover_calling_inputs(fasta, normal, tumor, bed, *, workers=1, chromosome_depth=None, paired_samples=(True, True)):
    return _discover_graph(fasta, normal, tumor, bed, workers, True, chromosome_depth=chromosome_depth,
                           paired_samples=paired_samples)
