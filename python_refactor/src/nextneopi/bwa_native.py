"""Align short FASTQ reads with the in-repository BWA-MEM stages."""

from collections import deque
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import ExitStack
from multiprocessing import get_context
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from typing import NamedTuple

from pysam import AlignmentFile, AlignmentHeader, FastxFile

from .alignment_order import write_queryname_bam
from .bwa_chaining import chains_from_located
from .bwa_pairing import decide_pair, estimate_insert_sizes, estimate_insert_summaries, rescue_pair, summarize_end
from .bwa_primary import Region
from .bwa_records import _sam_record, align_region, paired_end_records, single_end_records
from .bwa_regions import REGION_RECORD as _REGION_RECORD, ChainRegion, encode_regions as _encode_regions, read_regions
from .bwa_rust import RustSeedSearch, prepare_rust_library
from .bwa_seeds import PackedFmIndex


class Read(NamedTuple):
    """Immutable FASTQ data sent through the alignment worker queue."""
    name: str
    sequence: str
    quality: str | None


_worker_index: PackedFmIndex | None = None
_worker_header: AlignmentHeader | None = None
_worker_seed_search: RustSeedSearch | None = None
_READ_SUFFIX = re.compile(r"/[0-9]$")
_TEMP_BAM_OPTIONS = [b"level=1"]


def _header_fields(index, group):
    return {
        "HD": {"VN": "1.6", "SO": "unsorted"},
        "SQ": [{"SN": name, "LN": index.contig_bounds(i, False)[1] - index.offsets[i]}
               for i, name in enumerate(index.names)],
        "RG": [{"ID": group, "LB": group, "SM": group, "PL": "ILLUMINA"}],
        "PG": [{"ID": "nextneopi.bwa", "PN": "nextneopi"}],
    }


def _initialize_worker(reference: Path, group: str, rust_library: Path | None) -> None:
    global _worker_index, _worker_header, _worker_seed_search
    _worker_index = PackedFmIndex(reference)
    _worker_header = AlignmentHeader.from_dict(_header_fields(_worker_index, group))
    _worker_seed_search = RustSeedSearch(_worker_index, rust_library) if rust_library is not None else None


def _decode_regions(payload: bytes) -> list[ChainRegion]:
    return [ChainRegion(Region(q0, q1, r0, r1, score, tandem, repetitive, close),
                        contig, true_score, bandwidth, seed_length, coverage, components, alternate)
            for (q0, q1, r0, r1, score, tandem, repetitive, close, contig, true_score, bandwidth,
                 seed_length, coverage, components, alternate) in _REGION_RECORD.iter_unpack(payload)]


def _compute_block(sequences: list[str]) -> list[tuple[bytes, tuple[int, int, int, int]]]:
    if _worker_index is None:
        raise RuntimeError("The alignment worker has no reference index")
    if _worker_seed_search is not None:
        return list(_worker_seed_search.encoded_regions(sequences))
    candidates = _seeded_regions(_worker_index, sequences, None)
    return [(_encode_regions(regions), summarize_end(regions)) for regions in candidates]


def _seeded_regions(index, sequences, seed_search):
    if seed_search is None:
        yield from (read_regions(index, sequence) for sequence in sequences)
    else:
        yield from seed_search.regions(sequences)


def _compute_located_block(job):
    sequences, counts, repeats, offsets, spans, positions = job
    index = _worker_index
    if index is None:
        raise RuntimeError("The alignment worker has no reference index")
    result = []
    for i, sequence in enumerate(sequences):
        chains = None
        if counts[i] >= 0:
            begin, end = offsets[i], offsets[i + 1]
            chains = chains_from_located(index, len(sequence), repeats[i], spans[begin:end], positions[begin:end])
        regions = read_regions(index, sequence, seed_chains=chains)
        result.append((_encode_regions(regions), summarize_end(regions)))
    return result


def _alignment_records(index, header, group, read_number, molecules, regions, models,
                       seed_search=None, encoded_regions=None):
    reduce_large = getattr(seed_search, "reduce_rescued", None)
    match_local = seed_search.mate_match if seed_search is not None else None
    pairing = (seed_search.pairing(index.length, models, _REGION_RECORD.size)
               if seed_search is not None and models is not None and encoded_regions is not None else None)
    primary = pairing.primary_pairs(encoded_regions, read_number) if pairing is not None and regions is None else None
    if regions is None:
        regions = (None for _ in encoded_regions)
    for offset, (molecule, candidates) in enumerate(zip(molecules, regions, strict=True)):
        number = read_number + offset
        if models is None:
            read, = molecule
            ranked, = candidates
            records = single_end_records(index, header, read.name, read.sequence, read.quality, group, ranked, number)
        else:
            (name, left_seq, left_qual), (_, right_seq, right_qual) = molecule
            ends = left_seq, right_seq
            if candidates is None:
                left, right = encoded_regions[offset]
                simple = next(primary) if primary is not None else None
                if simple is not None and simple[0] >= 0:
                    i, j, q1, q2, proper, sub1, sub2 = simple
                    width = _REGION_RECORD.size
                    a = _decode_regions(left[i*width:(i+1)*width])[0]
                    b = _decode_regions(right[j*width:(j+1)*width])[0]
                    hit1 = align_region(index, left_seq, a, q1, sub1)
                    hit2 = align_region(index, right_seq, b, q2, sub2)
                    yield _sam_record(header, name, left_seq, left_qual, group, hit1, mate=hit2,
                                      read_num=1, proper=bool(proper))
                    yield _sam_record(header, name, right_seq, right_qual, group, hit2, mate=hit1,
                                      read_num=2, proper=bool(proper))
                    continue
                candidates = _decode_regions(left), _decode_regions(right)
            ranked = rescue_pair(index, ends, candidates, models, match_local=match_local, reduce_large=reduce_large)
            choice = None
            if pairing is not None and (len(ranked[0]) != 1 or len(ranked[1]) != 1):
                left, right = encoded_regions[offset]
                if ranked[0] != candidates[0]:
                    left = _encode_regions(ranked[0])
                if ranked[1] != candidates[1]:
                    right = _encode_regions(ranked[1])
                choice = pairing.decide(left, right, number)
            if choice is None:
                choice = decide_pair(*ranked, index.length, models, number, keep_rankings=True)
            records = paired_end_records(index, header, name, ends, (left_qual, right_qual),
                                         group, ranked, number, choice)
        yield from records


def _memory_file():
    """An anonymous Linux file usable by htslib with no filesystem traffic."""
    return os.fdopen(os.memfd_create("bwa-block"), "w+b", buffering=0)


def _emit_worker(job):
    path, group, read_number, molecules, encoded, models = job
    if _worker_index is None or _worker_header is None:
        raise RuntimeError("The alignment worker has no reference or BAM header")
    if models is not None:
        # Plain tuples on the wire avoid pickling two named tuples and
        # a duplicate mate name per pair. Names were checked at input.
        molecules = (((name, a, qa), (name, b, qb)) for name, a, qa, b, qb in molecules)
        regions = None  # Decode lazily after the packed pairing pass.
    else:
        regions = ((_decode_regions(payload),) for payload, in encoded)
    # Never buffer the whole run here. One worker returns a single compressed
    # block. The existing file path remains available on systems without memfd.
    with ExitStack() as files:
        memory = None
        if models is not None and _worker_seed_search is not None and hasattr(os, "memfd_create"):
            try:
                memory = files.enter_context(_memory_file())
            except OSError:
                pass
        with AlignmentFile(memory or str(path), "wb", header=_worker_header, format_options=_TEMP_BAM_OPTIONS) as target:
            for record in _alignment_records(_worker_index, _worker_header, group, read_number, molecules, regions, models,
                                             _worker_seed_search, encoded):
                target.write(record)
        if memory is not None:
            memory.seek(0)
            return memory.read()
    return path


def _batches(inputs: list[FastxFile], bases: int, *, on_reads=None) -> Iterator[list[tuple[Read, ...]]]:
    batch = []
    seen = 0
    for pair in zip(*inputs, strict=True):
        if len(pair) == 2:
            left, right = pair
            name = _READ_SUFFIX.sub("", left.name)
            mate = _READ_SUFFIX.sub("", right.name)
            if name != mate:
                raise ValueError(f"FASTQ mates have different names ({name}, {mate})")
            reads = (Read(name, left.sequence, left.quality), Read(name, right.sequence, right.quality))
            seen += len(reads[0].sequence) + len(reads[1].sequence)
        else:
            read, = pair
            reads = (Read(_READ_SUFFIX.sub("", read.name), read.sequence, read.quality),)
            seen += len(reads[0].sequence)
        if on_reads is not None:
            on_reads(reads)
        batch.append(reads)
        if seen >= bases:
            yield batch
            batch, seen = [], 0
    if batch:
        yield batch


def _seed_batches(inputs, bases, pool, workers, block_size=2048):
    """Overlap CPU seeding with FASTQ decoding, keeping insert-size boundaries intact."""
    pending = deque()
    previous = {}
    current = {}
    block = []

    def receive():
        sequences, future = pending.popleft()
        current.update(zip(sequences, future.result(), strict=True))

    def submit():
        nonlocal block
        pending.append((block, pool.submit(_compute_block, block)))
        block = []
        if len(pending) >= workers * 3:
            receive()

    def add(reads):
        for read in reads:
            sequence = read.sequence
            if sequence not in current:
                current[sequence] = previous.get(sequence)
                if current[sequence] is None:
                    block.append(sequence)
                    if len(block) >= block_size:
                        submit()

    for batch in _batches(inputs, bases, on_reads=add):
        if block:
            submit()
        while pending:
            receive()
        previous, current = current, {}
        yield batch, previous


def _prefetch_batches(batches, reader):
    pending = reader.submit(next, batches, None)
    while (batch := pending.result()) is not None:
        pending = reader.submit(next, batches, None)
        yield batch


def write_bwa_bam(reference: Path, reads: tuple[Path, ...], output: Path, temporary: Path,
                  group: str, *, threads: int, sort_memory: str, batch_bases: int | None = None,
                  use_cuda: bool = False, seed_engine: str = "auto",
                  batch_cpu_sets: tuple[str, ...] = (), _read_offset: int = 0) -> None:
    """Write a Picard-ordered BAM for the BC009 alignment settings (-M -Y)."""
    if len(reads) not in (1, 2) or threads < 1 or (batch_bases is not None and batch_bases < 1):
        raise ValueError("Expected one or two read files and positive thread and batch settings")
    temporary.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    if batch_cpu_sets:
        if use_cuda or batch_bases is None:
            raise ValueError("BWA batch CPU sets require CPU alignment and an explicit batch size")
        from .bwa_batch_parallel import write_parallel_batches

        write_parallel_batches(reference, reads, output, temporary, group, threads=threads,
                               sort_memory=sort_memory, batch_bases=batch_bases, seed_engine=seed_engine,
                               cpu_sets=batch_cpu_sets)
        return
    batch_bases = batch_bases or 10_000_000 * threads
    with ExitStack() as stack:
        index = stack.enter_context(PackedFmIndex(reference))
        if use_cuda and seed_engine != "auto":
            raise ValueError("A CPU seed engine cannot be selected with BWA CUDA")
        rust_library = None if use_cuda else prepare_rust_library(temporary, seed_engine)
        seed_backend = "CUDA" if use_cuda else "Rust" if rust_library is not None else "Python"
        print(f"BWA seed search: {seed_backend}", flush=True)
        scratch = Path(stack.enter_context(TemporaryDirectory(prefix="python-mem-", dir=temporary)))
        sources = [stack.enter_context(FastxFile(str(path), persist=False)) for path in reads]
        header_fields = _header_fields(index, group)
        header = AlignmentHeader.from_dict(header_fields)
        pool = None
        if threads > 1 or use_cuda:
            pool = stack.enter_context(ProcessPoolExecutor(max_workers=threads, mp_context=get_context("spawn"),
                                                           initializer=_initialize_worker,
                                                           initargs=(reference, group, rust_library)))
        reader = stack.enter_context(ThreadPoolExecutor(max_workers=1)) if threads > 1 and not use_cuda else None
        seed_search = RustSeedSearch(index, rust_library) if pool is None and rust_library is not None else None
        gpu_search = None
        if use_cuda:
            from .bwa_gpu import CudaSeedSearch

            gpu_search = CudaSeedSearch(index)

        def records():
            read_number = _read_offset
            previous_regions = {}
            if reader is not None and pool is not None:
                batches = _prefetch_batches(_seed_batches(sources, batch_bases, pool, threads), reader)
            else:
                batches = ((batch, None) for batch in _batches(sources, batch_bases))
            for batch, by_sequence in batches:
                if by_sequence is None:
                    sequences = list(dict.fromkeys(read.sequence for molecule in batch for read in molecule))
                if pool is None:
                    blocks = (sequences[i:i + 512] for i in range(0, len(sequences), 512))
                    candidates = (regions for block in blocks for regions in _seeded_regions(index, block, seed_search))
                    by_sequence = dict(zip(sequences, candidates, strict=True))
                    regions = [tuple(by_sequence[read.sequence] for read in molecule) for molecule in batch]
                    models = estimate_insert_sizes(regions, index.length) if len(reads) == 2 else None
                    yield from _alignment_records(index, header, group, read_number, batch, regions, models, seed_search)
                else:
                    if gpu_search is not None:
                        by_sequence = {seq: previous_regions[seq] for seq in sequences if seq in previous_regions}
                        missing = [seq for seq in sequences if seq not in by_sequence]
                        width = max(256, min(2048, (len(missing) + 4 * threads - 1) // (4 * threads)))
                        resolved = pool.map(_compute_located_block, gpu_search.blocks(missing, width))
                        candidates = (item for block in resolved for item in block)
                        by_sequence.update(zip(missing, candidates, strict=True))
                        previous_regions = by_sequence
                        del sequences, missing
                    models = None
                    if len(reads) == 2:
                        summaries = ((by_sequence[first.sequence][1], by_sequence[second.sequence][1])
                                     for first, second in batch)
                        models = estimate_insert_summaries(summaries, index.length)
                        encoded = [(by_sequence[left.sequence][0], by_sequence[right.sequence][0])
                                   for left, right in batch]
                    else:
                        encoded = [(by_sequence[read.sequence][0],) for read, in batch]
                    del by_sequence
                    width = min(4096, max(256, (len(batch) + 2 * threads - 1) // (2 * threads)))
                    def emit_jobs():
                        for i in range(0, len(batch), width):
                            reads_block = batch[i:i + width]
                            if models is not None:
                                reads_block = [(a.name, a.sequence, a.quality, b.sequence, b.quality)
                                               for a, b in reads_block]
                            yield (scratch / f"records-{read_number + i:012}.bam", group, read_number + i,
                                   reads_block, encoded[i:i + width], models)

                    for fragment in pool.map(_emit_worker, emit_jobs()):
                        if isinstance(fragment, bytes):
                            with _memory_file() as stream:
                                if stream.write(fragment) != len(fragment):
                                    raise OSError("Short write while restoring BWA block")
                                stream.seek(0)
                                with AlignmentFile(stream, "rb") as source:
                                    yield from source.fetch(until_eof=True)
                        else:
                            with AlignmentFile(str(fragment), "rb") as source:
                                yield from source.fetch(until_eof=True)
                            fragment.unlink()
                read_number += len(batch)

        write_queryname_bam(records(), header.to_dict(), output, scratch, sort_memory, min(threads, 8),
                            parallel_merge=True, direct_output=True, no_hit_indices=True)
