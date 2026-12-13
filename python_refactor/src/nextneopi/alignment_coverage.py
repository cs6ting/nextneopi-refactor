"""Calculate per-base and target coverage from coordinate-sorted BAM records."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from gzip import open as gzip_open
from io import BytesIO
from itertools import chain, islice
from multiprocessing import get_context
from os import fsdecode
from pathlib import Path
from struct import Struct
from tempfile import TemporaryDirectory
from typing import BinaryIO, TextIO

import numpy as np
from pysam import AlignmentFile, BGZFile, tabix_index

from .alignment_flagstat import _bam_chunks, _is_bgzf, _read_u32

try:
    from numba import njit
    from numba.extending import register_jitable
except ImportError:
    njit = None
    register_jitable = None


EXCLUDED_FLAGS = 0x704
DEPTH_LIMIT = 400_000
ARRAY_CHUNK = 4_000_000
PARALLEL_READ_MIN = 500_000
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
BAM_CORE = Struct("<8i")
CIGAR_WORD = Struct("<I")


def coverage_products(prefix: Path, targeted: bool) -> tuple[Path, ...]:
    suffixes = ["mosdepth.summary.txt", "mosdepth.global.dist.txt", "per-base.bed.gz", "per-base.bed.gz.csi"]
    if targeted:
        suffixes += ["mosdepth.region.dist.txt", "regions.bed.gz", "regions.bed.gz.csi"]
    return tuple(prefix.parent / f"{prefix.name}.{suffix}" for suffix in suffixes)


def _bed_regions(bed: Path) -> dict[str, list[tuple[int, int, str]]]:
    regions = defaultdict(list)
    opener = gzip_open if bed.suffix in {".gz", ".bgz"} else open
    with opener(bed, "rt") as source:
        for line in source:
            if line.startswith(("#", "track ")):
                continue
            columns = line.rstrip("\n").split("\t", 4)
            if len(columns) < 3:
                continue
            chrom, first, last, *rest = columns
            start, end = int(first), int(last)
            if start < 0 or end < start:
                raise ValueError(f"Invalid target coordinates in {bed}: {line.rstrip()}")
            regions[chrom].append((start, end, rest[0].strip() if rest else ""))
    for intervals in regions.values():
        intervals.sort(key=lambda interval: interval[0])
    return regions


def _blocks(start: int, cigar: list[tuple[int, int]]) -> list[tuple[int, int]]:
    blocks = []
    for operation, length in cigar:
        if operation in (0, 7, 8):
            end = start + length
            if blocks and blocks[-1][1] == start:
                blocks[-1] = (blocks[-1][0], end)
            else:
                blocks.append((start, end))
            start = end
        elif operation in (2, 3):
            start += length
    return blocks


def _overlap(first: list[tuple[int, int]], second: list[tuple[int, int]]):
    i = j = 0
    while i < len(first) and j < len(second):
        first_start, first_end = first[i]
        second_start, second_end = second[j]
        start, end = max(first_start, second_start), min(first_end, second_end)
        if start < end:
            yield start, end
        i += first_end <= second_end
        j += second_end <= first_end


def _count_coverage_cores(data, reference_id, events):
    paired = np.empty((len(data) // 36, 2), dtype=np.int64)
    offset = used = 0
    while offset + 4 <= len(data):
        size = _read_u32(data, offset)
        if size < 32:
            return -1, paired[:0], True
        stop = offset + size + 4
        if stop > len(data):
            break
        if _read_u32(data, offset + 4) != reference_id:
            return offset, paired[:used], True
        packed = _read_u32(data, offset + 16)
        flag = packed >> 16
        if not flag & EXCLUDED_FLAGS:
            start = _read_u32(data, offset + 8)
            operations = packed & 0xFFFF
            cigar = offset + 36 + int(data[offset + 12])
            if start >= len(events) or cigar + operations * 4 > stop:
                return -1, paired[:0], True
            if operations == 2:
                first, second = _read_u32(data, cigar), _read_u32(data, cigar + 4)
                if first & 15 == 4 and second & 15 == 3 and first >> 4 == _read_u32(data, offset + 20):
                    # The BAM CG placeholder may stand in for a CIGAR stored in a tag.
                    return -1, paired[:0], True
            position = start
            for index in range(operations):
                word = _read_u32(data, cigar + index * 4)
                operation, span = word & 15, word >> 4
                end = position + span
                if operation in (0, 7, 8):
                    if end >= len(events):
                        return -1, paired[:0], True
                    events[position] += 1
                    events[end] -= 1
                    position = end
                elif operation in (2, 3):
                    position = end
            if flag & 0x2 and not flag & 0x800:
                paired[used, 0] = offset
                paired[used, 1] = max(start + 1, position) if operations else -1
                used += 1
        offset = stop
    return offset, paired[:used], False


_compiled_coverage_cores = njit(cache=True, nogil=True)(_count_coverage_cores) if njit is not None else None


def _packed_blocks(data, cigar, operations, start):
    if operations == 1:
        word, = CIGAR_WORD.unpack_from(data, cigar)
        return ((start, start + (word >> 4)),) if word & 15 in (0, 7, 8) else ()
    words = CIGAR_WORD.iter_unpack(memoryview(data)[cigar:cigar + operations * 4])
    return _blocks(start, [(word & 15, word >> 4) for word, in words])


def _correct_packed_pairs(data, paired, events, mates):
    for offset, end in paired.tolist():
        reference, start, name, flags, _, mate_reference, mate_start, _ = BAM_CORE.unpack_from(data, offset + 4)
        candidate = start <= mate_start < end and reference == mate_reference
        if not candidate and not mates:
            continue
        operations = flags & 0xFFFF
        name_length = name & 255
        cigar = offset + 36 + name_length
        key = data[offset + 36:cigar].rstrip(b"\0")
        if candidate and (start < mate_start or key not in mates):
            # Most single-operation mates only need the recorded alignment end.
            if operations == 1 and data[cigar] & 15 in (0, 7, 8):
                blocks = None
            else:
                blocks = _packed_blocks(data, cigar, operations, start)
            mates[key] = (start, end, operations, blocks)
        elif (mate := mates.pop(key, None)) is not None:
            mate_begin, mate_end, mate_ops, mate_blocks = mate
            if operations == mate_ops == 1:
                events[mate_end] += 1
                events[start] -= 1
            else:
                blocks = _packed_blocks(data, cigar, operations, start)
                if mate_blocks is None:
                    mate_blocks = ((mate_begin, mate_end),)
                for begin, end in _overlap(mate_blocks, blocks):
                    events[end] += 1
                    events[begin] -= 1


def _packed_contig_depth(path: Path, offset: int, first, length: int) -> np.ndarray | None:
    events = np.zeros(length + 1, dtype=np.int32)
    mates = {}
    if not first.flag & EXCLUDED_FLAGS:
        start = first.reference_start
        cigar = first.cigartuples or []
        blocks = _blocks(start, cigar)
        for begin, end in blocks:
            events[begin] += 1
            events[end] -= 1
        if (first.flag & 0x2 and not first.flag & 0x800 and first.reference_id == first.next_reference_id
                and first.reference_end is not None and start <= first.next_reference_start < first.reference_end):
            mates[first.query_name.encode()] = (start, first.reference_end, len(cigar), blocks)
    pending = b""
    for chunk in _bam_chunks(path, offset):
        data = pending + chunk
        stop, paired, finished = _compiled_coverage_cores(np.frombuffer(data, dtype=np.uint8),
                                                        first.reference_id, events)
        if stop < 0:
            return None
        _correct_packed_pairs(data, paired, events, mates)
        if finished:
            pending = b""
            break
        pending = data[stop:]
    if pending:
        return None
    np.cumsum(events, dtype=np.int32, out=events)
    return events


def _contig_depth(bam: AlignmentFile, chrom: str, length: int) -> np.ndarray | None:
    records = iter(bam.fetch(chrom))
    first = next(records, None)
    if first is None:
        return None
    if _compiled_coverage_cores is not None and bam.is_bam and bam.filename:
        path = Path(fsdecode(bam.filename))
        if _is_bgzf(path):
            if (packed := _packed_contig_depth(path, bam.tell(), first, length)) is not None:
                return packed

    events = np.zeros(length + 1, dtype=np.int32)
    mates = {}
    chain_records = chain((first,), records)
    for read_batch in iter(lambda: list(islice(chain_records, 20_000)), []):
        starts, ends = [], []
        for read in read_batch:
            flag = read.flag
            if flag & EXCLUDED_FLAGS:
                continue
            start = read.reference_start
            cigar = read.cigartuples or ()
            nops = len(cigar)
            continuous = nops == 1 and cigar[0][0] in (0, 7, 8)
            if continuous:
                stop = start + cigar[0][1]
                starts.append(start)
                ends.append(stop)
                blocks = None
            else:
                blocks = _blocks(start, cigar)
                for begin, end in blocks:
                    starts.append(begin)
                    ends.append(end)
            if flag & 0x2 and not flag & 0x800:
                reference_end = stop if continuous else read.reference_end
                mate_start = read.next_reference_start
                starts_pair = (start <= mate_start and reference_end is not None and reference_end > mate_start
                               and read.reference_id == read.next_reference_id)
                if not starts_pair and not mates:
                    continue
                name = read.query_name
                if starts_pair and (start < mate_start or name not in mates):
                    mates[name] = (reference_end, nops, [(start, stop)] if continuous else blocks)
                elif (mate := mates.pop(name, None)) is not None:
                    mate_end, mate_ops, mate_blocks = mate
                    if nops == mate_ops == 1:
                        starts.append(mate_end)
                        ends.append(start)
                    else:
                        for begin, end in _overlap(mate_blocks, [(start, stop)] if continuous else blocks):
                            starts.append(end)
                            ends.append(begin)
        if starts:
            np.add.at(events, np.asarray(starts, dtype=np.intp), 1)
            np.add.at(events, np.asarray(ends, dtype=np.intp), -1)
    np.cumsum(events, dtype=np.int32, out=events)
    return events


def _stage_contig_depth(bam_path: Path, chrom: str, length: int, destination: Path,
                        intervals: list[tuple[int, int, str]] | None):
    with AlignmentFile(str(bam_path), "rb", require_index=True) as bam:
        depth = _contig_depth(bam, chrom, length)
    with BGZFile(str(destination), "wb1") as bed:
        _per_base(bed, chrom, length, depth)
    return _contig_statistics(chrom, length, depth, intervals)


def _ordered_contigs(bam: AlignmentFile, bam_path: Path, work: Path, threads: int,
                     regions: dict[str, list[tuple[int, int, str]]] | None):
    contigs = list(zip(bam.references, bam.lengths, strict=True))
    counts = {item.contig: item.mapped for item in bam.get_index_statistics()} if threads > 1 else {}
    large = [(index, chrom, length) for index, (chrom, length) in enumerate(contigs)
             if counts.get(chrom, 0) >= PARALLEL_READ_MIN]
    workers = min(threads, len(large))
    if workers < 2:
        for chrom, length in contigs:
            yield chrom, length, None, _contig_depth(bam, chrom, length), None
        return

    if _compiled_bed_rows is not None:
        positions = np.empty(0, dtype=np.intp)
        _compiled_bed_rows(np.frombuffer(b"chr", dtype=np.uint8), positions, positions, np.empty(0, dtype=np.int32))
    if _compiled_coverage_cores is not None:
        _compiled_coverage_cores(np.frombuffer(b"", dtype=np.uint8), 0, np.zeros(1, dtype=np.int32))
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        pending = {}
        # Start the largest contigs first. Workers retain only statistics and the
        # path to the compressed fragment, so publication can stay in BAM order.
        for index, chrom, length in sorted(large, key=lambda item: counts[item[1]], reverse=True):
            path = work / f"depth-{index}.bed.gz"
            intervals = None if regions is None else regions.get(chrom, [])
            pending[chrom] = path, pool.submit(_stage_contig_depth, bam_path, chrom, length, path, intervals)

        for chrom, length in contigs:
            if chrom not in pending:
                yield chrom, length, None, _contig_depth(bam, chrom, length), None
                continue
            path, result = pending.pop(chrom)
            yield chrom, length, path, None, result.result()


def _accumulate_histogram(histogram: np.ndarray, depth: np.ndarray) -> None:
    if len(depth) == 0:
        return
    if depth.min() < 0 or depth.max() > DEPTH_LIMIT:
        depth = np.where(depth > DEPTH_LIMIT, DEPTH_LIMIT - 10, depth)
        depth = depth[depth >= 0]
    counts = np.bincount(depth)
    histogram[:len(counts)] += counts


class _DepthStats:
    def __init__(self):
        self.length = 0
        self.bases = 0
        self.minimum = None
        self.maximum = 0

    def update(self, depth: np.ndarray) -> None:
        if not len(depth):
            return
        self.length += len(depth)
        self.bases += int(depth.sum(dtype=np.int64))
        minimum = int(depth.min())
        self.minimum = minimum if self.minimum is None else min(self.minimum, minimum)
        self.maximum = max(self.maximum, int(depth.max()))

    def add(self, other: "_DepthStats") -> None:
        self.length += other.length
        self.bases += other.bases
        if other.minimum is not None:
            self.minimum = other.minimum if self.minimum is None else min(self.minimum, other.minimum)
        self.maximum = max(self.maximum, other.maximum)

    def write(self, target: TextIO, chrom: str) -> None:
        mean = self.bases / self.length if self.length else 0
        target.write(f"{chrom}\t{self.length}\t{self.bases}\t{mean:.2f}\t{self.minimum or 0}\t{self.maximum}\n")


def _distribution(target: TextIO, chrom: str, histogram: np.ndarray) -> None:
    levels = histogram.nonzero()[0]
    if not len(levels):
        return
    total = int(histogram.sum())
    cumulative = 0.0
    for level in range(int(levels[-1]), -1, -1):
        count = int(histogram[level])
        if count == 0 and level > 300:
            continue
        cumulative += count / total
        if cumulative >= 8e-5:
            target.write(f"{chrom}\t{level}\t{cumulative:.2f}\n")


def _write_decimal(data, cursor, number):
    if number < 0:
        data[cursor] = 45
        cursor += 1
        number = -number
    stop = cursor + 1
    remaining = number // 10
    while remaining:
        stop += 1
        remaining //= 10
    cursor = stop - 1
    while number >= 10:
        data[cursor] = 48 + number % 10
        cursor -= 1
        number //= 10
    data[cursor] = 48 + number
    return stop


if register_jitable is not None:
    _write_decimal = register_jitable(_write_decimal)


def _format_bed_rows(chrom, starts, stops, values):
    data = np.empty(len(starts) * (len(chrom) + 64), dtype=np.uint8)
    cursor = 0
    for i in range(len(starts)):
        for letter in chrom:
            data[cursor] = letter
            cursor += 1
        data[cursor] = 9
        cursor = _write_decimal(data, cursor + 1, int(starts[i]))
        data[cursor] = 9
        cursor = _write_decimal(data, cursor + 1, int(stops[i]))
        data[cursor] = 9
        cursor = _write_decimal(data, cursor + 1, int(values[i]))
        data[cursor] = 10
        cursor += 1
    return data[:cursor]


_compiled_bed_rows = njit(cache=True, nogil=True)(_format_bed_rows) if njit is not None else None


def _per_base(target: BinaryIO, chrom: str, length: int, depth: np.ndarray | None) -> None:
    if depth is None:
        target.write(f"{chrom}\t0\t{length}\t0\n".encode())
        return
    start = 0
    encoded = np.frombuffer(chrom.encode(), dtype=np.uint8)
    for first in range(1, length, ARRAY_CHUNK):
        stop = min(length, first + ARRAY_CHUNK)
        edges = np.flatnonzero(depth[first:stop] != depth[first - 1:stop - 1]) + first
        if len(edges) and _compiled_bed_rows is not None:
            starts = np.empty_like(edges)
            starts[0] = start
            starts[1:] = edges[:-1]
            values = depth[edges - 1]
            for offset in range(0, len(edges), 40_000):
                subset = slice(offset, offset + 40_000)
                target.write(_compiled_bed_rows(encoded, starts[subset], edges[subset], values[subset]).tobytes())
            start = int(edges[-1])
        elif len(edges):
            values = depth[edges - 1].tolist()
            ends = edges.tolist()
            starts = [start, *ends[:-1]]
            for offset in range(0, len(ends), 40_000):
                upper = offset + 40_000
                target.write("".join(f"{chrom}\t{a}\t{b}\t{d}\n" for a, b, d in
                                     zip(starts[offset:upper], ends[offset:upper], values[offset:upper])).encode())
            start = ends[-1]
    target.write(f"{chrom}\t{start}\t{length}\t{int(depth[start])}\n".encode())


def _target_depth(target: BinaryIO, chrom: str, intervals: list[tuple[int, int, str]], depth: np.ndarray | None,
                  histogram: np.ndarray, stats: _DepthStats) -> None:
    for start, end, name in intervals:
        mean = 0.0
        if depth is not None and end > start:
            values = depth[start:end]
            if len(values):
                # Match the order of the floating-point additions used to report target means.
                mean = np.add.accumulate(values / (end - start))[-1]
                stats.update(values)
                _accumulate_histogram(histogram, values)
        fields = f"{start}\t{end}\t{name}" if name else f"{start}\t{end}"
        target.write(f"{chrom}\t{fields}\t{mean:.2f}\n".encode())


def _contig_statistics(chrom: str, length: int, depth: np.ndarray | None,
                        intervals: list[tuple[int, int, str]] | None):
    stats, region_stats = _DepthStats(), _DepthStats()
    histogram, region_hist = None, None
    if depth is not None:
        histogram = np.zeros(DEPTH_LIMIT + 1, dtype=np.int64)
        for start in range(0, length, ARRAY_CHUNK):
            values = depth[start:min(length, start + ARRAY_CHUNK)]
            stats.update(values)
            _accumulate_histogram(histogram, values)
    target = BytesIO()
    if intervals is not None:
        if depth is not None:
            region_hist = np.zeros(DEPTH_LIMIT + 1, dtype=np.int64)
        _target_depth(target, chrom, intervals, depth, region_hist, region_stats)
    return depth is not None, stats, histogram, region_stats, region_hist, target.getvalue()


def _combine_bgzf(parts: list[Path], output: Path) -> None:
    with output.open("wb") as destination:
        for part in parts:
            remaining = part.stat().st_size - len(BGZF_EOF)
            if remaining < 0:
                raise OSError(f"Truncated coverage fragment: {part}")
            with part.open("rb") as source:
                while remaining:
                    chunk = source.read(min(remaining, 4 * 1024 * 1024))
                    if not chunk:
                        raise OSError(f"Truncated coverage fragment: {part}")
                    destination.write(chunk)
                    remaining -= len(chunk)
                if source.read() != BGZF_EOF:
                    raise OSError(f"Invalid coverage fragment terminator: {part}")
        destination.write(BGZF_EOF)


def write_coverage(bam_path: Path, prefix: Path, bed: Path | None = None, threads: int = 1) -> None:
    """Write depth summaries, cumulative distributions and indexed BED files."""
    regions = _bed_regions(bed) if bed is not None else None
    with TemporaryDirectory(prefix=".coverage-", dir=prefix.parent) as temporary:
        products = coverage_products(Path(temporary) / prefix.name, bed is not None)
        summary, global_dist, bases_bed, _, *targets = products
        total, total_region = _DepthStats(), _DepthStats()
        global_hist = np.zeros(DEPTH_LIMIT + 1, dtype=np.int64)
        region_hist = np.zeros_like(global_hist)
        parts = []
        with ExitStack() as stack:
            bam = stack.enter_context(AlignmentFile(str(bam_path), "rb", require_index=True, threads=threads))
            summary_out = stack.enter_context(summary.open("w"))
            global_out = stack.enter_context(global_dist.open("w"))
            per_base = None
            if targets:
                region_out = stack.enter_context(targets[0].open("w"))
                target_out = stack.enter_context(BGZFile(str(targets[1]), "wb"))
            summary_out.write("chrom\tlength\tbases\tmean\tmin\tmax\n")
            for chrom, length, part, depth, result in _ordered_contigs(bam, bam_path, Path(temporary), threads, regions):
                if part is not None:
                    if per_base is not None:
                        per_base.close()
                        per_base = None
                    parts.append(part)
                else:
                    if per_base is None:
                        local = Path(temporary) / f"serial-{len(parts)}.bed.gz"
                        parts.append(local)
                        per_base = stack.enter_context(BGZFile(str(local), "wb1"))
                    _per_base(per_base, chrom, length, depth)
                    intervals = None if regions is None else regions.get(chrom, [])
                    result = _contig_statistics(chrom, length, depth, intervals)
                covered, stats, contig_hist, region_stats, contig_region_hist, target_rows = result
                if covered:
                    total.add(stats)
                    stats.write(summary_out, chrom)
                    _distribution(global_out, chrom, contig_hist)
                    global_hist += contig_hist
                if targets:
                    target_out.write(target_rows)
                    if covered:
                        region_stats.write(summary_out, chrom + "_region")
                        total_region.add(region_stats)
                        _distribution(region_out, chrom, contig_region_hist)
                        region_hist += contig_region_hist
                del depth
            total.write(summary_out, "total")
            _distribution(global_out, "total", global_hist)
            if targets:
                total_region.write(summary_out, "total_region")
                _distribution(region_out, "total", region_hist)
        _combine_bgzf(parts, bases_bed)
        for bed_output in (bases_bed, *targets[1:2]):
            tabix_index(str(bed_output), preset="bed", csi=True, force=True)
        for source in products:
            source.replace(prefix.parent / source.name)
