"""Summarize flagged BAM records for the DNA QC report."""

from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
from ctypes import (CDLL, POINTER, byref, c_char_p, c_int, c_size_t, c_void_p, cast, create_string_buffer)
from ctypes.util import find_library
from functools import lru_cache
from pathlib import Path
import zlib

import numpy as np
import pysam

try:
    from numba import njit
    from numba.extending import register_jitable
except ImportError:
    njit = None
    register_jitable = None


_ROWS = (
    ("total", "in total (QC-passed reads + QC-failed reads)", None),
    ("primary", "primary", None),
    ("secondary", "secondary", None),
    ("supplementary", "supplementary", None),
    ("duplicate", "duplicates", None),
    ("primary_duplicate", "primary duplicates", None),
    ("mapped", "mapped", "total"),
    ("primary_mapped", "primary mapped", "primary"),
    ("paired", "paired in sequencing", None),
    ("read1", "read1", None),
    ("read2", "read2", None),
    ("proper", "properly paired", "paired"),
    ("both_mapped", "with itself and mate mapped", None),
    ("singleton", "singletons", "paired"),
    ("other_contig", "with mate mapped to a different chr", None),
    ("other_contig_hq", "with mate mapped to a different chr (mapQ>=5)", None),
)


def _classify(flag: int, different_contig: bool, high_quality: bool):
    yield "total"
    mapped = not flag & 4
    duplicate = bool(flag & 1024)
    if mapped:
        yield "mapped"
    if duplicate:
        yield "duplicate"
    if flag & 256:
        yield "secondary"
        return
    if flag & 2048:
        yield "supplementary"
        return
    yield "primary"
    if mapped:
        yield "primary_mapped"
    if duplicate:
        yield "primary_duplicate"
    if not flag & 1:
        return
    yield "paired"
    if flag & 64:
        yield "read1"
    if flag & 128:
        yield "read2"
    if mapped:
        if flag & 2:
            yield "proper"
        if flag & 8:
            yield "singleton"
        else:
            yield "both_mapped"
            if different_contig:
                yield "other_contig"
                if high_quality:
                    yield "other_contig_hq"


def _read_u32(data, index):
    return (int(data[index]) | int(data[index + 1]) << 8
            | int(data[index + 2]) << 16 | int(data[index + 3]) << 24)


if register_jitable is not None:
    _read_u32 = register_jitable(_read_u32)


def _count_bam_cores(data, counts):
    offset = 0
    while offset + 4 <= len(data):
        size = _read_u32(data, offset)
        if size < 32:
            return -1
        stop = offset + size + 4
        if stop > len(data):
            break
        # BAM's fixed core follows the four-byte block size.
        flag = int(data[offset + 18]) | int(data[offset + 19]) << 8
        other_contig = _read_u32(data, offset + 4) != _read_u32(data, offset + 24)
        high_mapq = data[offset + 13] >= 5
        counts[flag, 2 * int(other_contig) + int(high_mapq)] += 1
        offset = stop
    return offset


_compiled_bam_cores = njit(cache=True, nogil=True)(_count_bam_cores) if njit is not None else None


def _bgzf_batches(source: Path, compressed_offset: int):
    with source.open("rb") as stream:
        stream.seek(compressed_offset)
        pending = b""
        while chunk := stream.read(4 * 1024 * 1024):
            data = pending + chunk
            position = 0
            blocks = []
            while position + 18 <= len(data):
                if not data.startswith(b"\x1f\x8b\x08", position) or not data[position + 3] & 4:
                    raise OSError(f"Invalid BGZF header in {source}")
                size_start = position + 10
                xlen = data[size_start] + (data[size_start + 1] << 8)
                ext_end = position + 12 + xlen
                if ext_end > len(data):
                    break
                if xlen == 6 and data.startswith(b"BC\x02\x00", position + 12):
                    size = 1 + data[position + 16] + (data[position + 17] << 8)
                else:
                    cursor = position + 12
                    size = 0
                    while cursor + 4 <= ext_end:
                        length = data[cursor + 2] + (data[cursor + 3] << 8)
                        if length == 2 and data.startswith(b"BC", cursor) and cursor + 6 <= ext_end:
                            size = 1 + data[cursor + 4] + (data[cursor + 5] << 8)
                            break
                        cursor += 4 + length
                if size < xlen + 20:
                    raise OSError(f"Invalid BGZF block size in {source}")
                after = position + size
                if after > len(data):
                    break
                blocks.append((position, size))
                position = after
            if blocks:
                yield data, blocks
            pending = data[position:]
        if pending:
            raise OSError(f"Truncated BGZF block in {source}")


@lru_cache(maxsize=1)
def _libdeflate():
    if not (name := find_library("deflate")):
        return None
    try:
        library = CDLL(name)
        library.libdeflate_alloc_decompressor.argtypes = []
        library.libdeflate_alloc_decompressor.restype = c_void_p
        library.libdeflate_free_decompressor.argtypes = [c_void_p]
        library.libdeflate_free_decompressor.restype = None
        library.libdeflate_gzip_decompress.argtypes = [c_void_p, c_void_p, c_size_t, c_void_p, c_size_t,
                                                      POINTER(c_size_t)]
        library.libdeflate_gzip_decompress.restype = c_int
    except (OSError, AttributeError):
        return None
    return library


def _decode_bgzf_batch(data, blocks):
    library = _libdeflate()
    if library is None:
        parts = []
        content = memoryview(data)
        for start, size in blocks:
            decoder = zlib.decompressobj(wbits=31)
            part = decoder.decompress(content[start:start + size], 65_537)
            if len(part) > 65_536 or not decoder.eof:
                raise OSError("Invalid compressed BGZF block")
            parts.append(part)
        return b"".join(parts)
    decoder = library.libdeflate_alloc_decompressor()
    if not decoder:
        raise MemoryError("Could not allocate the BGZF decompressor")
    capacity = 65_536
    buffer = create_string_buffer(capacity * len(blocks))
    # Keep the owning bytes and its pointer alive while libdeflate reads each compressed block.
    compressed = c_char_p(data)
    address = cast(compressed, c_void_p).value
    output_length = c_size_t()
    offset = 0
    try:
        for start, size in blocks:
            status = library.libdeflate_gzip_decompress(
                decoder, address + start, size, byref(buffer, offset), capacity, byref(output_length),
            )
            if status:
                raise OSError("Invalid compressed BGZF block")
            offset += output_length.value
    finally:
        library.libdeflate_free_decompressor(decoder)
    return memoryview(buffer).cast("B")[:offset]


def _parallel_bam_chunks(source: Path, offset: int, threads: int):
    batches = _bgzf_batches(source, offset >> 16)
    remaining_header = offset & 0xFFFF
    with ThreadPoolExecutor(max_workers=threads) as pool:
        pending = deque()
        for data, blocks in batches:
            pending.append(pool.submit(_decode_bgzf_batch, data, blocks))
            if len(pending) >= threads:
                contents = pending.popleft().result()
                yield contents[remaining_header:]
                remaining_header = 0
        while pending:
            contents = pending.popleft().result()
            yield contents[remaining_header:]
            remaining_header = 0


def _bam_chunks(source: Path, offset: int):
    with pysam.BGZFile(str(source), "rb") as stream:
        stream.seek(offset)
        while chunk := stream.read(16 * 1024 * 1024):
            yield chunk


def _bam_patterns(source: Path, threads: int):
    with pysam.AlignmentFile(str(source), check_sq=False) as alignments:
        offset = alignments.tell()
    counts = np.zeros((1 << 16, 4), dtype=np.int64)
    chunks = _parallel_bam_chunks(source, offset, threads) if threads > 1 else _bam_chunks(source, offset)
    pending = b""
    for chunk in chunks:
        if pending:
            if len(pending) + len(chunk) < 4:
                pending += bytes(chunk)
                continue
            prefix = pending[:4]
            if len(prefix) < 4:
                prefix += bytes(chunk[:4 - len(prefix)])
            size = _read_u32(prefix, 0)
            if size < 32:
                raise ValueError(f"Invalid BAM record size in {source}")
            needed = size + 4 - len(pending)
            if len(chunk) < needed:
                pending += bytes(chunk)
                continue
            decoded = pending + bytes(chunk[:needed])
            _compiled_bam_cores(np.frombuffer(decoded, dtype=np.uint8), counts)
            chunk = memoryview(chunk)[needed:]
        stop = _compiled_bam_cores(np.frombuffer(chunk, dtype=np.uint8), counts)
        if stop < 0:
            raise ValueError(f"Invalid BAM record size in {source}")
        pending = bytes(chunk[stop:])
    if pending:
        raise ValueError(f"Truncated BAM record in {source}")
    return {(int(flag), bool(code & 2), bool(code & 1)): int(counts[flag, code])
            for flag, code in zip(*np.nonzero(counts), strict=True)}


def _is_bgzf(source: Path) -> bool:
    with source.open("rb") as stream:
        header = stream.read(4)
    return len(header) == 4 and header[:3] == b"\x1f\x8b\x08" and bool(header[3] & 4)


def write_flagstat(source: Path, destination: Path, threads: int = 1) -> None:
    """Write the default samtools-compatible text report without a command."""
    if _compiled_bam_cores is not None and source.suffix == ".bam" and _is_bgzf(source):
        patterns = _bam_patterns(source, threads)
    else:
        with pysam.AlignmentFile(str(source), check_sq=False, threads=threads) as alignments:
            patterns = Counter((read.flag, read.reference_id != read.next_reference_id, read.mapping_quality >= 5)
                               for read in alignments.fetch(until_eof=True))
    passed, failed = Counter(), Counter()
    for (flag, other_contig, high_quality), count in patterns.items():
        bucket = failed if flag & 512 else passed
        for label in _classify(flag, other_contig, high_quality):
            bucket[label] += count

    def percentage(count, total):
        return f"{100 * count / total:.2f}%" if total else "N/A"

    with destination.open("w") as report:
        for key, label, denominator in _ROWS:
            suffix = ""
            if denominator is not None:
                suffix = " (" + " : ".join(percentage(counts[key], counts[denominator])
                                            for counts in (passed, failed)) + ")"
            report.write(f"{passed[key]} + {failed[key]} {label}{suffix}\n")
