"""Sort BAM records by reference, position and strand with stable ties."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from gzip import open as gzip_open
from heapq import merge
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory

import numpy as np
import pysam

from .alignment_flagstat import _bam_chunks, _parallel_bam_chunks, _read_u32

try:
    from numba import njit
except ImportError:
    njit = None


_BGZF_EOF_BYTES = 28
_RAW_CHUNK = 16 * 1024 * 1024
_MAX_PART_BYTES = 128 * 1024 * 1024
# The duplicate, secondary and supplementary bits are in the high FLAG byte.
_DUPLICATE_BIT = int(pysam.FDUP) >> 8
_NON_PRIMARY_BITS = int(pysam.FSECONDARY | pysam.FSUPPLEMENTARY) >> 8


class UnorderedShardError(ValueError):
    pass


def _coordinate_records(source):
    previous = (-1, -1, False)
    for read in source.fetch(until_eof=True):
        key = read.reference_id & 0xFFFFFFFF, read.reference_start, read.is_reverse
        if key < previous:
            raise UnorderedShardError(f"BAM shard is not in coordinate and strand order: {source.filename!r}")
        previous = key
        yield key, read


def merge_coordinate_bams(sources: tuple[Path, ...], output: Path, threads: int) -> None:
    """Merge already-sorted shards while retaining shard order for ties."""
    if not sources:
        raise ValueError("Coordinate merging requires at least one input BAM")
    with ExitStack() as stack:
        opened = [stack.enter_context(pysam.AlignmentFile(str(path), "rb", check_sq=False)) for path in sources]
        first = opened[0]
        if any((source.references, source.lengths) != (first.references, first.lengths) for source in opened[1:]):
            raise ValueError("Coordinate-sorted BAM inputs must share the same reference dictionary")
        header = first.header.to_dict()
        header.setdefault("HD", {})["SO"] = "coordinate"
        header["HD"].pop("SS", None)
        target = stack.enter_context(pysam.AlignmentFile(str(output), "wb", header=header, threads=threads))
        for _, read in merge(*map(_coordinate_records, opened), key=lambda row: row[0]):
            target.write(read)


def _scan(data):
    offsets = np.empty(len(data) // 36 + 1, dtype=np.int64)
    keys = np.empty(len(offsets), dtype=np.uint64)
    cursor = count = 0
    while cursor + 4 <= len(data):
        size = _read_u32(data, cursor)
        if size < 32:
            raise ValueError("Invalid BAM alignment block size")
        stop = cursor + size + 4
        if stop > len(data):
            break
        tid = np.uint64(_read_u32(data, cursor + 4))
        position = np.uint64((_read_u32(data, cursor + 8) + 1) & 0xFFFFFFFF)
        reverse = np.uint64((int(data[cursor + 18]) >> 4) & 1)
        offsets[count] = cursor
        keys[count] = (tid << np.uint64(32)) | (position << np.uint64(1)) | reverse
        count += 1
        cursor = stop
    offsets[count] = cursor
    return offsets[:count + 1], keys[:count]


def _reorder(data, offsets, order):
    output = np.empty(offsets[-1], dtype=np.uint8)
    cursor = 0
    for index in order:
        lo, hi = offsets[index], offsets[index + 1]
        output[cursor:cursor + hi - lo] = data[lo:hi]
        cursor += hi - lo
    return output


if njit is not None:
    _scan = njit(cache=True, nogil=True)(_scan)
    _reorder = njit(cache=True, nogil=True)(_reorder)


def _boundaries(lengths):
    spacing = max(1, sum(lengths) // 96)
    total = 0
    next_cut = spacing
    for tid, length in enumerate(lengths):
        while next_cut < total + length:
            yield (tid << 32) | ((next_cut - total + 1) << 1)
            next_cut += spacing
        total += length
    yield 0xFFFFFFFF << 32


def _partition(chunks, boundaries, outputs, duplicate_flags=None):
    pending = b""
    sizes = np.zeros(len(outputs), dtype=np.int64)
    record_index = 0
    for chunk in chunks:
        data = np.frombuffer(pending + bytes(chunk) if pending else chunk, dtype=np.uint8)
        offsets, keys = _scan(data)
        pending = bytes(data[offsets[-1]:])
        if not len(keys):
            continue
        if duplicate_flags is not None:
            end = record_index + len(keys)
            if end > len(duplicate_flags):
                raise ValueError("BAM contains more records than its duplicate mask")
            data = data.copy()
            # Byte 19 is the high byte of the 16-bit flag in the BAM record core.
            flag_offsets = offsets[:-1] + 19
            flags = data[flag_offsets]
            primary = (flags & _NON_PRIMARY_BITS) == 0
            flags[primary] = ((flags[primary] & (0xFF ^ _DUPLICATE_BIT))
                              | (duplicate_flags[record_index:end][primary] * _DUPLICATE_BIT))
            data[flag_offsets] = flags
            record_index = end
        bins = np.searchsorted(boundaries, keys, side="right")
        order = np.argsort(bins, kind="stable")
        bin_sizes = np.bincount(bins, weights=np.diff(offsets), minlength=len(outputs)).astype(np.int64)
        sizes += bin_sizes
        packed = memoryview(_reorder(data, offsets, order))
        cursor = 0
        for index in np.flatnonzero(bin_sizes):
            end = cursor + bin_sizes[index]
            outputs[index].write(packed[cursor:end])
            cursor = end
    if pending:
        raise ValueError("Truncated BAM alignment block")
    if duplicate_flags is not None and record_index != len(duplicate_flags):
        raise ValueError("BAM contains fewer records than its duplicate mask")
    return sizes


def _open_spill(path, mode):
    if path.suffix == ".gz":
        return gzip_open(path, mode, compresslevel=1)
    return path.open(mode)


def _sort_part(path, size, output, lo, hi):
    with _open_spill(path, "rb") as origin:
        if size <= _MAX_PART_BYTES:
            data = np.frombuffer(origin.read(), dtype=np.uint8)
            offsets, keys = _scan(data)
            output.write(_reorder(data, offsets, np.argsort(keys, kind="stable")).tobytes())
        elif hi - lo == 1:
            copyfileobj(origin, output, _RAW_CHUNK)
        else:
            # Very deep loci may concentrate more reads than fit in an in-memory partition.
            step = (hi - lo + 7) // 8
            cuts = list(range(lo, hi, step)) + [hi]
            subparts = [path.with_name(f"{path.stem}-{i}{path.suffix}") for i in range(len(cuts) - 1)]
            with ExitStack() as stack:
                streams = [stack.enter_context(_open_spill(part, "wb")) for part in subparts]
                sizes = _partition(iter(lambda: origin.read(_RAW_CHUNK), b""),
                                   np.array(cuts[1:-1], dtype=np.uint64), streams)
    path.unlink()
    if size > _MAX_PART_BYTES and hi - lo > 1:
        for i, (subpart, subsize) in enumerate(zip(subparts, sizes, strict=True)):
            if subsize:
                _sort_part(subpart, subsize, output, cuts[i], cuts[i + 1])
            else:
                subpart.unlink()


def sort_coordinate_bam(sources: tuple[Path, ...], output: Path, work: Path, threads: int,
                        *, compression: int = 1, compressed_spill: bool = False,
                        duplicate_mask: bytearray | None = None) -> None:
    """Sort the concatenated records, keeping earlier input records first at ties."""
    offsets = []
    if not sources:
        raise ValueError("Coordinate sorting requires an input BAM")
    if duplicate_mask is not None and len(sources) != 1:
        raise ValueError("A duplicate mask requires a single input BAM")
    duplicate_flags = None if duplicate_mask is None else np.frombuffer(duplicate_mask, dtype=np.uint8)
    for i, source in enumerate(sources):
        with pysam.AlignmentFile(str(source), "rb", check_sq=False) as stream:
            offsets.append(stream.tell())
            references = tuple(zip(stream.references, stream.lengths, strict=True))
            if not i:
                dictionary, header = references, stream.header.to_dict()
            elif references != dictionary:
                raise ValueError("Coordinate-sorted BAM inputs must share the same reference dictionary")
    fields = header.setdefault("HD", {})
    fields["SO"] = "coordinate"
    fields.pop("SS", None)
    bounds = [0, *_boundaries(tuple(length for _, length in dictionary)), 1 << 64]
    cuts = np.array(bounds[1:-1], dtype=np.uint64)
    with TemporaryDirectory(prefix="coordinate-order-", dir=work) as temp:
        scratch = Path(temp)
        suffix = ".gz" if compressed_spill else ".raw"
        parts = [scratch / f"bin-{i}{suffix}" for i in range(len(bounds) - 1)]
        sizes = np.zeros(len(parts), dtype=np.int64)
        with ExitStack() as stack:
            streams = [stack.enter_context(_open_spill(part, "wb")) for part in parts]
            for source, offset in zip(sources, offsets, strict=True):
                chunks = (_parallel_bam_chunks(source, offset, threads) if threads > 1
                          else _bam_chunks(source, offset))
                sizes += _partition(chunks, cuts, streams, duplicate_flags)
        staged_header = scratch / "header.bam"
        with pysam.AlignmentFile(str(staged_header), "wb", header=header):
            pass

        def sort_fragment(i):
            path = parts[i]
            if not sizes[i]:
                return None
            fragment = path.with_suffix(".bgzf")
            with pysam.BGZFile(str(fragment), f"wb{compression}") as stream:
                _sort_part(path, sizes[i], stream, bounds[i], bounds[i + 1])
            return fragment

        with (TemporaryDirectory(prefix=".coordinate-", dir=output.parent) as staging,
              ThreadPoolExecutor(max_workers=threads) as pool):
            staged = Path(staging) / output.name
            first = staged_header.read_bytes()
            with staged.open("wb") as target:
                target.write(first[:-_BGZF_EOF_BYTES])
                for fragment in pool.map(sort_fragment, range(len(parts))):
                    if fragment is None:
                        continue
                    with fragment.open("rb") as source:
                        remaining = fragment.stat().st_size - _BGZF_EOF_BYTES
                        while remaining:
                            data = source.read(min(remaining, _RAW_CHUNK))
                            if not data:
                                raise OSError(f"Truncated sorted BAM fragment {fragment}")
                            target.write(data)
                            remaining -= len(data)
                    fragment.unlink()
                target.write(first[-_BGZF_EOF_BYTES:])
            staged.replace(output)
