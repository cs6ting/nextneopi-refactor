"""Sort BAM records by reference, position and strand with stable ties."""

from array import array
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from gzip import open as gzip_open
from heapq import merge
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Condition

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


def _scan(data, strand_tiebreak=True):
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
        reverse = np.uint64((int(data[cursor + 18]) >> 4) & 1 if strand_tiebreak else 0)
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


def _boundaries(lengths, partitions=96):
    spacing = max(1, sum(lengths) // partitions)
    total = 0
    next_cut = spacing
    for tid, length in enumerate(lengths):
        while next_cut < total + length:
            yield (tid << 32) | ((next_cut - total + 1) << 1)
            next_cut += spacing
        total += length
    yield 0xFFFFFFFF << 32


# Parameters.cpp:611,909 and OutSJ.h (27 bytes per collapsed junction).
_STAR_BUFFER_SIZE = (150_000_000 - 1_000_000 * 27) // 4 * 2


def _star_bin_count(threads):
    return max(50, 3 * min(6, threads))


def _star_cuts(starts, bins):
    starts.sort()
    stride = len(starts) // (bins - 1)
    # Repeated starts are legal. searchsorted(side="right") picks the
    # last equal boundary just like serviceFuns.cpp binarySearch1a.
    return [int(starts[stride * i]) for i in range(1, bins - 1)]


class StarSortSample:
    """One mapper's first coordinate buffer, shared across its BAM shards.

    Only the decision and ordered cuts are shared with the other mappers.
    The first mapper to overflow or reach EOF publishes under the same lock.
    """

    @staticmethod
    def shared(context, threads):
        # The first two entries hold the published and EOF flags. The
        # remaining entries hold the inner boundaries of the mapped bins.
        return context.Array("Q", _star_bin_count(threads))

    def __init__(self, state, *, buffer_size=_STAR_BUFFER_SIZE):
        self.state = state
        bins = len(state)
        self.remaining = (buffer_size // bins) * (bins - 1)
        self.starts = array("Q")

    def wrap(self, stream):
        if self.state[0]:
            self.starts = None
            return stream
        return _SamplingBam(stream, self)

    def observe(self, row, size):
        if self.starts is None or row.reference_id < 0:
            return
        # The BAM writer returns the uncompressed record size, including
        # block_size. STAR appends a uint64 input ordinal before buffering.
        if size + 8 > self.remaining:
            self.publish()
            return
        self.remaining -= size + 8
        self.starts.append((row.reference_id << 32) | ((row.reference_start + 1) << 1))

    def publish(self, *, eof=False):
        with self.state.get_lock():
            state = self.state.get_obj()
            if eof:
                state[1] = 1
            if self.starts and not state[0]:
                starts = np.frombuffer(self.starts, dtype=np.uint64)
                state[2:] = _star_cuts(starts, len(state))
                state[0] = 1
            self.starts = None

    def batch_finished(self):
        # A mapper with no reads may have dequeued the EOF marker while the
        # other mappers were busy. They flush as soon as they finish.
        if self.state[1]:
            self.publish()


class _SamplingBam:
    """Observe a successful BAM write without serializing the record twice."""

    def __init__(self, stream, sample):
        self.stream = stream
        self.header = stream.header
        self.sample = sample

    def write(self, row):
        size = self.stream.write(row)
        self.sample.observe(row, size)
        return size


def _star_partitions(shards, threads, *, buffer_size=_STAR_BUFFER_SIZE, sample=None):
    """Choose STAR's coordinate cuts, then replay sampled chunks exactly once.

    Parallel mapping supplies the first mapper's cuts. A single mapper's
    initial buffer is exactly the ordered prefix of the mapped records.
    Keep shard boundaries so a broken last record cannot consume the next BAM.
    """
    bins = _star_bin_count(threads)
    if sample is not None and sample[0]:
        if len(sample) != bins:
            raise ValueError("Inconsistent STAR coordinate sample size")
        return [0, *sample[2:], 0xFFFFFFFF << 32, 1 << 64], shards
    remaining = (buffer_size // bins) * (bins - 1)
    shards = iter(shards)
    samples, replay = [], []
    for shard in shards:
        shard = iter(shard)
        prefix = []
        pending = b""
        for chunk in shard:
            # The decompressors may expose a slice of a much larger buffer.
            prefix.append(bytes(chunk))
            data = np.frombuffer(pending + prefix[-1], dtype=np.uint8)
            offsets, keys = _scan(data, False)
            pending = bytes(data[offsets[-1]:])
            # BAMoutput::coordOneAlign appends a uint64 read ID to each record.
            sizes = offsets[1:] + 8 * np.arange(1, len(offsets), dtype=np.int64)
            count = int(np.searchsorted(sizes, remaining, side="right"))
            if count:
                samples.append(keys[:count].copy())
                remaining -= int(sizes[count - 1])
            if count < len(keys) or not remaining:
                remaining = 0
                break
        replay.append(chain(prefix, shard))
        if not remaining:
            break
        if pending:
            raise ValueError("Truncated BAM alignment block in STAR sample")
    boundaries = _star_cuts(np.concatenate(samples), bins) if samples else []
    return [0, *boundaries, 0xFFFFFFFF << 32, 1 << 64], chain(replay, shards)


def _partition(chunks, boundaries, outputs, duplicate_flags=None, *, strand_tiebreak=True, counts=None):
    pending = b""
    sizes = np.zeros(len(outputs), dtype=np.int64)
    record_index = 0
    for chunk in chunks:
        data = np.frombuffer(pending + bytes(chunk) if pending else chunk, dtype=np.uint8)
        offsets, keys = _scan(data, strand_tiebreak)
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
        if counts is not None:
            counts += np.bincount(bins, minlength=len(outputs))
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


def _sort_data(data, size, path, output, strand_tiebreak):
    if len(data) != size:
        raise OSError(f"Incorrect size of BAM partition {path}: expected {size} bytes, got {len(data)}")
    offsets, keys = _scan(data, strand_tiebreak)
    if offsets[-1] != size:
        raise ValueError(f"Truncated BAM partition {path}")
    output.write(_reorder(data, offsets, np.argsort(keys, kind="stable")).tobytes())


def _sort_part(path, size, output, lo, hi, strand_tiebreak):
    # BAMbinSortByCoordinate.cpp checks the total even if a whole record
    # disappeared and the remaining records still parse successfully.
    def require_size(actual):
        if actual != size:
            raise OSError(f"Incorrect size of BAM partition {path}: expected {size} bytes, got {actual}")

    with _open_spill(path, "rb") as origin:
        if size <= _MAX_PART_BYTES:
            data = np.frombuffer(origin.read(), dtype=np.uint8)
            _sort_data(data, size, path, output, strand_tiebreak)
        elif hi - lo == 1:
            written = 0
            while chunk := origin.read(_RAW_CHUNK):
                output.write(chunk)
                written += len(chunk)
            require_size(written)
        else:
            # Very deep loci may concentrate more reads than fit in an in-memory partition.
            step = (hi - lo + 7) // 8
            cuts = list(range(lo, hi, step)) + [hi]
            subparts = [path.with_name(f"{path.stem}-{i}{path.suffix}") for i in range(len(cuts) - 1)]
            with ExitStack() as stack:
                streams = [stack.enter_context(_open_spill(part, "wb")) for part in subparts]
                sizes = _partition(iter(lambda: origin.read(_RAW_CHUNK), b""),
                                   np.array(cuts[1:-1], dtype=np.uint64), streams, strand_tiebreak=strand_tiebreak)
                require_size(int(sizes.sum()))
    path.unlink()
    if size > _MAX_PART_BYTES and hi - lo > 1:
        for i, (subpart, subsize) in enumerate(zip(subparts, sizes, strict=True)):
            if subsize:
                _sort_part(subpart, subsize, output, cuts[i], cuts[i + 1], strand_tiebreak)
            else:
                subpart.unlink()


def sort_coordinate_bam(sources: tuple[Path, ...], output: Path, work: Path, threads: int,
                        *, compression: int = 1, compressed_spill: bool = False,
                        duplicate_mask: bytearray | None = None, strand_tiebreak: bool = True,
                        star_sort_ram: int | None = None, star_sample=None, packed_bytes: int = 0) -> None:
    """Sort the concatenated records, optionally using strand before input order at ties."""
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
    shards = (_parallel_bam_chunks(source, offset, threads) if threads > 1 else _bam_chunks(source, offset)
              for source, offset in zip(sources, offsets, strict=True))
    packed = None
    if packed_bytes and duplicate_mask is not None and compressed_spill and threads > 1:
        from .packed_spill import PackedSpill, codec
        packed = codec()
    star_expression = star_sort_ram is not None
    if star_expression:
        if strand_tiebreak or duplicate_mask is not None:
            raise ValueError("STAR expression sorting requires unmodified records and input-order ties")
        bounds, shards = _star_partitions(shards, threads, sample=star_sample)
    else:
        # More bins keep most DNA partitions below the in-memory sort threshold.
        # Tiny inputs retain the existing bin count to avoid empty-fragment overhead.
        n = max(96, min(1536, sources[0].stat().st_size // (6 << 20))) if packed else 96
        bounds = [0, *_boundaries(tuple(length for _, length in dictionary), n), 1 << 64]
    cuts = np.array(bounds[1:-1], dtype=np.uint64)
    with TemporaryDirectory(prefix="coordinate-order-", dir=work) as temp, ExitStack() as resources:
        scratch = Path(temp)
        suffix = ".gz" if compressed_spill and not packed else ".raw"
        parts = [scratch / f"bin-{i}{suffix}" for i in range(len(bounds) - 1)]
        sizes = np.zeros(len(parts), dtype=np.int64)
        counts = np.zeros_like(sizes) if star_expression else None
        with ExitStack() as stack:
            if packed:
                store = PackedSpill(resources, scratch, packed, len(parts), min(threads, 4), packed_bytes)
                streams = store.buckets
            else:
                streams = [stack.enter_context(_open_spill(part, "wb")) for part in parts]
            for chunks in shards:
                sizes += _partition(chunks, cuts, streams, duplicate_flags, strand_tiebreak=strand_tiebreak,
                                    counts=counts)
            if packed:
                store.finish()
        if packed:
            print(f"Packed DNA partitions: {len(parts)}, {sum(sizes)} bytes, "
                  f"{packed_bytes-store.capacity} bytes cached, {store.file.tell()} bytes spilled", flush=True)
        if star_expression:
            # Include the uint64 input ordinal and three uint64 sort keys as
            # in STAR.cpp:394-403, even though our stable sort omits the ordinal.
            estimates = sizes + 32 * counts
            estimates[-1] = 0
            largest = int(estimates.max())
            if largest > star_sort_ram:
                raise MemoryError(f"STAR BAM sorting requires {largest} bytes, limit is {star_sort_ram}")
            available = Condition()
            reserved = 0
        staged_header = scratch / "header.bam"
        with pysam.AlignmentFile(str(staged_header), "wb", header=header):
            pass

        def sort_fragment(i):
            nonlocal reserved
            path = parts[i]
            if not sizes[i]:
                return None
            fragment = path.with_suffix(".bgzf")
            if star_expression:
                needed = int(estimates[i])
                with available:
                    # If a bucket exactly fills the limit, run it alone.
                    # Waiting for strict inequality here would deadlock.
                    available.wait_for(lambda: reserved == 0 or reserved + needed < star_sort_ram)
                    reserved += needed
            try:
                with pysam.BGZFile(str(fragment), f"wb{compression}") as stream:
                    if packed and sizes[i] <= _MAX_PART_BYTES:
                        data = np.frombuffer(b"".join(store.unpack(i)), dtype=np.uint8)
                        _sort_data(data, sizes[i], path, stream, strand_tiebreak)
                    else:
                        if packed:
                            # Preserve the recursive spill path for very deep partitions.
                            with path.open("wb") as handle:
                                handle.writelines(store.unpack(i))
                        _sort_part(path, sizes[i], stream, bounds[i], bounds[i + 1], strand_tiebreak)
            finally:
                if star_expression:
                    with available:
                        reserved -= needed
                        available.notify_all()
            return fragment

        sort_threads = min(threads, 6) if star_expression else threads
        with (TemporaryDirectory(prefix=".coordinate-", dir=output.parent) as staging,
              ThreadPoolExecutor(max_workers=sort_threads) as pool):
            staged = Path(staging) / output.name
            first = staged_header.read_bytes()
            with staged.open("wb") as target:
                target.write(first[:-_BGZF_EOF_BYTES])
                order = range(len(parts))
                jobs = {i: pool.submit(sort_fragment, i) for i in (reversed(order) if star_expression else order)}
                for i in order:
                    fragment = jobs[i].result()
                    if fragment is None:
                        continue
                    with fragment.open("rb") as source:
                        remaining = fragment.stat().st_size - _BGZF_EOF_BYTES
                        if remaining <= 0:
                            raise OSError(f"Empty or truncated sorted BAM fragment {fragment}")
                        while remaining:
                            data = source.read(min(remaining, _RAW_CHUNK))
                            if not data:
                                raise OSError(f"Truncated sorted BAM fragment {fragment}")
                            target.write(data)
                            remaining -= len(data)
                    fragment.unlink()
                target.write(first[-_BGZF_EOF_BYTES:])
            staged.replace(output)
