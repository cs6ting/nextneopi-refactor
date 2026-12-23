"""Build and call the in-repository batch BWA seed kernel."""

from array import array
from dataclasses import replace
from ctypes import CDLL, POINTER, Structure, c_bool, c_char_p, c_double, c_int32, c_int64, c_uint32, c_size_t, c_uint64, c_void_p, sizeof
from hashlib import sha256
from os import environ
from pathlib import Path
from platform import machine, system
from shutil import which
from struct import Struct
from subprocess import CalledProcessError, run
from sys import byteorder
from tempfile import TemporaryDirectory
import warnings

import numpy as np

from .bwa_chaining import _QUERY_CODES, chains_from_ordered_rows
from .bwa_extension import LocalMatch, local_match
from .bwa_pairing import PairDecision, summarize_end
from .bwa_primary import RankedRegion, Region
from .bwa_regions import REGION_RECORD, ChainRegion, encode_regions, read_regions, reduce_regions


SEED_ENGINES = ("auto", "python", "rust")
MAX_RUST_READ_LENGTH = 1024
_REDUCED = 1
_MERGE_SPLITS = 2
_PACKED_HEADER = Struct("<QQQ")
_RESCUE_INPUT = Struct("<iiqqii")
_PAIR_SUMMARY = Struct("<qqqq")
_SOURCE = Path(__file__).with_name("bwa_seed_stage.rs")
_KERNEL_SOURCES = tuple(_SOURCE.with_name(name) for name in (
    "bwa_seed_stage.rs", "bwa_mate_sw.rs", "bwa_pair_stage.rs", "bwa_region_stage.rs",
))


def _popcnt_available(target: str, architecture: str) -> bool:
    if target != "Linux" or architecture != "x86_64":
        return False
    try:
        cpuinfo = Path("/proc/cpuinfo").read_text()
    except OSError:
        return False
    features = []
    for line in cpuinfo.splitlines():
        name, _, flags = line.partition(":")
        if name.strip() == "flags":
            features.append("popcnt" in flags.split())
    return bool(features) and all(features)


def prepare_rust_library(temporary: Path, engine: str) -> Path | None:
    """Return an atomically built library, or use the existing Python path in auto mode."""
    if engine not in SEED_ENGINES:
        raise ValueError(f"Unknown BWA seed engine: {engine}")
    if engine == "python":
        return None
    target = system()
    if byteorder != "little" or sizeof(c_size_t) != 8 or target not in {"Linux", "Darwin"}:
        if engine == "rust":
            raise ValueError("Rust BWA seeding requires a little-endian, 64-bit packed index on Linux or macOS")
        return None
    compiler = which(environ.get("RUSTC", "rustc"))
    digest = sha256()
    for source in _KERNEL_SOURCES:
        digest.update(source.read_bytes())
    identity = digest.hexdigest()[:16]
    extension = "dylib" if target == "Darwin" else "so"
    architecture = machine()
    popcnt = _popcnt_available(target, architecture)
    variant = "-popcnt" if popcnt else ""
    output = temporary.resolve() / f"bwa-seeds-{target}-{architecture}-{identity}{variant}.{extension}"
    if output.is_file():
        return output
    if compiler is None:
        if engine == "rust":
            raise RuntimeError("Cannot build the BWA seed kernel. Put rustc on PATH or set RUSTC.")
        return None
    try:
        with TemporaryDirectory(prefix="bwa-rust-build-", dir=output.parent) as directory:
            staged = Path(directory) / output.name
            target_options = ["-C", "target-feature=+popcnt"] if popcnt else []
            run([compiler, "--edition=2021", "--crate-name", "nextneopi_bwa_seeds", "--crate-type=cdylib", "-O",
                 *target_options, str(_SOURCE), "-o", str(staged)], check=True, capture_output=True, text=True)
            staged.replace(output)
    except (OSError, CalledProcessError) as error:
        detail = getattr(error, "stderr", None) or str(error)
        if engine == "rust":
            raise RuntimeError(f"Cannot build the BWA Rust seed kernel: {detail.strip()}") from error
        warnings.warn(f"BWA Rust seed build failed. Using Python seeds. {detail.strip()}", RuntimeWarning, stacklevel=2)
        return None
    return output


class _InsertModel(Structure):
    _fields_ = [("lower", c_int64), ("upper", c_int64), ("mean", c_double), ("deviation", c_double), ("usable", c_int64)]


class RustPairing:
    def __init__(self, function, length, models, record_size, primary=None):
        self._primary = primary
        self._decide = function
        self._length = length
        self._models = (_InsertModel * 4)(*(_InsertModel(model.lower, model.upper, model.mean, model.deviation, model.usable)
                                             for model in models))
        self._record_size = record_size
        self._output = (c_int64 * 46)()

    def primary_pairs(self, encoded, start):
        """Batch the ordinary paired path without constructing per-hit Python rankings."""
        if self._primary is None or not encoded or len(encoded) > 4096:
            return None
        ends = [data for pair in encoded for data in pair]
        sizes = array("I", map(len, ends))
        if sizes.itemsize != 4:
            return None
        data = b"".join(ends)
        out = (c_int32 * (7 * len(encoded)))()
        if not self._primary(data, len(data), sizes.buffer_info()[0], len(encoded),
                             self._length, start, self._models, out):
            return None
        return Struct("<7i").iter_unpack(out)

    def decide(self, first: bytes, second: bytes, pair_number: int) -> PairDecision | None:
        counts = len(first) // self._record_size, len(second) // self._record_size
        required = 6 + 5 * sum(counts)
        if required > len(self._output):
            self._output = (c_int64 * required)()
        if not self._decide(first, len(first), second, len(second), self._length, pair_number,
                            self._models, self._output):
            return None
        left, right, first_mapq, second_mapq, proper, single = self._output[:6]
        rankings = []
        start = 6
        for count in counts:
            end = []
            for _ in range(count):
                index, parent, suboptimal, close, mapq = self._output[start:start + 5]
                parent = None if parent < 0 else parent
                end.append(RankedRegion(index, parent, suboptimal, close, mapq, parent))
                start += 5
            rankings.append(end)
        return PairDecision((None if left < 0 else left, None if right < 0 else right), (first_mapq, second_mapq),
                            bool(proper), bool(single), tuple(rankings))


class RustSeedSearch:
    def __init__(self, index, library: Path):
        self.index = index
        self.library = CDLL(str(library))
        self.library.seed_batch.argtypes = [
            c_void_p, c_size_t, c_void_p, c_size_t, c_void_p, c_size_t, c_size_t, c_size_t, c_size_t,
            c_void_p, c_void_p, c_void_p, c_size_t, c_void_p, c_size_t, c_void_p, c_size_t,
        ]
        self.library.seed_batch.restype = c_void_p
        for function, result_type in ((self.library.seed_batch_len, c_size_t),
                                      (self.library.seed_batch_data, POINTER(c_uint64)),
                                      (self.library.seed_batch_free, None)):
            function.argtypes = [c_void_p]
            function.restype = result_type
        self._mate_match = getattr(self.library, "mate_local_match", None)
        if self._mate_match is not None:
            self._mate_match.argtypes = [c_char_p, c_size_t, c_char_p, c_size_t, c_int32, POINTER(c_int32)]
            self._mate_match.restype = c_int32
        self._rescue_indices = getattr(self.library, "rescue_indices", None)
        if self._rescue_indices is not None:
            self._rescue_indices.argtypes = [c_char_p, c_size_t, POINTER(c_uint32), c_size_t]
            self._rescue_indices.restype = c_size_t
        self._primary = getattr(self.library, "primary_pairs", None)
        if self._primary is not None:
            self._primary.argtypes = [c_char_p, c_size_t, c_void_p, c_size_t, c_int64, c_uint64,
                                      POINTER(_InsertModel), POINTER(c_int32)]
            self._primary.restype = c_int32
        self._pair_decision = self.library.pair_decision
        self._pair_decision.argtypes = [c_char_p, c_size_t, c_char_p, c_size_t, c_int64, c_uint64,
                                       POINTER(_InsertModel), POINTER(c_int64)]
        self._pair_decision.restype = c_int32
        self._extend_regions = self.library.extend_region_batch
        self._extend_regions.argtypes = [c_void_p, c_void_p, c_size_t, c_void_p, c_size_t, c_void_p, c_size_t,
                                         c_int64, c_void_p, c_void_p, c_size_t, c_bool]
        self._extend_regions.restype = c_void_p
        self._alternate = (None if index is None else
                           np.asarray([name in index.alt_contigs for name in index.names], dtype=np.uint8))

    def reduce_rescued(self, regions):
        """Preserve rescue ordering and normalize component counts exactly once."""
        if self._rescue_indices is None:
            return reduce_regions(regions)
        pack = _RESCUE_INPUT.pack
        raw = b"".join(pack(item.region.query_start, item.region.query_end, item.region.reference_start,
                            item.region.reference_end, item.region.score, item.contig) for item in regions)
        indices = (c_uint32 * len(regions))()
        count = self._rescue_indices(raw, len(raw), indices, len(regions))
        if count == 0:
            return reduce_regions(regions)
        selected = (regions[i] for i in indices[:count])
        return [item if item.components == 1 else replace(item, components=1) for item in selected]

    def pairing(self, length, models, record_size) -> RustPairing:
        return RustPairing(self._pair_decision, length, models, record_size, self._primary)

    def mate_match(self, query: str, target: str, *, minimum: int) -> LocalMatch | None:
        """Use 16 byte lanes for supported reads and preserve the long-read path."""
        if self._mate_match is None or not 0 < len(query) < 250 or not 0 < minimum < 250:
            return local_match(query, target, minimum=minimum)
        query_bytes = query.upper().encode("ascii", "replace")
        target_bytes = target.upper().encode("ascii", "replace")
        result = (c_int32 * 6)()
        status = self._mate_match(query_bytes, len(query_bytes), target_bytes, len(target_bytes), minimum, result)
        if status < 0:
            return local_match(query, target, minimum=minimum)
        return LocalMatch(*result) if status else None

    def chains(self, sequences):
        """Return one chain list per short query and request existing seeding for longer reads."""
        for query, rows, repeated, _, _ in self._seed_rows(sequences):
            if rows is None:
                yield [] if len(query) < 19 else None
            else:
                yield chains_from_ordered_rows(self.index, len(query), repeated, rows)

    def regions(self, sequences):
        """Keep seed and extension rows packed until final regions are available."""
        for query, rows, repeated, state, _ in self._seed_rows(sequences, extend=True):
            yield self._materialize_regions(query, rows, repeated, state)

    def encoded_regions(self, sequences):
        """Return the native worker buffer directly, materializing split candidates as needed."""
        packed = all(query.isascii() for query in sequences)
        for query, rows, repeated, state, summary in self._seed_rows(sequences, extend=True, packed=packed):
            if summary is not None:
                yield rows, summary
            else:
                regions = self._materialize_regions(query, rows, repeated, state)
                yield encode_regions(regions), summarize_end(regions)

    def _materialize_regions(self, query, rows, repeated, state):
        index = self.index
        if rows is None:
            return [] if len(query) < 19 else read_regions(index, query)
        if not len(rows):
            return []
        fraction = float(np.float32(repeated / len(query)))
        regions = [ChainRegion(Region(q0, q1, r0, r1, score, repetitive_fraction=fraction),
                               rid, true, band, seed, coverage, components=int(state == _REDUCED),
                               alternate=bool(self._alternate[rid]))
                   for q0, q1, r0, r1, score, rid, true, band, seed, coverage in rows.tolist()]
        return reduce_regions(regions, index=index, query=query.upper()) if state == _MERGE_SPLITS else regions

    def _seed_rows(self, sequences, *, extend=False, packed=False):
        index = self.index
        short = [query for query in sequences if 19 <= len(query) <= MAX_RUST_READ_LENGTH]
        if not short:
            for query in sequences:
                yield query, None, 0, 0, None
            return
        # Each non-ASCII character still occupies one replacement byte. Keep
        # per-read encoding for Unicode because uppercasing can expand it.
        if packed:
            encoded = short
            payload = "".join(short).upper().encode("ascii").translate(_QUERY_CODES)
        else:
            encoded = [query.upper().encode("ascii", errors="replace").translate(_QUERY_CODES) for query in short]
            payload = b"".join(encoded)
        ends = np.empty(len(encoded) + 1, dtype=np.uintp)
        ends[0] = 0
        np.cumsum([len(query) for query in encoded], out=ends[1:])
        codes = np.frombuffer(payload, dtype=np.uint8)
        words, samples, reference, offsets, size, primary, stride, first, totals = index.seed_buffers()
        batch = self.library.seed_batch(
            words.ctypes.data, words.size // 2, samples.ctypes.data, samples.size,
            reference.ctypes.data, reference.size, size, primary, stride,
            (c_size_t * 4)(*first), (c_size_t * 4)(*totals), offsets.ctypes.data, offsets.size,
            codes.ctypes.data, codes.size, ends.ctypes.data, len(encoded),
        )
        if not batch:
            raise ValueError("The BWA Rust seed kernel rejected the packed index or queries")
        try:
            width = 4
            if extend:
                alternate = self._alternate
                extended = self._extend_regions(batch, codes.ctypes.data, codes.size, ends.ctypes.data, len(encoded),
                                                reference.ctypes.data, reference.size, index.length,
                                                offsets.ctypes.data, alternate.ctypes.data, alternate.size, packed)
                if not extended:
                    raise ValueError("The BWA Rust extension rejected the seed batch")
                self.library.seed_batch_free(batch)
                batch = extended
                width = 10
            length = self.library.seed_batch_len(batch)
            data = np.ctypeslib.as_array(self.library.seed_batch_data(batch), shape=(length,))
            raw = memoryview(data).cast("B") if packed else None
            cursor = 0
            header_width = 3 if extend else 2
            for query in sequences:
                if len(query) < 19 or len(query) > MAX_RUST_READ_LENGTH:
                    yield query, None, 0, 0, None
                    continue
                if cursor + header_width > length:
                    raise RuntimeError("Truncated BWA Rust seed batch header")
                if packed:
                    count, repeated, state = _PACKED_HEADER.unpack_from(raw, cursor * 8)
                else:
                    count, repeated = map(int, data[cursor:cursor + 2])
                    state = int(data[cursor + 2]) if extend else 0
                start = cursor + header_width
                summary = None
                if packed and state != _MERGE_SPLITS:
                    size = count * REGION_RECORD.size
                    end = start + 4 + (size + 7) // 8
                    if end > length:
                        raise ValueError("Truncated BWA Rust region records")
                    summary = _PAIR_SUMMARY.unpack_from(raw, start * 8)
                    offset = (start + 4) * 8
                    rows = raw[offset:offset + size].tobytes()
                else:
                    end = start + count * width
                    if end > length:
                        raise ValueError("Truncated BWA Rust seed hits")
                    rows = data[start:end].view(np.int64).reshape(count, width)
                yield query, rows, repeated, state, summary
                cursor = end
            if cursor != length:
                raise RuntimeError("Unexpected trailing data in the BWA Rust seed batch")
        finally:
            self.library.seed_batch_free(batch)
