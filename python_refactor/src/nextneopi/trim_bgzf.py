"""Explicit, CPU-only BGZF fast path for default paired short reads."""
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import ctypes as ct
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from . import paired_read_qc as qc, paired_read_trimming as trim
from .trim_stream import _transaction

_CAP = 8 << 20
_WIDTH = 512


def _library(folder):
    dest = Path(folder) / "trim.so"
    source = Path(__file__).with_suffix(".cpp")
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-shared", "-fPIC",
                    str(source), "-o", str(dest), "-ldeflate"], check=True)
    lib = ct.CDLL(str(dest))
    ptr, integer = ct.c_void_p, ct.c_int
    lib.open_input.argtypes = [ct.c_char_p]
    lib.open_input.restype = ptr
    lib.close_input.argtypes = [ptr]
    lib.close_input.restype = None
    lib.take_reads.argtypes = [ptr, ptr, integer, integer, ct.POINTER(integer)]
    lib.paired_block.argtypes = [ptr, integer, ptr, integer, integer, ct.c_int64, integer] + [ptr]*10 + [integer]
    return lib


def _read(lib, reader):
    data = np.empty(_CAP, np.uint8)
    length = ct.c_int()
    count = lib.take_reads(reader, data.ctypes.data, _CAP, qc.BATCH_SIZE, ct.byref(length))
    if count < 0:
        raise ValueError(f"Expected intact BGZF with four-line records (code {count})")
    return count, data[:length.value]


def _batch(lib, left, right, count, start, threads, weights):
    width = _WIDTH
    stats = np.zeros((4, 16*width + 1026), np.int64)
    aux = np.zeros(40 + qc.MAX_INSERT + 1, np.int64)
    hashes = np.empty(count, np.uint32)
    blocks = [np.empty(_CAP, np.uint8) for _ in range(4)]
    arrays = (np.frombuffer(trim.BASE_COMPLEMENT, np.uint8), weights, qc.DUPLICATE_CODES,
              stats, aux, hashes, *blocks)
    code = lib.paired_block(left.ctypes.data, len(left), right.ctypes.data, len(right), count,
                            start, threads, *(a.ctypes.data for a in arrays), _CAP)
    if code:
        raise ValueError(f"Unsupported short-read format or compression failure (code {code})")
    part = qc.PairedReadQC(threads, track_duplicates=False)
    decisions = Counter({name: int(aux[10+k]) for k, name in trim.FILTER_LABELS.items() if aux[10+k]})
    decisions["adapter_trimmed_reads"] = int(aux[8])
    decisions["adapter_trimmed_bases"] = int(aux[9])
    part.inserts = aux[40:].tolist()
    for i, dest in enumerate(part.adapters):
        dest.update(blocks[2+i][:aux[6+i]].tobytes().splitlines())
    for i, dest in enumerate((*part.before, *part.after)):
        length = int(aux[i])
        dest.reads = count if i < 2 else int(aux[10]) // 2
        dest.counts = stats[i, :8*width].reshape(8, width)[:, :length]
        dest.quality = stats[i, 8*width:16*width].reshape(8, width)[:, :length]
        dest.kmers = stats[i, 16*width:-2]
        dest.q20, dest.q30 = map(int, stats[i, -2:])
    return decisions, part, hashes, [blocks[i][:aux[4+i]].tobytes() for i in (0, 1)]


def write_bgzf(first, second, outputs, *, report, threads, progress=None):
    """Opt-in mode for BGZF, default flags, non-two-colour data, 1–512 nt."""
    if type(threads) is not int or not 4 <= threads <= 16:
        raise ValueError("BGZF requires 4 to 16 threads")
    if (len(outputs) != 2 or not all(p.suffix == ".gz" for p in outputs)
            or len({p.resolve() for p in (first, second, *outputs, report)}) != 5):
        raise ValueError("Two separate input and gzip output files and a report required")
    if (qc.PACK_SIZE, qc.MAX_INSERT, len(qc._last_hash_weights())) != (256, 512, 512):
        raise RuntimeError("Incompatible QC dimensions")
    total = qc.PairedReadQC(threads)
    counts = Counter()
    pairs = 0
    with _transaction(outputs, report) as staged:
        with ExitStack() as stack:
            # A mapped shared object cannot be unlinked cleanly on some FUSE mounts.
            cache = Path(os.getenv("XDG_CACHE_HOME") or Path.home() / ".cache") / "nextneopi-trim"
            cache.mkdir(parents=True, exist_ok=True)
            lib = _library(stack.enter_context(TemporaryDirectory(dir=cache)))
            readers = []
            for path in first, second:
                handle = lib.open_input(os.fsencode(path))
                if not handle:
                    raise OSError("Cannot open paired input")
                stack.callback(lib.close_input, handle)
                readers.append(handle)
            writers = [stack.enter_context(p.open("xb")) for p in staged[:2]]
            io = stack.enter_context(ThreadPoolExecutor(2))
            pool = stack.enter_context(ThreadPoolExecutor(threads - 3))
            queue = deque()

            def drain():
                decisions, part, hashes, blocks = queue.popleft().result()
                counts.update(decisions)
                total.merge_batch(part, hashes)
                for stream, block in zip(writers, blocks, strict=True):
                    stream.write(block)
                if progress:
                    progress(total.before[0].reads)

            while True:
                a, b = [io.submit(_read, lib, reader) for reader in readers]
                n, left = a.result()
                m, right = b.result()
                if n != m:
                    raise ValueError("Mates differ in record count")
                if not n:
                    break
                if not pairs and left[1:5].tobytes().startswith(tuple(x.encode() for x in trim.TWO_COLOR_READS)):
                    raise ValueError("Use the default path for poly-G trimming")
                queue.append(pool.submit(_batch, lib, left, right, n, pairs, threads, qc._last_hash_weights()))
                pairs += n
                if len(queue) >= 2*threads:
                    drain()
            while queue:
                drain()
            if not pairs or any(stat.reads != pairs for stat in total.before):
                raise ValueError("Empty or incomplete read stream")
        command = trim.join(["nextneopi", "native-run", "read-trimming", str(first), str(second), *map(str, outputs)])
        trim.write_status(staged[2], total.report(counts, command))
    return counts
