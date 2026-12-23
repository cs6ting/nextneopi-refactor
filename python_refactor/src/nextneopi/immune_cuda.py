"""Opt-in CUDA prefetch for dense human RNA read scoring. No GPU dependency on CPU runs."""

import os
from ctypes import CDLL, POINTER, byref, c_int, c_void_p
from functools import lru_cache
from pathlib import Path
from shutil import which
from subprocess import DEVNULL, SubprocessError, run
from tempfile import TemporaryDirectory

import numpy as np

# Each batch contains at most 64 bundles x (two mates + one merge) x two strands.
_CAPACITY = 384
_PITCH = 514
_BASES = frozenset(b"ACGTN")


class CudaUnavailable(RuntimeError):
    """Only backend failures trigger CPU replay. Input and analysis errors propagate."""


@lru_cache(maxsize=1)
def _library():
    root = Path(os.environ.get("CUDA_HOME", "/opt/cuda"))
    compiler = which(str(root / "bin" / "nvcc")) or which("nvcc")
    if not compiler:
        raise CudaUnavailable("nvcc_missing")
    try:
        with TemporaryDirectory(prefix="nextneopi-immune-cuda-") as tmp:
            target = Path(tmp) / "score.so"
            # The warp-wide max reduction requires compute capability >= 8.
            run([compiler, "-O3", "-arch=sm_80", "-Xcompiler=-fPIC", "--shared",
                 str(Path(__file__).with_suffix(".cu")), "-o", str(target)],
                check=True, timeout=60, stdout=DEVNULL, stderr=DEVNULL)
            lib = CDLL(str(target))
    except (OSError, SubprocessError) as exc:
        raise CudaUnavailable("build_or_load_failed") from exc
    lib.immune_init.argtypes = [POINTER(c_void_p), c_void_p, c_int, c_int, c_int, c_int]
    lib.immune_init.restype = c_int
    lib.immune_batch.argtypes = [c_void_p, c_void_p, c_int, c_void_p]
    lib.immune_batch.restype = c_int
    lib.immune_destroy.argtypes = [c_void_p]
    lib.immune_destroy.restype = None
    return lib


class PrefetchedScores:
    """Host-side view of a score block. Never initializes a CUDA context."""

    def __init__(self, scorer, block):
        self.layout = scorer.dense_windows
        self.count = len(scorer.references)
        self.lanes = len(self.layout.widths) * 64
        self.report = {"cuda_tile_runs": 0, "cpu_tile_runs": 0}
        self.ready = {}
        self.unpack(block)

    def unpack(self, block):
        keys, packed = block
        scores = (packed >> 24).astype(np.uint8)
        ends = 0xffffff - (packed & 0xffffff)
        if self.layout.floors is not None:
            ends[scores < self.layout.floors] = 0
        query_ends = (ends >> 12).astype(np.uint16)
        ref_ends = (ends & 4095).astype(np.uint16)
        for bases, s, q, r in zip(keys, scores, query_ends, ref_ends, strict=True):
            self.layout.merge(self.count, s, q, r)
            self.ready[bases] = s, q, r

    def supply(self, data, first, stop, scores, query_ends, ref_ends):
        if first == 0 and stop * 64 == self.lanes and data in self.ready:
            scores[:], query_ends[:], ref_ends[:] = self.ready[data]
            self.report["cuda_tile_runs"] += 1
            return True
        self.report["cpu_tile_runs"] += 1
        return False


class CudaScores(PrefetchedScores):
    """Only provide complete tiles, in the original reference order."""

    def __init__(self, scorer, report):
        self.layout = layout = getattr(scorer, "dense_windows", None)
        if layout is None or max(layout.widths) > 512 or len(layout.widths) > 64:
            raise CudaUnavailable("unsupported_layout")
        self.count = len(scorer.references)
        self.lanes = len(layout.widths) * 64
        self.report = report
        self.ready = {}
        self.lib = _library()
        refs = np.zeros((max(layout.widths), self.lanes), np.uint8)
        offset = 0
        for i, width in enumerate(map(int, layout.widths)):
            refs[:width, 64*i:64*(i+1)] = layout.packed[offset:offset+width]
            offset += width
        self.state = c_void_p()
        code = self.lib.immune_init(byref(self.state), refs.ctypes.data, *refs.shape, _CAPACITY, _PITCH)
        if code:
            self.close()
            raise CudaUnavailable(f"init_{code}")

    def close(self):
        self.ready.clear()
        if self.state:
            self.lib.immune_destroy(self.state)
            self.state = c_void_p()

    def accepts(self, data):
        size = len(data)
        # Same overlap certificate as BatchReadScores._tile_run.
        return (0 < size <= _PITCH - 2 and size + size * 5 // 21 <= self.layout.overlap
                and not set(data) - _BASES)

    def prepare(self, data):
        block = self.score_block(data)
        self.ready.clear()
        if block is not None:
            self.unpack(block)

    def score_block(self, data):
        """Return a compact, CPU-owned score buffer safe to send to a worker."""
        keys = tuple(dict.fromkeys(q for q in data if self.accepts(q)))
        if not keys:
            return
        if len(keys) > _CAPACITY:
            raise CudaUnavailable("batch_capacity")
        query = np.zeros((len(keys), _PITCH), np.uint8)
        for i, bases in enumerate(keys):
            query[i, :2] = len(bases) & 255, len(bases) >> 8
            query[i, 2:2+len(bases)] = np.frombuffer(bases, np.uint8)
        packed = np.empty((len(keys), self.lanes), np.uint32)
        code = self.lib.immune_batch(self.state, query.ctypes.data, len(keys), packed.ctypes.data)
        if code:
            raise CudaUnavailable(f"score_{code}")
        self.report["batches"] += 1
        return keys, packed
