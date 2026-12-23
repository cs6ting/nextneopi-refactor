"""Lazy CUDA overlap search. Compiled libraries live outside the package."""

import ctypes as ct
from functools import lru_cache
from hashlib import sha256
import os
from pathlib import Path
from shutil import which
from subprocess import DEVNULL, run
from tempfile import TemporaryDirectory

import numpy as np


_SOURCE = Path(__file__).with_suffix(".cu")


def _compiler():
    for root in (os.environ.get("CUDA_HOME"), os.environ.get("CUDA_PATH"), "/opt/cuda", "/usr/local/cuda"):
        if root and (compiler := which(str(Path(root) / "bin" / "nvcc"))):
            return compiler
    return which("nvcc")


def _architecture():
    # The driver respects CUDA_VISIBLE_DEVICES, including remapped GPU 0.
    driver = ct.CDLL("libcuda.so.1")
    count, device, major, minor = (ct.c_int() for _ in range(4))
    if (driver.cuInit(0) or driver.cuDeviceGetCount(ct.byref(count)) or count.value < 1
            or driver.cuDeviceGet(ct.byref(device), 0)
            or driver.cuDeviceComputeCapability(ct.byref(major), ct.byref(minor), device)):
        raise RuntimeError("CUDA device unavailable")
    return f"sm_{major.value}{minor.value}"


def _toolchain():
    if os.environ.get("CUDA_VISIBLE_DEVICES", "0").strip() in ("", "-1"):
        raise RuntimeError("CUDA disabled")
    compiler = _compiler()
    if not compiler or not _SOURCE.is_file():
        raise RuntimeError("CUDA compiler or kernel missing")
    return compiler, _architecture()


def available():
    try:
        _toolchain()
    except (AttributeError, OSError, RuntimeError):
        return False
    return True


def _build(compiler, arch):
    from fcntl import LOCK_EX, flock

    flags = [f"-arch={arch}", "-std=c++17", "-O3", "-Xcompiler=-fPIC", "--shared"]
    host = os.environ.get("NVCC_CCBIN") or which("g++-14")
    if host:
        flags.extend(["-ccbin", host])
    stamp = Path(compiler).stat()
    identity = repr((compiler, stamp.st_size, stamp.st_mtime_ns, flags)).encode()
    key = sha256(_SOURCE.read_bytes() + identity).hexdigest()
    base = os.environ.get("XDG_CACHE_HOME") or str(Path.home() / ".cache")
    cache = (Path(base).expanduser() / "nextneopi" / "trim-stream").resolve()
    if cache.is_relative_to(_SOURCE.resolve().parent):
        raise RuntimeError("CUDA cache would modify the package")
    cache.mkdir(parents=True, mode=0o700, exist_ok=True)
    if cache.stat().st_uid != os.getuid() or cache.stat().st_mode & 0o022:
        raise RuntimeError("Unsafe CUDA cache")
    target = cache / f"{key}.so"
    # Concurrent normal/tumor trims must never load a partially linked library.
    with (cache / f"{key}.lock").open("a") as lock:
        flock(lock, LOCK_EX)
        if not target.is_file():
            with TemporaryDirectory(dir=cache) as tmp:
                staged = Path(tmp) / "overlap.so"
                run([compiler, *flags, str(_SOURCE.resolve()), "-o", str(staged)], cwd=tmp,
                    check=True, timeout=60, stdout=DEVNULL, stderr=DEVNULL)
                staged.replace(target)
    return target


@lru_cache(maxsize=1)
def _library():
    lib = ct.CDLL(str(_build(*_toolchain())))
    lib.search_batch.restype = ct.c_int
    lib.search_batch.argtypes = [ct.c_void_p, ct.c_size_t, ct.c_void_p, ct.c_void_p, ct.c_void_p, ct.c_int]
    return lib


def search(seq, bounds, complement, hits):
    n = len(hits)
    for a, dtype, shape in (
        (seq, np.uint8, (seq.size,)),
        (bounds, np.int64, (2*n+1,)),
        (complement, np.uint8, (256,)),
        (hits, np.int64, (n, 2)),
    ):
        if not a.flags.c_contiguous or a.dtype != dtype or a.shape != shape:
            raise ValueError("Invalid overlap buffer")
    if not hits.flags.writeable:
        raise ValueError("Read-only result buffer")
    try:
        code = _library().search_batch(
            seq.ctypes.data, seq.size, bounds.ctypes.data, complement.ctypes.data, hits.ctypes.data, n
        )
    except AttributeError as exc:
        raise RuntimeError("CUDA entry missing") from exc
    if code:
        raise RuntimeError(f"CUDA search returned {code}")
