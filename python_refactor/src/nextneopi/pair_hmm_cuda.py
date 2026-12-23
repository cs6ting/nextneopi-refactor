"""Optional per-worker CUDA 12.2 runtime for batched PairHMM.

Uses only the device driver and the pinned NVRTC wheel. No external executable,
compiler subprocess or prebuilt local extension is required.
"""
import ctypes as ct
from importlib.metadata import distribution
from pathlib import Path
from time import perf_counter

import numpy as np

from .pair_hmm_kernel import SOURCE

_INT = ct.c_int
_SIZE = ct.c_size_t
_HANDLE = ct.c_void_p
_ADDRESS = ct.c_uint64
_TEXT = ct.c_char_p
_REF = ct.POINTER
_OPTIONS = (b'--std=c++17', b'--fmad=false', b'--ftz=false', b'--prec-div=true', b'--prec-sqrt=true')


def _call(lib, name, *types):
    func = getattr(lib, name)
    func.argtypes = types
    func.restype = _INT

    def checked(*args):
        status = func(*args)
        if status:
            raise RuntimeError(f"{name} failed with status {status}")
    return checked


def _compile(architecture):
    package = distribution("nvidia-cuda-nvrtc-cu12")
    if package.version != "12.2.140":
        raise RuntimeError("PairHMM requires nvidia-cuda-nvrtc-cu12 12.2.140")
    entries = [path for path in package.files or () if path.name == "libnvrtc.so.12"]
    if len(entries) != 1:
        raise RuntimeError("Missing NVRTC library in the managed CUDA environment")
    lib = Path(package.locate_file(entries[0])).resolve(strict=True)
    if not lib.is_relative_to(Path(package.locate_file("")).resolve(strict=True)):
        raise RuntimeError("NVRTC must reside inside its installed package")
    compiler = ct.CDLL(str(lib))
    program = _HANDLE()
    _call(compiler, "nvrtcCreateProgram", _REF(_HANDLE), _TEXT, _TEXT, _INT, _HANDLE, _HANDLE)(
        ct.byref(program), SOURCE.encode("ascii"), b"pair_hmm.cu", 0, None, None)
    options = [*_OPTIONS, f"--gpu-architecture=sm_{architecture}".encode("ascii")]

    def get(part):
        size = _SIZE()
        _call(compiler, f"nvrtcGet{part}Size", _HANDLE, _REF(_SIZE))(program, ct.byref(size))
        buffer = ct.create_string_buffer(size.value)
        _call(compiler, f"nvrtcGet{part}", _HANDLE, _HANDLE)(program, buffer)
        return buffer

    try:
        try:
            _call(compiler, "nvrtcCompileProgram", _HANDLE, _INT, _REF(_TEXT))(
                program, len(options), (_TEXT * len(options))(*options))
        except RuntimeError as exc:
            raise RuntimeError(get("ProgramLog").value.decode("utf-8", "replace")) from exc
        return get("CUBIN")
    finally:
        _call(compiler, "nvrtcDestroyProgram", _REF(_HANDLE))(ct.byref(program))


class Kernel:
    """One compiled module and growing buffers for a single spawned worker."""

    def __init__(self):
        driver = self.driver = ct.CDLL("libcuda.so.1")
        _call(driver, "cuInit", _INT)(0)
        device = _INT()
        _call(driver, "cuDeviceGet", _REF(_INT), _INT)(ct.byref(device), 0)
        attribute = _call(driver, "cuDeviceGetAttribute", _REF(_INT), _INT, _INT)
        major, minor = _INT(), _INT()
        attribute(ct.byref(major), 75, device)
        attribute(ct.byref(minor), 76, device)
        self.arch = major.value * 10 + minor.value
        binary = _compile(self.arch)
        self.ctx, self.module, self.function = _HANDLE(), _HANDLE(), _HANDLE()
        _call(driver, "cuDevicePrimaryCtxRetain", _REF(_HANDLE), _INT)(ct.byref(self.ctx), device)
        _call(driver, "cuCtxSetCurrent", _HANDLE)(self.ctx)
        _call(driver, "cuModuleLoadData", _REF(_HANDLE), _HANDLE)(ct.byref(self.module), binary)
        _call(driver, "cuModuleGetFunction", _REF(_HANDLE), _HANDLE, _TEXT)(
            ct.byref(self.function), self.module, b"likelihood")
        self._alloc = _call(driver, "cuMemAlloc_v2", _REF(_ADDRESS), _SIZE)
        self._free = _call(driver, "cuMemFree_v2", _ADDRESS)
        self._upload = _call(driver, "cuMemcpyHtoD_v2", _ADDRESS, _HANDLE, _SIZE)
        self._download = _call(driver, "cuMemcpyDtoH_v2", _HANDLE, _ADDRESS, _SIZE)
        self._run = _call(driver, "cuLaunchKernel", _HANDLE, *([_INT] * 7), _HANDLE, _REF(_HANDLE), _HANDLE)
        self._sync = _call(driver, "cuStreamSynchronize", _HANDLE)
        self.capacity = 0
        self.gpu = _ADDRESS()
        self.host = np.empty(0, dtype=np.uint8)

    def _reserve(self, size):
        if size <= self.capacity:
            return
        if self.capacity:
            self._free(self.gpu)
            self.capacity = 0
        count = max(1 << 20, 1 << (size - 1).bit_length())
        self.host = np.empty(count, dtype=np.uint8)
        self._alloc(ct.byref(self.gpu), count)
        self.capacity = count

    def launch(self, rows, haplotypes, rstart, hstart, counters):
        n, h = len(rstart)-1, len(hstart)-1
        if (n < 1 or h < 1 or n * h > 2**25 or rows.shape[1] != 8
                or rows.dtype != np.float32 or not rows.flags.c_contiguous
                or rstart.dtype != np.int32 or hstart.dtype != np.int32
                or rstart[-1] != len(rows) or hstart[-1] != len(haplotypes)
                or rstart[0] or hstart[0] or not 1 <= np.diff(rstart).min()
                or np.diff(rstart).max() > 160 or not 1 <= np.diff(hstart).min()
                or np.diff(hstart).max() > 2**20):
            raise ValueError("Invalid packed PairHMM dimensions")
        rpos = rows.nbytes
        hpos = rpos + rstart.nbytes
        bpos = hpos + hstart.nbytes
        size = bpos + len(haplotypes)
        out = (size + 15) & -16
        probs = np.empty((n,h), dtype=np.float32)
        self._reserve(out + probs.nbytes)
        self.host[:rpos] = rows.view(np.uint8).reshape(-1)
        self.host[rpos:hpos] = rstart.view(np.uint8)
        self.host[hpos:bpos] = hstart.view(np.uint8)
        self.host[bpos:size] = np.frombuffer(haplotypes, dtype=np.uint8)
        base = self.gpu.value
        args = [_ADDRESS(base), _ADDRESS(base+bpos), _ADDRESS(base+rpos), _ADDRESS(base+hpos),
                _INT(n), _INT(h), _ADDRESS(base+out)]
        array = (_HANDLE * len(args))(*(ct.addressof(x) for x in args))
        t = perf_counter()
        self._upload(base, self.host.ctypes.data, size)
        sent = perf_counter()
        self._run(self.function, (n*h+3)//4, 1, 1, 128, 1, 1, 0, None, array, None)
        self._sync(None)
        computed = perf_counter()
        self._download(probs.ctypes.data, base+out, probs.nbytes)
        counters["download_s"] += perf_counter() - computed
        counters["upload_s"] += sent - t
        counters["kernel_s"] += computed - sent
        counters["upload_bytes"] += size
        counters["download_bytes"] += probs.nbytes
        counters["gpu_batches"] += 1
        counters["gpu_pairs"] += n*h
        counters["gpu_cells"] += len(rows)*len(haplotypes)
        return probs
