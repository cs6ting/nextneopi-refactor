"""Opt-in float32 convolution for a CPU PyTorch NVScore installation.

Only the frozen 4.6.1 convolution stack is offloaded. Layer order, weights,
dense layers, annotation tensors, log odds and output precision are unchanged.
The optional runtime consists of pinned NVIDIA distributions in the inference
environment. No compiler, arbitrary shared object path or download is used.
"""

from contextlib import ExitStack
import ctypes as ct
from importlib.metadata import distribution
from pathlib import Path

import numpy as np

from .nvscore_model import score_read_batch

_PTR = ct.c_void_p
_INT = ct.c_int
_SIZE = ct.c_size_t
_EXPECTED = ((64, 25, 1, 15), (48, 1, 25, 64), (32, 25, 1, 48), (24, 1, 25, 32))
_FMA_MATH = 3  # cuDNN FMA math excludes tensor cores and TF32.
_NHWC = 1
_FP32 = 0
_ALGORITHM = 1  # IMPLICIT_PRECOMP_GEMM
_TO_DEVICE = 1
_TO_HOST = 2


class BackendError(RuntimeError):
    """A required optional library, driver or device operation was unavailable."""


def _library(package, version, filename):
    dist = distribution(package)
    if dist.version != version:
        raise BackendError(f"Expected {package}=={version}, found {dist.version}")
    paths = [item for item in dist.files or () if item.name == filename]
    if len(paths) != 1:
        raise BackendError(f"{package} is missing an unambiguous {filename}")
    path = Path(dist.locate_file(paths[0])).resolve(strict=True)
    if not path.is_relative_to(Path(dist.locate_file('')).resolve(strict=True)):
        raise BackendError("NVIDIA library path escapes its installation directory")
    return ct.CDLL(str(path))


def _bind(lib, name, *types):
    fn = getattr(lib, name)
    fn.argtypes = types
    fn.restype = _INT
    return fn


def _check(fn, *args):
    status = fn(*args)
    if status:
        raise BackendError(f"{fn.__name__} failed with status {status}")


def _libraries():
    # Resolve the primary libraries by their package metadata. cuDNN loads its
    # own companions from the same pinned inference environment.
    cuda = _library("nvidia-cuda-runtime-cu12", "12.2.140", "libcudart.so.12")
    blas = _library("nvidia-cublas-cu12", "12.2.5.6", "libcublas.so.12")
    dnn = _library("nvidia-cudnn-cu12", "8.9.4.25", "libcudnn.so.8")
    version = _INT()
    _check(_bind(cuda, "cudaRuntimeGetVersion", ct.POINTER(_INT)), ct.byref(version))
    dnn.cudnnGetVersion.argtypes = ()
    dnn.cudnnGetVersion.restype = _SIZE
    if version.value != 12020 or dnn.cudnnGetVersion() != 8904:
        raise BackendError("NVScore requires CUDA 12.2 and cuDNN 8.9.4")
    _bind(cuda, "cudaMalloc", ct.POINTER(_PTR), _SIZE)
    _bind(cuda, "cudaFree", _PTR)
    _bind(cuda, "cudaMemcpy", _PTR, _PTR, _SIZE, _INT)
    _bind(cuda, "cudaDeviceSynchronize")
    for kind in ("", "TensorDescriptor", "ConvolutionDescriptor", "FilterDescriptor",
                 "PoolingDescriptor", "ActivationDescriptor"):
        _bind(dnn, "cudnnCreate" + kind, ct.POINTER(_PTR))
        _bind(dnn, "cudnnDestroy" + kind, _PTR)
    _bind(dnn, "cudnnSetActivationDescriptor", _PTR, _INT, _INT, ct.c_double)
    _bind(dnn, "cudnnSetPooling2dDescriptor", _PTR, *([_INT] * 8))
    _bind(dnn, "cudnnSetConvolution2dDescriptor", _PTR, *([_INT] * 8))
    _bind(dnn, "cudnnSetConvolutionMathType", _PTR, _INT)
    _bind(dnn, "cudnnSetFilter4dDescriptor", _PTR, *([_INT] * 6))
    _bind(dnn, "cudnnSetTensor4dDescriptor", _PTR, *([_INT] * 6))
    _bind(dnn, "cudnnGetConvolutionForwardWorkspaceSize", *([_PTR] * 5), _INT, ct.POINTER(_SIZE))
    _bind(dnn, "cudnnConvolutionBiasActivationForward", *([_PTR] * 7), _INT, _PTR, _SIZE, *([_PTR] * 8))
    _bind(dnn, "cudnnPoolingForward", *([_PTR] * 8))
    return cuda, dnn, blas


class GuardedModel(ExitStack):
    """A resident cuDNN model with the release CPU model for rounding checks."""

    def __init__(self, cpu):
        super().__init__()
        self.cpu = cpu
        self.one = ct.c_float(1)
        self.zero = ct.c_float(0)
        self.layers = []
        self.tensors = {}
        self.cuda, self.dnn, self.blas = _libraries()
        try:
            self.handle = self._descriptor("")
            self.relu = self._descriptor("ActivationDescriptor")
            _check(self.dnn.cudnnSetActivationDescriptor, self.relu, 1, 0, 0.0)
            self.pool = self._descriptor("PoolingDescriptor")
            _check(self.dnn.cudnnSetPooling2dDescriptor, self.pool, 0, 0, 3, 1, 0, 0, 3, 1)
            self.conv = self._descriptor("ConvolutionDescriptor")
            _check(self.dnn.cudnnSetConvolution2dDescriptor, self.conv, 0, 0, 1, 1, 1, 1, 1, _FP32)
            _check(self.dnn.cudnnSetConvolutionMathType, self.conv, _FMA_MATH)
            modules = [m for m in cpu.conv if hasattr(m, "weight")]
            for module, shape in zip(modules, _EXPECTED, strict=True):
                w = np.ascontiguousarray(module.weight.detach().numpy().transpose(0, 2, 3, 1))
                b = np.ascontiguousarray(module.bias.detach().numpy())
                oc, kh, kw, ic = shape
                if w.shape != shape or b.shape != (oc,) or w.dtype != np.float32 or b.dtype != np.float32:
                    raise ValueError("NVScore GPU backend does not support these model weights")
                desc = self._descriptor("FilterDescriptor")
                _check(self.dnn.cudnnSetFilter4dDescriptor, desc, _FP32, _NHWC, oc, ic, kh, kw)
                self.layers.append((desc, self._upload(w), self._tensor(1, 1, 1, oc), self._upload(b)))
            # Two buffers sized to the largest layer at the allowed batch limit.
            size = 4 * 128 * 104 * 128 * 64
            self.buffers = self._alloc(size), self._alloc(size)
            self.workspace = _PTR()
            self.max_workspace = 0
        except BaseException:
            self.close()
            raise

    def _descriptor(self, name):
        obj = _PTR()
        _check(getattr(self.dnn, "cudnnCreate" + name), ct.byref(obj))
        self.callback(getattr(self.dnn, "cudnnDestroy" + name), obj)
        return obj

    def _tensor(self, n, h, w, c):
        key = n, h, w, c
        if key not in self.tensors:
            desc = self._descriptor("TensorDescriptor")
            _check(self.dnn.cudnnSetTensor4dDescriptor, desc, _NHWC, _FP32, n, c, h, w)
            self.tensors[key] = desc
        return self.tensors[key]

    def _alloc(self, size):
        pointer = _PTR()
        _check(self.cuda.cudaMalloc, ct.byref(pointer), size)
        self.callback(self.cuda.cudaFree, pointer)
        return pointer

    def _upload(self, x):
        pointer = self._alloc(x.nbytes)
        _check(self.cuda.cudaMemcpy, pointer, _PTR(x.ctypes.data), x.nbytes, _TO_DEVICE)
        return pointer

    def _features(self, data):
        if not data.flags.c_contiguous or data.dtype != np.float32:
            raise ValueError("Expected contiguous NHWC float32 inputs")
        n, h, w, c = data.shape
        if (h, w, c) != (128, 128, 15) or not 1 <= n <= 128:
            raise ValueError("Unexpected NVScore input dimensions")
        src, dst = self.buffers
        _check(self.cuda.cudaMemcpy, src, _PTR(data.ctypes.data), data.nbytes, _TO_DEVICE)
        x = self._tensor(n, h, w, c)
        one, zero = ct.byref(self.one), ct.byref(self.zero)
        for i, (fd, fp, bd, bp) in enumerate(self.layers):
            oc, kh, kw, ic = _EXPECTED[i]
            h, w, c = h - kh + 1, w - kw + 1, oc
            y = self._tensor(n, h, w, c)
            workspace = _SIZE()
            _check(self.dnn.cudnnGetConvolutionForwardWorkspaceSize, self.handle, x, fd, self.conv, y,
                   _ALGORITHM, ct.byref(workspace))
            if workspace.value > self.max_workspace:
                if workspace.value > 1 << 30:
                    raise BackendError("cuDNN workspace exceeds 1 GiB")
                self.workspace = self._alloc(workspace.value)
                self.max_workspace = workspace.value
            _check(self.dnn.cudnnConvolutionBiasActivationForward, self.handle, one, x, src, fd, fp,
                   self.conv, _ALGORITHM, self.workspace, workspace, zero, y, dst, bd, bp, self.relu, y, dst)
            if i >= 2:
                h //= 3
                x = self._tensor(n, h, w, c)
                _check(self.dnn.cudnnPoolingForward, self.handle, self.pool, one, y, dst, zero, x, src)
            else:
                x = y
                src, dst = dst, src
        _check(self.cuda.cudaDeviceSynchronize)
        out = np.empty((n, h, w, c), dtype=np.float32)
        _check(self.cuda.cudaMemcpy, _PTR(out.ctypes.data), src, out.nbytes, _TO_HOST)
        return out

    def parameters(self):
        return self.cpu.parameters()

    def __call__(self, reads, annotations):
        import torch

        features = torch.from_numpy(self._features(reads.numpy())).flatten(1)
        return self.cpu.dense_2(torch.cat((features, self.cpu.dense_1(annotations)), dim=1))

    def score(self, reads, annotations, kinds):
        values = score_read_batch(self, reads, annotations, kinds)
        mask = rounding_boundary(values)
        if mask.any():
            values[mask] = score_read_batch(self.cpu, reads[mask], annotations[mask], kinds[mask])
        return values


def rounding_boundary(values):
    """Flag proximity to either signed zero or a three-decimal half-way point.

    This is a dispatch heuristic for CPU rechecks, not an error tolerance or a
    guarantee of parity on unseen inputs. Compare the actual published output.
    """
    units = values.astype(np.float64) * 1000
    with np.errstate(invalid="ignore"):
        return (~np.isfinite(units)) | (np.abs(units) <= 0.06) | (np.abs(units - np.floor(units) - 0.5) <= 0.06)
