"""Binary64 Gaussian kernel for Sequenza's density peak comparisons."""

from ctypes import CDLL, c_double
from decimal import Decimal, localcontext
from math import pi, sqrt, ulp

import numpy as np


# Negative exponential anchors, recorded as half-ULP offsets from -i/64.
# These numeric constants describe the glibc 2.28 reference environment:
# sysdeps/ieee754/dbl-64/eexp.tbl, Free Software Foundation, LGPL-2.1-or-later.
_ANCHOR_OFFSETS = (
    28, 1269, 178, 344, 154, 58, 204, 104, 46, 64, 5466, 234, 862, 292, 258, 134, 4,
    382, 140, 16, 224, 74, 204, 194, 36, 1900, 416, 32, 26, 26, 256, 33, 0, 184,
    492, 0, 138, 924, 8060, 274, 298, 30, 1020, 54, 160, 156, 258, 48, 112, 2464, 34,
    178, 72, 214, 106, 412, 300, 148, 108, 102, 10, 240, 138, 37, 512, 802, 84,
)
_CENTERS = tuple(-i / 64 for i in range(1, len(_ANCHOR_OFFSETS) + 1))
_ANCHORS = np.array([center + offset * (ulp(center) / 2)
                     for center, offset in zip(_CENTERS, _ANCHOR_OFFSETS, strict=True)])
with localcontext() as context:
    context.prec = 48
    _ANCHOR_EXP = np.array([float(Decimal.from_float(float(x)).exp()) for x in _ANCHORS])

_FMA = CDLL(None).fma
_FMA.argtypes = (c_double, c_double, c_double)
_FMA.restype = c_double
_FMA_ARRAY = np.frompyfunc(_FMA, 3, 1)
_POLYNOMIAL_LIMIT = float.fromhex("0x1.62e4200000000p-7")
_TABLE_LIMIT = float.fromhex("0x1.0a2b200000000p+0")


def _fma(left, right, addition):
    return _FMA_ARRAY(left, right, addition).astype(float)


def _expm1_series(x):
    square = x * x
    fourth = _fma(square, 1 / 720, _fma(x, 1 / 120, 1 / 24))
    return x + _fma(square, _fma(x, 1 / 6, 0.5), square * square * fourth)


def _kernel_exp(x):
    """Match the reference FMA rounding near zero, where it can change a peak."""
    # The only positive inputs are the small tail corrections below.
    magnitude = np.abs(x)
    very_small = magnitude < 2**-28
    small = (magnitude >= 2**-28) & (magnitude < 2**-18)
    series = (magnitude >= 2**-18) & (magnitude < _POLYNOMIAL_LIMIT)
    anchored = (x <= -_POLYNOMIAL_LIMIT) & (x > -_TABLE_LIMIT)
    remaining = ~(very_small | small | series | anchored)
    result = np.empty_like(x)
    result[very_small] = 1 + x[very_small]
    near = x[small]
    result[small] = _fma(near, _fma(near, 0.5, 1), 1)
    result[series] = 1 + _expm1_series(x[series])
    near = x[anchored]
    indexes = (np.floor(-near * 128).astype(np.intp) - 1) // 2
    base = _ANCHOR_EXP[indexes]
    result[anchored] = _fma(base, _expm1_series(near - _ANCHORS[indexes]), base)
    result[remaining] = np.exp(x[remaining].astype(np.longdouble)).astype(float)
    return result


def density_kernel(offsets: np.ndarray, bandwidth: float) -> np.ndarray:
    scale = 1 / sqrt(2 * pi)
    x = np.abs(offsets / bandwidth)
    center = x < 5
    tail = (x >= 5) & (x <= 38.58600969)
    result = np.zeros_like(x)
    near = x[center]
    result[center] = scale * _kernel_exp(-0.5 * near * near) / bandwidth
    far = x[tail]
    # Split the tail argument so rounding x*x does not dominate the exponential.
    coarse = np.rint(far * 65536) / 65536
    remainder = far - coarse
    result[tail] = (scale / bandwidth) * (
        _kernel_exp(-0.5 * coarse * coarse) * _kernel_exp((-0.5 * remainder - coarse) * remainder)
    )
    return result
