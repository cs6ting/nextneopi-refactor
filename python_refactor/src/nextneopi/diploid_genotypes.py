"""Convert per-allele read likelihoods into diploid genotype likelihoods and PLs."""

from dataclasses import dataclass
from math import log10

import numpy as np


_JACOBIAN_STEP = 0.0001
_JACOBIAN_LIMIT = 8
_JACOBIAN = np.log10(1 + np.power(10.0, -_JACOBIAN_STEP * np.arange(80_001)))
_MAX_PL = np.iinfo(np.int32).max


@dataclass(frozen=True)
class DiploidLikelihoods:
    genotypes: tuple[tuple[int, int], ...]
    log10: tuple[float, ...]
    phred: tuple[int, ...]


def _heterozygous(left: np.ndarray, right: np.ndarray) -> float:
    high, low = np.maximum(left, right), np.minimum(left, right)
    with np.errstate(invalid="ignore"):
        difference = high - low
    valid = difference < _JACOBIAN_LIMIT
    bins = np.floor(difference[valid] / _JACOBIAN_STEP + .5).astype(np.intp)
    high[valid] += _JACOBIAN[bins]
    return float(high.sum() - len(high) * log10(2))


def diploid_likelihoods(log10_reads) -> DiploidLikelihoods:
    """Return likelihoods in VCF's genotype order, with reference allele first."""
    matrix = np.asarray(log10_reads, dtype=float)
    if (matrix.ndim != 2 or matrix.shape[0] == 0 or np.isnan(matrix).any() or np.isposinf(matrix).any()
            or not np.isfinite(matrix).any(axis=0).all()):
        raise ValueError("Expected an allele-by-read likelihood matrix with finite support for each read")
    pairs = tuple((left, right) for right in range(len(matrix)) for left in range(right + 1))
    homozygous = matrix.sum(axis=1)
    values = np.array([homozygous[left] if left == right else _heterozygous(matrix[left], matrix[right])
                       for left, right in pairs])
    peak = values.max()
    if not np.isfinite(peak):
        raise ValueError("No diploid genotype supports all reads")
    phred = np.floor(np.minimum((peak - values) * 10, _MAX_PL) + 0.5).astype(np.int64)
    return DiploidLikelihoods(pairs, tuple(values.tolist()), tuple(phred.tolist()))
