"""Evaluate allele-fraction posteriors and Mutect2 emission odds from fragment evidence."""

from dataclasses import dataclass
from math import log

import numpy as np
from scipy.special import digamma, gammaln, logsumexp, xlogy


_LOG10 = log(10)
_CONVERGENCE = 0.001


def _matrix(log_likelihoods) -> np.ndarray:
    result = np.asarray(log_likelihoods, dtype=float)
    if not result.ndim == 2 or not result.shape[0] or np.isnan(result).any() or np.isposinf(result).any():
        raise ValueError("Likelihoods must be an allele-by-fragment matrix of finite or negative-infinite values")
    return result


def _pseudocounts(prior, count: int) -> np.ndarray:
    result = np.asarray(prior, dtype=float)
    if result.shape != (count,) or not np.all(np.isfinite(result) & (result > 0)):
        raise ValueError("Supply a positive finite pseudocount for each allele")
    return result


def _probabilities(log_weights: np.ndarray) -> np.ndarray:
    normalizer = logsumexp(log_weights, axis=0)
    with np.errstate(invalid="ignore"):
        return np.exp(np.where(np.isfinite(normalizer), log_weights - normalizer, -np.inf))


def _responsibilities(matrix: np.ndarray, posterior: np.ndarray) -> np.ndarray:
    # The shared digamma(sum(posterior)) term cancels during normalization.
    return _probabilities(matrix + digamma(posterior)[:, None])


def _posterior(matrix: np.ndarray, prior: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    if weights is not None and (weights.shape != (matrix.shape[1],)
                                or not np.all(np.isfinite(weights) & (weights >= 0))):
        raise ValueError("Supply one nonnegative finite weight for each fragment")
    current = np.ones_like(prior)
    for _ in range(10_000):
        responsibilities = _responsibilities(matrix, current)
        counts = responsibilities.sum(axis=1) if weights is None else responsibilities @ weights
        updated = prior + counts
        if abs(current - updated).sum() / updated.sum() < _CONVERGENCE:
            return updated
        current = updated
    raise RuntimeError("Somatic allele-fraction posterior did not converge")


def allele_fractions_posterior(log_likelihoods, prior, weights=None) -> np.ndarray:
    """Return Dirichlet parameters, with optional fragment weights used in each posterior update."""
    matrix = _matrix(log_likelihoods)
    if not np.all(np.isfinite(matrix).any(axis=0)):
        raise ValueError("Each fragment must have a nonzero likelihood under at least one allele")
    return _posterior(matrix, _pseudocounts(prior, matrix.shape[0]),
                      np.asarray(weights, dtype=float) if weights is not None else None)


def _log_normalization(params: np.ndarray) -> float:
    return float(gammaln(params.sum()) - gammaln(params).sum())


def _log_evidence(matrix: np.ndarray, prior: np.ndarray) -> float:
    if not np.all(np.isfinite(matrix).any(axis=0)):
        return -np.inf
    posterior = _posterior(matrix, prior)
    responsibilities = _responsibilities(matrix, posterior)
    likelihood = (np.where(responsibilities >= 1e-10, matrix, 0) * responsibilities).sum()
    entropy = -xlogy(responsibilities, np.where(responsibilities >= 1e-8, responsibilities, 1)).sum()
    return _log_normalization(prior) - _log_normalization(posterior) + float(likelihood + entropy)


def log_evidence(log_likelihoods, prior) -> float:
    matrix = _matrix(log_likelihoods)
    return _log_evidence(matrix, _pseudocounts(prior, matrix.shape[0]))


def _somatic_log_odds(matrix: np.ndarray, prior: np.ndarray) -> np.ndarray:
    included = _log_evidence(matrix, prior)
    if not np.isfinite(included):
        raise ValueError("The full set of alleles gives a fragment zero likelihood")
    odds = np.empty(matrix.shape[0] - 1)
    for allele in range(1, matrix.shape[0]):
        keep = np.arange(matrix.shape[0]) != allele
        odds[allele - 1] = (included - _log_evidence(matrix[keep], prior[keep])) / _LOG10
    return odds


def _normal_log_odds(matrix: np.ndarray) -> np.ndarray:
    reference = matrix[0]
    heterozygous = np.logaddexp(reference, matrix[1:]).sum(axis=1) - len(reference) * log(2)
    hom_ref = reference.sum()
    with np.errstate(invalid="ignore"):
        # If both models are impossible this pair supplies no evaluable evidence.
        return np.where(np.isneginf(hom_ref) & np.isneginf(heterozygous), 0.0, (hom_ref - heterozygous) / _LOG10)


@dataclass(frozen=True)
class SampleEvidence:
    genotype: tuple[int, ...]
    depths: tuple[int, ...]
    fractions: tuple[float, ...]


@dataclass(frozen=True)
class CallAnnotations:
    info: dict[str, int | str | tuple[int, ...]]
    samples: dict[str, dict[str, str | int | tuple[int, ...]]]


@dataclass(frozen=True)
class SomaticEvidence:
    """Odds are in input alternate order. Genotypes and allele depths use emitted allele order."""

    tumor_lod: tuple[float, ...]
    normal_lod: tuple[float, ...] | None
    normal_artifact_lod: tuple[float, ...] | None
    called_alternates: tuple[int, ...]
    emitted_alternates: tuple[int, ...]
    tumor: SampleEvidence | None
    normal: SampleEvidence | None
    annotations: CallAnnotations | None = None


def _sample_call(matrix: np.ndarray, genotype: tuple[int, ...]) -> SampleEvidence:
    depths = _probabilities(matrix).sum(axis=1)
    posterior = _posterior(matrix, np.ones(matrix.shape[0]))
    fractions = posterior[1:] / posterior.sum()
    return SampleEvidence(genotype, tuple(np.floor(depths + 0.5).astype(int).tolist()), tuple(fractions.tolist()))


def call_somatic_evidence(tumor, normal=None, *, emission_lod: float = 3, normal_lod: float = 2.2,
                          minimum_allele_fraction: float = 0, forced: tuple[int, ...] = (),
                          genotype_germline: bool = False, excluded_alternates: tuple[int, ...] = ()) -> SomaticEvidence:
    """Score a locus with reference first and emit its tumor-supported alleles if any passes the normal gate."""
    tumor = _matrix(tumor)
    normal = _matrix(normal) if normal is not None else None
    if normal is not None and tumor.shape[0] != normal.shape[0]:
        raise ValueError("Tumor and normal must have the same input alleles")
    if not 0 <= minimum_allele_fraction < 1 or any(not 0 < i < tumor.shape[0] for i in (*forced, *excluded_alternates)):
        raise ValueError("Invalid minimum allele fraction or alternate index")
    prior = np.ones(tumor.shape[0])
    if minimum_allele_fraction:
        prior[1:] = 1 - log(2) / log(minimum_allele_fraction)

    tumor_odds = _somatic_log_odds(tumor, prior)
    normal_odds = _normal_log_odds(normal) if normal is not None else None
    artifact_odds = _somatic_log_odds(normal, prior) if normal is not None else None
    emitted = tuple(i for i, odds in enumerate(tumor_odds, 1)
                    if i not in excluded_alternates and (i in forced or odds > emission_lod))
    called = tuple(i for i in emitted if i in forced or normal_odds is None
                   or genotype_germline or normal_odds[i - 1] > normal_lod)
    if not called:
        emitted = ()
    alleles = [0, *emitted]
    return SomaticEvidence(
        tuple(tumor_odds.tolist()), tuple(normal_odds.tolist()) if normal_odds is not None else None,
        tuple(artifact_odds.tolist()) if artifact_odds is not None else None,
        called, emitted,
        _sample_call(tumor[alleles], tuple(range(len(alleles)))) if called else None,
        _sample_call(normal[alleles], (0, 0)) if normal is not None and called else None,
    )
