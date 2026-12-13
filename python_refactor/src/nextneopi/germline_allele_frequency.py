"""Estimate diploid germline allele counts and site confidence from genotype likelihoods."""

from dataclasses import dataclass
from math import lgamma, log

import numpy as np
from scipy.special import logsumexp


_LOG10 = log(10)


@dataclass(frozen=True)
class AlleleFrequency:
    alternate_counts: tuple[int, ...]
    log10_no_variant: float
    log10_allele_absent: tuple[float, ...]


def diploid_allele_frequency(
    log10_genotype_likelihoods, alleles: tuple[str, ...], *, snp_heterozygosity: float = 1e-3,
    indel_heterozygosity: float = 1.25e-4, heterozygosity_stddev: float = .01,
) -> AlleleFrequency:
    """Fit allele frequencies in VCF genotype order using a Dirichlet prior."""
    likelihoods = np.atleast_2d(np.asarray(log10_genotype_likelihoods, dtype=float))
    n = len(alleles)
    pairs = [(a, b) for b in range(n) for a in range(b + 1)]
    if (n < 2 or likelihoods.ndim != 2 or likelihoods.shape[1] != len(pairs)
            or np.isnan(likelihoods).any() or np.isposinf(likelihoods).any()
            or not np.isfinite(likelihoods).any(axis=1).all()):
        raise ValueError("Diploid allele frequencies require one VCF-ordered likelihood vector per sample")
    if min(snp_heterozygosity, indel_heterozygosity, heterozygosity_stddev) <= 0:
        raise ValueError("Heterozygosity and its standard deviation must be positive")
    ref_prior = snp_heterozygosity / heterozygosity_stddev ** 2
    alt_priors = [snp_heterozygosity if len(alt) == len(alleles[0]) else indel_heterozygosity
                  for alt in alleles[1:]]
    pseudocounts = ref_prior * np.array([1., *alt_priors])
    copy_counts = np.zeros((len(pairs), n))
    for i, (left, right) in enumerate(pairs):
        copy_counts[i, left] += 1
        copy_counts[i, right] += 1
    prior = np.zeros(n)
    counts = np.zeros(n)
    scores = likelihoods * _LOG10 + np.array([log(2) if left != right else 0 for left, right in pairs])

    def posterior(log_weights):
        logits = scores + copy_counts @ log_weights
        return logits - logsumexp(logits, axis=1, keepdims=True)

    for _ in range(10_000):
        updated = np.exp(posterior(prior)).sum(axis=0) @ copy_counts
        change = abs(updated - counts).max()
        counts = updated
        # The common normalization cancels inside each genotype posterior.
        prior = np.log(pseudocounts + counts)
        if change <= .1:
            break
    else:
        raise RuntimeError("Germline allele frequency did not converge")

    genotypes = posterior(prior)
    reference_like = {i for i, base in enumerate(alleles) if i == 0 or base == "*"}
    unchanged = [i for i, (a, b) in enumerate(pairs) if a in reference_like and b in reference_like]
    log_no_variant = np.minimum(0, logsumexp(genotypes[:, unchanged], axis=1)).sum()
    log_allele_absent = [
        float(np.minimum(0, logsumexp(genotypes[:, copy_counts[:, i] == 0], axis=1)).sum() / _LOG10)
        for i in range(1, n)
    ]
    return AlleleFrequency(tuple(np.floor(counts[1:] + .5).astype(int).tolist()),
                           float(log_no_variant / _LOG10), tuple(log_allele_absent))


def diploid_activity_probability(phred_likelihoods, *, snp_heterozygosity: float = 1e-3,
                                 heterozygosity_stddev: float = .01) -> np.ndarray:
    """Marginalize diploid reference-vs-nonreference PLs for the activity profile."""
    likelihoods = np.asarray(phred_likelihoods, dtype=float)
    if (likelihoods.ndim == 0 or likelihoods.shape[-1] != 3 or not np.isfinite(likelihoods).all()
            or np.any(likelihoods < 0) or min(snp_heterozygosity, heterozygosity_stddev) <= 0):
        raise ValueError("Activity requires three nonnegative PLs and positive SNP prior parameters")
    ref = snp_heterozygosity / heterozygosity_stddev ** 2
    alt = ref * snp_heterozygosity
    priors = np.array([lgamma(alt) + lgamma(ref + 2), log(2) + lgamma(alt + 1) + lgamma(ref + 1),
                       lgamma(alt + 2) + lgamma(ref)])
    scores = priors - likelihoods * (_LOG10 / 10)
    active = (likelihoods.argmin(axis=-1) != 0) & (scores.argmax(axis=-1) != 0)
    probability = -np.expm1(scores[..., 0] - logsumexp(scores, axis=-1))
    return np.where(active, probability, 0.0)
