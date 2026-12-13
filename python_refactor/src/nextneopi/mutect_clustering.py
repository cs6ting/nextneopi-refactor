"""Fit the beta-binomial allele-fraction mixture used by Mutect2 filtering."""

from math import fsum, log

import numpy as np
from scipy.special import betaln, digamma, expit, gammaln, logsumexp, xlog1py, xlogy


def log_binomial_coefficient(depth, alt):
    return gammaln(depth + 1) - gammaln(alt + 1) - gammaln(depth - alt + 1)


def log_binomial(depth, alt, fraction):
    return log_binomial_coefficient(depth, alt) + xlogy(alt, fraction) + xlog1py(depth - alt, -fraction)


def log_beta_binomial(depth, alt, alpha, beta):
    return log_binomial_coefficient(depth, alt) + betaln(alt + alpha, depth - alt + beta) - betaln(alpha, beta)


def error_probability(lod, log_prior):
    return expit(np.log(-np.expm1(log_prior)) - log_prior - lod)


def _narrow_cluster(mean):
    relative_sd = 0.01
    mean = min(mean, 1 - relative_sd)
    concentration = (1 - mean) / (mean * relative_sd ** 2) - 1
    return mean * concentration, (1 - mean) * concentration


def _peaks(fractions, density):
    peak_mass = best_value = best_fraction = 0.0
    peaks = []
    for i, (fraction, value) in enumerate(zip(fractions, density, strict=True)):
        previous_fraction = fractions[i - 1] if i else 0
        left = density[i - 1] if i else 0
        right = density[i + 1] if i + 1 < len(density) else 0
        peak_mass += (fraction - previous_fraction) * (left + value) / 2
        if value > best_value:
            best_fraction, best_value = fraction, value
        local_minimum = value <= min(left, right) and value < max(left, right)
        if (local_minimum and i) or i == len(density) - 1:
            peaks.append((best_fraction, peak_mass))
            peak_mass, best_fraction, best_value = 0.0, fraction, value
    return peaks


class SomaticMixture:
    def __init__(self, callable_sites: float):
        self.callable_sites = callable_sites
        self.log_priors = np.full(21, -7 * log(10))
        self.log_priors[10] = -6 * log(10)
        self.log_variant_vs_artifact = -log(10)
        self.long_indel_priors = {}
        self.shapes = [(1., 1.), (10., 1.)]
        self.log_weights = np.log([1.01, 0.01])
        self.initialized = False

    def prior(self, sizes):
        sizes = np.asarray(sizes, dtype=int)
        closest = np.clip(sizes, -10, 10)
        priors = self.log_priors[closest + 10] - (sizes == 0) * log(3)
        for size in np.unique(sizes[sizes != closest]):
            priors = np.where(sizes == size, self.long_indel_priors.setdefault(int(size), self.log_priors.min()), priors)
        return priors

    def cluster_likelihoods(self, depth, alt):
        return np.stack([log_beta_binomial(depth, alt, alpha, beta) + weight
                         for (alpha, beta), weight in zip(self.shapes, self.log_weights, strict=True)])

    def log_likelihood(self, depth, alt):
        return logsumexp(self.cluster_likelihoods(depth, alt), axis=0)

    def sequencing_error(self, depths, alt, lods, sizes):
        corrected = lods + self.log_likelihood(depths, alt) + np.log1p(depths)
        return error_probability(corrected, self.prior(sizes))

    def _somatic_probability(self, depth, alt, lod, sizes, artifact, nonsomatic):
        return (1 - artifact) * (1 - nonsomatic) * (1 - self.sequencing_error(depth, alt, lod, sizes))

    def _update(self, depth, alt, lod, sizes, artifact, nonsomatic, obvious, *, update_priors: bool):
        probability = self._somatic_probability(depth, alt, lod, sizes, artifact, nonsomatic)
        cluster_likelihoods = self.cluster_likelihoods(depth, alt)
        responsibilities = np.exp(cluster_likelihoods - logsumexp(cluster_likelihoods, axis=0)) * probability
        weights = responsibilities.sum(axis=1) + 1
        self.log_weights = np.log(weights / weights.sum())
        if update_priors:
            count = probability.sum()
            self.log_variant_vs_artifact = log((count + 1) / (count + obvious + artifact.sum() + 2))
            if self.callable_sites >= 1:
                for size in range(-10, 11):
                    ratio = probability[sizes == size].sum() / self.callable_sites
                    self.log_priors[size + 10] = log(max(ratio, 1e-9 if size else 1e-8))
        for i, (alpha, beta) in enumerate(self.shapes[:2]):
            for _ in range(10):
                for n, k, weight in zip(depth, alt, responsibilities[i], strict=True):
                    shared = digamma(alpha + beta) - digamma(alpha + beta + n)
                    alpha_gradient = digamma(alpha + k) - digamma(alpha) + shared
                    beta_gradient = digamma(beta + n - k) - digamma(beta) + shared
                    alpha = max(alpha + 0.01 * alpha_gradient * weight, 1)
                    beta = max(beta + 0.01 * beta_gradient * weight, 0.5)
            self.shapes[i] = (alpha, beta)
        for i in range(2, len(self.shapes)):
            weights = responsibilities[i]
            self.shapes[i] = _narrow_cluster((alt @ weights + .0001) / (depth @ weights + .0001))

    def _initialize(self, depth, alt, lod, sizes, artifact, nonsomatic, obvious):
        original_somatic = self._somatic_probability(depth, alt, lod, sizes, artifact, nonsomatic)
        if not len(depth) or original_somatic.sum() == 0:
            return
        prev_bic = -np.inf
        fractions = alt / np.maximum(depth, 1)
        order = np.argsort(fractions, kind="stable")
        for _ in range(5):
            somatic = self._somatic_probability(depth, alt, lod, sizes, artifact, nonsomatic)
            cumulative = np.cumsum(somatic[order])
            if cumulative[-1] <= 0:
                break
            step = fsum(somatic[order]) / 50
            if step == 0:
                break
            threshold = step
            fractions_at_quantiles = []
            for fraction, mass in zip(fractions[order], cumulative, strict=True):
                if mass > threshold:
                    fractions_at_quantiles.append(fraction)
                    while mass > threshold:
                        threshold += step
            quantiles = np.unique(fractions_at_quantiles)
            likelihoods = self.cluster_likelihoods(depth, alt)
            background = np.exp(likelihoods[0] - logsumexp(likelihoods, axis=0)) * original_somatic
            density = np.exp(log_binomial(depth[None, :], alt[None, :], quantiles[:, None])) @ (background * (depth + 1))
            peaks = _peaks(quantiles, density)
            if not peaks:
                break
            best, mass = max(peaks, key=lambda peak: peak[1])
            if best <= 0 or best < quantiles[min(5, len(quantiles) - 1)] or mass <= 0:
                break
            split = min(.9, mass / sum(mass for _, mass in peaks))
            old_weights = self.log_weights.copy()
            self.log_weights = np.r_[self.log_weights, old_weights[0] + log(split)]
            self.log_weights[0] = old_weights[0] + np.log1p(split)
            self.shapes.append(_narrow_cluster(best))
            for _ in range(5):
                self._update(depth, alt, lod, sizes, artifact, nonsomatic, obvious, update_priors=False)
            score = original_somatic @ self.log_likelihood(depth, alt)
            bic = score - 2 * len(self.shapes) * np.log(original_somatic.sum())
            if bic < prev_bic:
                self.shapes.pop()
                self.log_weights = old_weights
                break
            prev_bic = bic

    def fit(self, depths, alts, lods, sizes, artifact, nonsomatic):
        obvious = int(np.count_nonzero(artifact > .9))
        keep = (artifact <= .9) & (nonsomatic <= .9)
        # Cluster observations carry the combined non-sequencing error as well
        # as the separate artifact posterior, matching the model's training data.
        nonsequencing = 1 - (1 - artifact) * (1 - nonsomatic)
        data = tuple(np.asarray(values)[keep] for values in (depths, alts, lods, sizes, artifact, nonsequencing))
        if not self.initialized:
            self._initialize(*data, obvious)
            self.initialized = True
        for _ in range(5):
            self._update(*data, obvious, update_priors=True)
