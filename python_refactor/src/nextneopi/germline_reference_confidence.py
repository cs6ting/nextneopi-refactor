"""Combine SNP and indel evidence for a diploid hom-reference gVCF site."""

from dataclasses import dataclass

import numpy as np

from .diploid_genotypes import diploid_likelihoods


_INDEL_ERROR = 10 ** -4.5
_INDEL_SITE_LIKELIHOODS = np.asarray(diploid_likelihoods([
    [np.log10(1 - _INDEL_ERROR)], [-4.5],
]).log10)
_MAX_INDEL_DEPTH = 40


@dataclass(frozen=True)
class ReferenceConfidence:
    allelic_depth: tuple[int, int]
    phred: tuple[int, int, int]
    genotype_quality: int


def indel_reference_likelihoods(informative_reads: int) -> np.ndarray:
    if informative_reads < 0:
        raise ValueError("Indel-informative depth must be nonnegative")
    return min(informative_reads, _MAX_INDEL_DEPTH) * _INDEL_SITE_LIKELIHOODS


def reference_confidence(
    reference_matches, base_qualities, informative_indel_reads: int, *, minimum_base_quality: int = 6,
) -> ReferenceConfidence:
    """Score a site from usable reference/alternate base observations and indel-informative depth."""
    matches = np.asarray(reference_matches, dtype=bool)
    qualities = np.asarray(base_qualities, dtype=int)
    if matches.ndim != 1 or qualities.shape != matches.shape or not np.all((0 <= qualities) & (qualities <= 93)):
        raise ValueError("Expected one Phred base quality for each pileup observation")
    keep = qualities > minimum_base_quality
    matches = matches[keep]
    error = np.power(10.0, -qualities[keep] / 10.)
    correct = np.log10(1 - error)
    incorrect = np.log10(error / 3)
    snv = diploid_likelihoods((np.where(matches, correct, incorrect), np.where(matches, incorrect, correct)))
    snv_likelihoods = np.minimum(snv.log10, snv.log10[0])
    indel_likelihoods = indel_reference_likelihoods(informative_indel_reads)
    # Equal confidence keeps the indel vector, like the upstream first argument.
    chosen = indel_likelihoods if indel_likelihoods[0] - indel_likelihoods[1:].max() <= (
        snv_likelihoods[0] - snv_likelihoods[1:].max()
    ) else snv_likelihoods
    phred = tuple(np.floor((chosen[0] - chosen) * 10 + .5).astype(int).tolist())
    ref = int(matches.sum())
    return ReferenceConfidence((ref, len(matches) - ref), phred, min(phred[1:]))
