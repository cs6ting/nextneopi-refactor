"""Artifact probabilities used during Mutect2 filter calibration."""

from collections import defaultdict
from csv import DictReader
from dataclasses import dataclass
from io import TextIOWrapper
from math import log
from pathlib import Path
import tarfile

import numpy as np
from scipy.special import betainc, betaln, logsumexp
from scipy.stats import binom

from .contamination import bounded_minimum
from .mutect_clustering import error_probability, log_beta_binomial, log_binomial, log_binomial_coefficient
from .mutect_germline import germline_probability
from .read_orientation import _ALLELE_SHAPES, _BASES, _ORIENTATION_SHAPES, _STATES


def values(record, key, default=()):
    value = record.info[key] if key in record.info else None
    return value if isinstance(value, tuple) else default if value is None else (value,)


def population_frequencies(record):
    return np.power(10.0, -np.asarray(values(record, "POPAF", (np.inf,) * len(record.alts)), dtype=float))


def load_orientation_priors(path: Path | None) -> dict:
    tables = {}
    if path is None:
        return tables
    with tarfile.open(path, "r:gz") as archive:
        for member in archive:
            if not member.isfile() or not member.name.endswith(".orientation_priors"):
                continue
            with TextIOWrapper(archive.extractfile(member), encoding="utf-8") as stream:
                header = stream.readline().rstrip()
                sample = header.removeprefix("#<METADATA>SAMPLE=")
                tables[sample] = {row["context"]: np.asarray([float(row[state]) for state in _STATES])
                                  for row in DictReader(stream, delimiter="\t")}
    return tables


def orientation_probability(record, genotype, strongest, reference, priors) -> float:
    alt_sequence = record.alts[strongest]
    if (not priors or genotype["GT"] == (0, 0) or "F1R2" not in genotype or "F2R1" not in genotype
            or not all(len(alt) == len(record.ref) and set(alt) <= set("ACGT") for alt in record.alts)):
        return 0.0
    f1, f2 = genotype["F1R2"], genotype["F2R1"]
    if not f1 or not f2 or any(v is None for v in (*f1, *f2)):
        return 0.0
    first, second = f1[strongest + 1], f2[strongest + 1]
    alt_depth = first + second
    depth = f1[0] + f2[0] + alt_depth
    alpha, beta = _ALLELE_SHAPES.T
    likelihood = betaln(alt_depth + alpha, depth - alt_depth + beta) - betaln(alpha, beta)
    alpha, beta = _ORIENTATION_SHAPES.T
    likelihood += betaln(first + alpha, second + beta) - betaln(alpha, beta)
    result = 0.0
    for offset, alt in enumerate(alt_sequence):
        start = record.start + offset
        if start == 0:
            continue
        context = reference.fetch(record.contig, start - 1, start + 2).upper()
        prior = priors.get(context)
        if prior is None or alt == context[1]:
            continue
        f1_state = _BASES.index(alt)
        active = [f1_state, f1_state + 4, 9, 10, 11]
        with np.errstate(divide="ignore"):
            posterior = likelihood[active] + np.log(prior[active])
        if np.isfinite(posterior).any():
            result = max(result, float(np.exp(posterior[:2].max() - logsumexp(posterior))))
    return result


def strand_counts(record):
    if "AS_SB_TABLE" not in record.info:
        return ()
    table = record.info["AS_SB_TABLE"]
    text = ",".join(table) if isinstance(table, tuple) else table
    return tuple(tuple(int(value) for value in allele.split(",")) for allele in text.split("|"))


@dataclass
class StrandModel:
    alpha: float = 1.0
    beta: float = 20.0
    prior: float = 0.001

    def responsibilities(self, depth, alt, indel_size):
        forward, reverse = depth
        f_alt, r_alt = alt
        if f_alt + r_alt == 0 or indel_size > 4:
            return 0.0, 0.0
        seq_beta = 1000 if not indel_size else 5000 if indel_size < 3 else 50_000
        f_artifact = log_beta_binomial(forward, f_alt, self.alpha, self.beta)
        f_artifact += log_beta_binomial(reverse, r_alt, 1, seq_beta)
        r_artifact = log_beta_binomial(reverse, r_alt, self.alpha, self.beta)
        r_artifact += log_beta_binomial(forward, f_alt, 1, seq_beta)
        no_artifact = (log_binomial_coefficient(forward, f_alt) + log_binomial_coefficient(reverse, r_alt)
                       + betaln(f_alt + r_alt + 1, forward + reverse - f_alt - r_alt + 1))
        weighted = (f_artifact + log(self.prior / 2), r_artifact + log(self.prior / 2),
                    no_artifact + np.log1p(-self.prior))
        return tuple(np.exp(weighted[:2] - logsumexp(weighted)))

    def fit(self, steps):
        if not steps:
            return
        data = np.asarray(steps)
        probabilities = data[:, 4:6].sum(axis=1)
        selected = data[probabilities > .1]
        total_artifacts = probabilities[probabilities > .1].sum()
        self.prior = float((total_artifacts + 1) / (total_artifacts + 1001 + (1 - probabilities).sum()))
        if not len(selected):
            self.alpha, self.beta = 1.0, 20.0
            return
        depth = selected[:, :2]
        alt = selected[:, 2:4]
        weights = selected[:, 4:6]
        ratio = float(((alt * weights).sum() + 1) / ((depth * weights).sum() + 21))
        beta_over_alpha = 1 / ratio - 1

        def objective(alpha):
            return -(weights * log_beta_binomial(depth, alt, alpha, alpha * beta_over_alpha)).sum()

        self.alpha, _ = bounded_minimum(objective, .01, 100., 1., .01, 100)
        self.beta = beta_over_alpha * self.alpha


def normal_artifact(record, strongest, tumor_ad, normal_ad, artifact_prior) -> float:
    negative = values(record, "NALOD")
    if not negative:
        return 0.0
    normal_depth, tumor_depth = sum(normal_ad), sum(tumor_ad)
    normal_alt, tumor_alt = normal_ad[strongest + 1], tumor_ad[strongest + 1]
    normal_af = normal_alt / normal_depth if normal_depth else 0.0
    if tumor_depth and normal_af < .1 * (tumor_alt / tumor_depth):
        return 0.0
    base_quality = values(record, "MBQ", (30,))[0]
    if binom.sf(normal_alt - 1, normal_depth, 10 ** (-base_quality / 10)) < .001:
        return 1.0
    return float(error_probability(-negative[strongest] * log(10), artifact_prior))


def contamination_probability(depth, alt, population, fraction, somatic_likelihood, log_priors):
    fraction = min(max(fraction, 0), 1 - 1e-10)
    with np.errstate(divide="ignore"):
        single = np.logaddexp(np.log(2 * population * (1 - population)) + log_binomial(depth, alt, fraction / 2),
                              2 * np.log(population) + log_binomial(depth, alt, fraction))
    many = log_binomial(depth, alt, fraction * population)
    return error_probability(somatic_likelihood - np.maximum(single, many), log_priors)


def germline_artifact(record, strongest, tumor_ad, tumor_af, population, somatic_likelihood, log_prior):
    if population < 1e-10 or not sum(tumor_ad):
        return 0.0
    if population > 1 - 1e-10:
        return 1.0
    nlod = values(record, "NLOD")
    normal = -nlod[strongest] * log(10) if nlod else 0
    het = log_binomial(sum(tumor_ad), tumor_ad[strongest + 1], .5) - somatic_likelihood
    hom_alt = -np.inf if tumor_af[strongest] < .9 else 0.0
    return germline_probability(normal, het, hom_alt, population, log_prior)


def slippage_probability(record, tumor_ad, model, log_prior) -> float:
    repeats = values(record, "RPA")
    unit = values(record, "RU")
    if (len(repeats) < 2 or not unit or len(unit[0]) * repeats[0] < 8
            or abs(repeats[0] - repeats[1]) != 1):
        return 0.0
    value = betainc(tumor_ad[1] + 1, tumor_ad[0] + 1, .1)
    natural_lod = model.log_likelihood(sum(tumor_ad), sum(tumor_ad[1:]))
    return float(error_probability(natural_lod - log(value), log_prior)) if value else 0.0


def learn_haplotype_probabilities(rows):
    result = defaultdict(list)
    for key, start, error in rows:
        if key is not None:
            result[key].append((start, error))
    return result
