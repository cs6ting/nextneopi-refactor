"""Diploid and paired-somatic models for Manta fragment evidence."""

from dataclasses import dataclass
from math import exp, floor, inf, log, log10, log1p, prod

import numpy as np


@dataclass(frozen=True)
class SplitEvidence:
    evaluated: bool = False
    strict: bool = False
    permissive: bool = False
    log_likelihood: float = 0.


@dataclass(frozen=True)
class ReadEvidence:
    scanned: bool = False
    strict_anchor: bool = False
    permissive_anchor: bool = False


@dataclass(frozen=True)
class BreakendEvidence:
    pair_probability: float | None = None
    reads: tuple[SplitEvidence, SplitEvidence] = (SplitEvidence(), SplitEvidence())


@dataclass(frozen=True)
class FragmentEvidence:
    reads: tuple[ReadEvidence, ReadEvidence]
    ref: tuple[BreakendEvidence, BreakendEvidence]
    alt: tuple[BreakendEvidence, BreakendEvidence]


@dataclass(frozen=True)
class JunctionEvidence:
    # Samples are normal first and tumor last for paired-somatic calls.
    samples: tuple[tuple[FragmentEvidence, ...], ...]
    event_type: str
    size: int | None
    mq0_fraction: float = 0.
    exceeds_normal_depth: bool = False
    insertion_sequence_size: int = 0
    invalid_breakpoint_interval: bool = False

    @property
    def pair_weight(self) -> float:
        if self.event_type == "INS" and self.insertion_sequence_size >= 100:
            return _ramp(self.insertion_sequence_size, 100, 150)
        return _ramp(self.size, 300, 500) if self.event_type in ("INS", "DEL") else 1.

    def below(self, threshold: int) -> bool:
        return self.size is not None and (
            self.invalid_breakpoint_interval or max(self.size - 1, self.insertion_sequence_size) < threshold)


@dataclass(frozen=True)
class SampleCall:
    genotype: tuple[int, int]
    quality: int
    likelihoods: tuple[int, int, int]
    filters: tuple[str, ...]


@dataclass(frozen=True)
class DiploidCall:
    quality: int
    samples: tuple[SampleCall, ...]
    filters: tuple[str, ...]


@dataclass(frozen=True)
class SomaticCall:
    score: int
    tier_scores: tuple[int, int]
    filters: tuple[str, ...]


def _ramp(size: int | None, low: int, high: int) -> float:
    return 1. if size is None else float(np.float32(min(1., max(0., (size - low) / (high - low)))))


def _pair_probability(breakends):
    return max((float(np.float32(bp.pair_probability)) for bp in breakends if bp.pair_probability is not None),
               default=0.)


def _logsum(left, right):
    high, low = max(left, right), min(left, right)
    if low == -inf:
        return high
    scaled = exp(low - high)
    return high + (log1p(scaled) if scaled < .01 else log(1 + scaled))


def _split_likelihood(ref, alt, index, tier2, ref_error, alt_error):
    reference = tuple(bp.reads[index] for bp in ref)
    alternate = tuple(bp.reads[index] for bp in alt)
    supported = tuple((r.permissive or a.permissive) if tier2 else (r.strict or a.strict)
                      for r, a in zip(reference, alternate, strict=True))
    if not any(supported) or not all(read.evaluated for read in reference + alternate):
        return None
    ref_log, alt_log = (max(float(np.float32(read.log_likelihood)) for read, use in zip(group, supported, strict=True) if use)
                        for group in (reference, alternate))
    ref_noise, alt_noise = log(ref_error), log(alt_error)
    ref_score = _logsum(log(1 - ref_error) + ref_log, alt_noise)
    alt_score = _logsum(log(1 - alt_error) + alt_log, ref_noise)
    if ref_score < alt_noise + .5 and alt_score < ref_noise + .5:
        return 0., 0.
    return ref_score, alt_score


def fragment_likelihood(fragment: FragmentEvidence, pair_weight: float, *, tier2: bool = False,
                        semi_mapped_weight: float = 0., ref_chimera: float = .001, alt_chimera: float = .001,
                        ref_mapping_error: float = 1e-6, alt_mapping_error: float = 1e-5):
    """Combine the fragment's pair evidence with at most one split read per allele."""
    anchors = tuple(read.permissive_anchor if tier2 else read.strict_anchor for read in fragment.reads)
    scanned = tuple(read.scanned for read in fragment.reads)
    pair_usable = any(a and s for a, s in zip(anchors, scanned, strict=True)) if tier2 else all(scanned) and any(anchors)
    has_pair = pair_usable and any(bp.pair_probability is not None for bp in fragment.ref + fragment.alt)
    pair = (0., 0.)
    if has_pair:
        ref, alt = _pair_probability(fragment.ref), _pair_probability(fragment.alt)
        weight = pair_weight if all(anchors) else pair_weight * (semi_mapped_weight if alt > ref else 0.)
        pair = (weight * log((1 - ref_chimera) * ref + alt_chimera),
                weight * log((1 - alt_chimera) * alt + ref_chimera))
    split = [value for index in range(2)
             if (value := _split_likelihood(fragment.ref, fragment.alt, index, tier2,
                                            ref_mapping_error, alt_mapping_error)) is not None]
    if not has_pair and not split:
        return None
    return tuple(p + max((read[i] for read in split), default=0.) for i, p in enumerate(pair))


def _log_fraction(fraction):
    return (log(1 - fraction) if fraction < 1 else -inf, log(fraction) if fraction > 0 else -inf)


_DIPLOID_FRACTIONS = tuple(tuple(float(np.float32(x)) for x in _log_fraction(f))
                           for f in (0., .5, float(np.float32(.99))))
_F32_1 = np.float32(1.)
_GERMLINE = np.float32(1e-5)
_HOM = _GERMLINE / np.float32(2.)
_SOMATIC = np.float32(1e-7)
_SMALL_NOISE, _LARGE_NOISE = np.float32(1e-9), np.float32(1e-10)
_DIPLOID_PRIOR = tuple(float(np.float32(log(p))) for p in (_F32_1 - _GERMLINE - _HOM, _GERMLINE, _HOM))


def _sample_likelihood(junctions, sample, log_fracs, **model):
    scores = [0.] * len(log_fracs)
    for junction in junctions:
        weight = junction.pair_weight
        for fragment in junction.samples[sample]:
            evidence = fragment_likelihood(fragment, weight, **model)
            if evidence is None:
                continue
            ref, alt = evidence
            for index, (ref_fraction, alt_fraction) in enumerate(log_fracs):
                scores[index] += _logsum(ref + ref_fraction, alt + alt_fraction)
    return scores


def _posterior(scores):
    best = max(range(len(scores)), key=scores.__getitem__)
    weights = [exp(score - scores[best]) for score in scores]
    scale = 1. / sum(weights)
    return best, tuple(weight * scale for weight in weights)


def _phred(probability):
    return floor(-10. * max(-307., log10(probability) if probability else -inf) + .5)


def _majority(junctions, predicate):
    return 2 * sum(map(predicate, junctions)) > len(junctions)


def _high_mq0(junction):
    return junction.below(1_000) and np.float32(junction.mq0_fraction) > np.float32(.4)


def _support(fragments, weight):
    """Return strict count per allele for frequency estimates and pair-support filtering."""
    split_counts = [0, 0]
    pair_counts = [0, 0]
    for fragment in fragments:
        if all(read.scanned and read.strict_anchor for read in fragment.reads):
            pair = [_pair_probability(bp) for bp in (fragment.ref, fragment.alt)]
            if total := np.float32(pair[0] + pair[1]):
                best = int(pair[1] > pair[0])
                if np.float32(pair[best]) / total > np.float32(.9):
                    pair_counts[best] += 1
        for index in range(2):
            ref = tuple(bp.reads[index] for bp in fragment.ref)
            alt = tuple(bp.reads[index] for bp in fragment.alt)
            supports = tuple(r.strict or a.strict for r, a in zip(ref, alt, strict=True))
            if not any(supports):
                continue
            scores = [max(np.float32(read.log_likelihood) for read, use in zip(breakends, supports, strict=True) if use)
                      for breakends in (ref, alt)]
            best = int(scores[1] > scores[0])
            smaller = np.float32(exp(float(scores[1 - best] - scores[best])))
            if np.float32(1.) / (smaller + np.float32(1.)) > np.float32(.999):
                split_counts[best] += 1
    counts = tuple(s + int(np.float32(weight) * np.float32(p)) for s, p in zip(split_counts, pair_counts, strict=True))
    return counts, pair_counts


def score_diploid(junctions: tuple[JunctionEvidence, ...], sample_count: int, extreme_fragment_size: int | None) -> DiploidCall:
    """Score normal-sample SV genotypes, QUAL and enabled VCF filters."""
    if not junctions or sample_count < 1:
        raise ValueError("Diploid scoring requires at least one junction and normal sample")
    samples = []
    ref_probabilities = []
    for index in range(sample_count):
        scores = _sample_likelihood(junctions, index, _DIPLOID_FRACTIONS)
        gt, posterior = _posterior([score + prior for score, prior in zip(scores, _DIPLOID_PRIOR, strict=True)])
        gq = min(999, _phred(sum(p for i, p in enumerate(posterior) if i != gt)))
        best = max(scores)
        likelihoods = tuple(min(999, floor(-10. * (score - best) / log(10.) + .5)) for score in scores)
        filters = tuple(label for applies, label in ((gt == 0, "HomRef"), (gq < 15, "MinGQ")) if applies)
        samples.append(SampleCall(((0, 0), (0, 1), (1, 1))[gt], gq, likelihoods, filters))
        ref_probabilities.append(posterior[0])

    def no_pair(junction):
        if extreme_fragment_size is None or junction.event_type == "INS" or junction.below(extreme_fragment_size):
            return False
        return not any(_support(fragments, junction.pair_weight)[1][1] for fragments in junction.samples[:sample_count])

    quality = min(999, _phred(prod(ref_probabilities)))
    filters = tuple(label for applies, label in (
        (_majority(junctions, lambda j: j.exceeds_normal_depth), "MaxDepth"),
        (_majority(junctions, _high_mq0), "MaxMQ0Frac"),
        (quality < 20, "MinQUAL"),
        (_majority(junctions, no_pair), "NoPairSupport"),
        (all(sample.filters for sample in samples), "SampleFT"),
    ) if applies)
    return DiploidCall(quality, tuple(samples), filters)


def score_somatic(junctions: tuple[JunctionEvidence, ...]) -> SomaticCall:
    """Score a paired normal and tumor with separate strict and permissive evidence."""
    if not junctions or any(len(junction.samples) != 2 for junction in junctions):
        raise ValueError("Somatic scoring requires a normal and a tumor at each junction")
    observed = [[0, 0], [0, 0]]
    for junction in junctions:
        for index, fragments in enumerate(junction.samples):
            (ref, alt), _ = _support(fragments, junction.pair_weight)
            observed[index][0] += ref
            observed[index][1] += alt
    ref_normal, alt_normal = observed[0]
    ref_tumor, alt_tumor = observed[1]
    somatic_fraction = alt_tumor / max(1, ref_tumor + alt_tumor)
    noise_fraction = (alt_normal + alt_tumor) / max(1, ref_normal + alt_normal + ref_tumor + alt_tumor)
    noise_weight = np.float32(max(_ramp(junction.size, 5_000, 10_000) for junction in junctions))
    noise = (_F32_1 - noise_weight) * _SMALL_NOISE + noise_weight * _LARGE_NOISE
    ref_prior = _F32_1 - (_SOMATIC + _LARGE_NOISE + _GERMLINE + _HOM)
    prior = tuple(float(np.float32(log(p))) for p in (ref_prior, _GERMLINE, _HOM, _SOMATIC, noise))
    normal_fracs = tuple(map(_log_fraction, (0., .5, 1., 0., noise_fraction)))
    tumor_fracs = tuple(map(_log_fraction, (0., .5, 1., somatic_fraction, noise_fraction)))
    _, normal_posterior = _posterior(_sample_likelihood(junctions, 0, _DIPLOID_FRACTIONS))
    normal_nonref = sum(normal_posterior[1:])
    chimera = 1e-4 if len(junctions) == 1 else 2e-5
    scores = [0, 0]
    for index in range(2):
        tier2 = bool(index)
        normal = _sample_likelihood(junctions, 0, normal_fracs, tier2=tier2, semi_mapped_weight=float(tier2),
                                    ref_chimera=chimera, alt_chimera=5e-6 if tier2 else chimera,
                                    alt_mapping_error=1e-6 if tier2 else 1e-4)
        tumor = _sample_likelihood(junctions, 1, tumor_fracs, tier2=tier2, ref_chimera=chimera,
                                   alt_chimera=chimera, alt_mapping_error=1e-4)
        _, posterior = _posterior([n + t + p for n, t, p in zip(normal, tumor, prior, strict=True)])
        nonsomatic = sum(p for gt, p in enumerate(posterior) if gt != 3)
        scores[index] = _phred(nonsomatic + normal_nonref - nonsomatic * normal_nonref)
        if scores[index] <= 0:
            break
    quality = min(scores)
    filters = tuple(label for applies, label in (
        (_majority(junctions, lambda j: j.exceeds_normal_depth), "MaxDepth"),
        (_majority(junctions, _high_mq0), "MaxMQ0Frac"),
        (quality < 30, "MinSomaticScore"),
    ) if applies)
    return SomaticCall(quality, tuple(scores), filters)
