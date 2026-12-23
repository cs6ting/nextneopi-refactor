"""Weight-free Strelka 2.9.10 somatic SNV and small-indel calling kernels.

Calls can optionally be scored with the published, read-only EVS model files.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from contextlib import nullcontext
from copy import copy
from dataclasses import asdict, dataclass, replace
from enum import IntEnum
from functools import lru_cache
from math import comb, exp, floor, inf, log, log10, log1p, sqrt
from pathlib import Path
from sys import float_info
from typing import Iterable, Iterator
import argparse
import json
from itertools import accumulate, chain, combinations

import numpy as np
import pysam

from .strelka_evs import EVSModel, fraction, indel_context, indel_repeat_unit, log_odds, rank_sum, strand_log_odds
from .strelka_indel_path import (
    IndelEdit, IndelPath, allele_posteriors, allele_scores, cigar_breakpoint_overlap, cigar_indel_edits, cigar_indel_observations,
    classify_support, compound_alt_paths, error_rates, is_candidate_support, mapped_path_score, mismatch_offsets,
    noncandidate_conflict_scores, normalize_input_cigar, paths_with_background, pileup_covers, pinned_path, read_grid,
    reliable_read_interval,
)
from .strelka_read_window import ReadWindow
from .strelka_snv_realign import _has_overlong_indel, _unroll_edges, realign_read


BASES = "ACGT"
# Cover a 150-base read and an indel up to 49 bases.
INDEL_REALIGN_CONTEXT = 200
BamInput = str | Path | pysam.AlignmentFile | ReadWindow
ReferenceInput = str | Path | pysam.FastaFile
GRID_FRACTIONS = np.asarray((0.0, 1.0, 0.5, *(i / 20 for i in range(1, 10)),
                             *(i / 20 for i in range(11, 20))), dtype=float)


class ReadTier(IntEnum):
    REJECTED = 0
    TIER2 = 1
    TIER1 = 2


@dataclass(frozen=True, slots=True)
class BaseObservation:
    base: str
    quality: int
    forward: bool = True
    read_position: int = 0


@dataclass(frozen=True)
class SampleCounts:
    depth: int
    filtered: int
    spanning_deletions: int
    submapped: int
    tier1: tuple[int, int, int, int]
    tier2: tuple[int, int, int, int]
    mapping: tuple[int, int, int] = (0, 0, 0)  # count, sum of squares, MAPQ zero


@dataclass(frozen=True)
class SomaticScore:
    quality: int
    quality_from_normal: int
    normal_type: str
    somatic_genotype: str
    max_state: int
    normal_alt: str
    tumor_alt: str
    tier: int = 1
    normal_type_tier: int = 1


@dataclass(frozen=True)
class SNVCall:
    chrom: str
    position: int
    ref: str
    alt: str
    score: SomaticScore
    normal: SampleCounts
    tumor: SampleCounts
    empirical_score: float | None = None
    evs_features: tuple[float, ...] = ()
    filters: tuple[str, ...] = ("NoEVS",)


@dataclass(frozen=True)
class IndelCandidate:
    chrom: str
    position: int
    ref: str
    alt: str


@dataclass(frozen=True)
class IndelSampleEvidence:
    depth: int
    tier2_depth: int
    ref: tuple[int, int]
    indel: tuple[int, int]
    other: tuple[int, int]
    log_likelihoods: tuple[tuple[float, float], ...]
    tier1_log_likelihoods: tuple[tuple[float, float], ...] = ()
    grids: tuple[tuple[float, ...], tuple[float, ...]] = ((), ())
    shared_error: float = 0.0
    ref_strands: tuple[int, int] = (0, 0)
    alt_strands: tuple[int, int] = (0, 0)
    rank: float = 0.0
    context: tuple[int, int, int, int] = (1, 1, 1, 1)
    mapping: tuple[int, int, int] = (0, 0, 0)
    window: tuple[float, float, float, float] | None = None
    competing_posteriors: tuple = ()


@dataclass(frozen=True)
class IndelCall:
    candidate: IndelCandidate
    score: SomaticScore
    normal: IndelSampleEvidence
    tumor: IndelSampleEvidence
    empirical_score: float | None = None
    evs_features: tuple[float, ...] = ()
    filters: tuple[str, ...] = ("NoEVS",)
    overlapping: bool = False


def _source(source, opener):
    return nullcontext(source) if isinstance(source, (opener, ReadWindow)) else opener(source)


def _raw_header(fasta: str | Path, kind: str, normal_name: str, tumor_name: str,
                report_features: bool, wgs: bool = False) -> pysam.VariantHeader:
    with pysam.FastaFile(fasta) as reference:
        return _header_for_reference(tuple(reference.references), tuple(reference.lengths), kind, normal_name,
                                     tumor_name, report_features, wgs)


@lru_cache(maxsize=8)
def _header_for_reference(references, lengths, kind, normal_name, tumor_name, report_features, wgs=False):
    header = pysam.VariantHeader()
    header.add_meta("source", "nextneopi-python-strelka")
    header.add_meta("source_version", "Strelka-2.9.10-design")
    for name, length in zip(references, lengths, strict=True):
        header.contigs.add(name, length=length)
    quality = "QSS" if kind == "snv" else "QSI"
    header.add_line(f'##INFO=<ID={quality},Number=1,Type=Integer,Description="Weight-free somatic quality">')
    header.add_line(f'##INFO=<ID=T{quality},Number=1,Type=Integer,Description="Evidence tier used for {quality}">')
    header.add_line('##INFO=<ID=NT,Number=1,Type=String,Description="Normal genotype class">')
    header.add_line(f'##INFO=<ID={quality}_NT,Number=1,Type=Integer,Description="Somatic quality conditional on NT">')
    header.add_line(f'##INFO=<ID=T{quality}_NT,Number=1,Type=Integer,Description="Evidence tier used for conditional quality">')
    header.add_line('##INFO=<ID=SGT,Number=1,Type=String,Description="Most likely somatic genotype">')
    header.add_line('##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic mutation">')
    header.add_line('##FILTER=<ID=NoEVS,Description="Published empirical scoring-model weights were not applied">')
    header.add_line('##FILTER=<ID=LowEVS,Description="Empirical variant score is below the model cutoff">')
    header.add_line('##FILTER=<ID=LowDepth,Description="Tier-1 depth is below two in at least one sample">')
    if wgs and kind == "indel":
        header.add_line('##FILTER=<ID=HighDepth,Description="Normal depth exceeds 3x the chromosome depth">')
    header.add_line('##INFO=<ID=SomaticEVS,Number=1,Type=Float,Description="Somatic empirical variant score">')
    if report_features:
        header.add_line('##INFO=<ID=EVSF,Number=10,Type=Float,Description="Features in published somatic EVS model order">')
    info = [("MQ", "Float", "RMS mapping quality"), ("MQ0", "Integer", "Total mapping quality zero reads")]
    if kind == "snv":
        info.extend((
            ("DP", "Integer", "Combined depth across samples"),
            ("ReadPosRankSum", "Float", "Wilcoxon read position z-score in tumor"),
            ("SNVSB", "Float", "Somatic SNV strand bias"),
        ))
    else:
        info.extend((
            ("RU", "String", "Smallest repeating unit of the indel sequence"),
            ("RC", "Integer", "Repeat count in the reference allele"),
            ("IC", "Integer", "Repeat count in the indel allele"),
            ("IHP", "Integer", "Interrupted homopolymer length"),
        ))
        header.add_line('##INFO=<ID=OVERLAP,Number=0,Type=Flag,Description="Somatic indel overlaps a second indel">')
    for identifier, type_name, description in info:
        header.add_line(f'##INFO=<ID={identifier},Number=1,Type={type_name},Description="{description}">')
    for identifier, number, description in (("DP", 1, "Tier-1 depth"), ("DP2", 1, "Tier-2 depth"),
                                             ("FDP", 1, "Filtered basecalls"), ("SDP", 1, "Spanning deletions"),
                                             ("SUBDP", 1, "Submapped reads")):
        header.add_line(f'##FORMAT=<ID={identifier},Number={number},Type=Integer,Description="{description}">')
    for identifier in ("AU", "CU", "GU", "TU", "TAR", "TIR", "TOR"):
        header.add_line(f'##FORMAT=<ID={identifier},Number=2,Type=Integer,Description="Tier-1,tier-2 allele counts">')
    if kind == "indel":
        for identifier, description in (("DP50", "Average tier-1 depth within 50 bases"),
                                        ("FDP50", "Average filtered tier-1 depth within 50 bases"),
                                        ("SUBDP50", "Average submapped depth within 50 bases"),
                                        ("BCN50", "Fraction of filtered basecalls within 50 bases")):
            header.add_line(f'##FORMAT=<ID={identifier},Number=1,Type=Float,Description="{description}">')
    header.add_sample(normal_name)
    header.add_sample(tumor_name)
    return header


def write_snv_vcf(path: str | Path, fasta: str | Path, calls: Iterable[SNVCall], *,
                  normal_name: str = "NORMAL", tumor_name: str = "TUMOR", report_features: bool = True) -> int:
    """Write somatic SNVs with optional EVS scores and filters."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with pysam.VariantFile(path, "wz" if path.suffix == ".gz" else "w",
                           header=_raw_header(fasta, "snv", normal_name, tumor_name, report_features)) as target:
        for call in calls:
            record = target.new_record(contig=call.chrom, start=call.position - 1, stop=call.position,
                                       alleles=(call.ref, call.alt))
            for value in call.filters:
                record.filter.add(value)
            record.info.update({"SOMATIC": True, "QSS": call.score.quality, "TQSS": call.score.tier,
                                "NT": call.score.normal_type, "QSS_NT": call.score.quality_from_normal,
                                "TQSS_NT": call.score.normal_type_tier, "SGT": call.score.somatic_genotype})
            if call.empirical_score is not None:
                mapped, _, zeros = map(sum, zip(call.normal.mapping, call.tumor.mapping, strict=True))
                record.info.update({
                    "DP": mapped, "MQ": _vcf_decimal(call.evs_features[3]), "MQ0": zeros,
                    "ReadPosRankSum": _vcf_decimal(call.evs_features[6]), "SNVSB": _vcf_decimal(call.evs_features[5]),
                    "SomaticEVS": _vcf_decimal(call.empirical_score),
                })
                if report_features:
                    record.info["EVSF"] = call.evs_features
            for name, sample in ((normal_name, call.normal), (tumor_name, call.tumor)):
                values = record.samples[name]
                values["DP"], values["FDP"], values["SDP"], values["SUBDP"] = (
                    sample.depth, sample.filtered, sample.spanning_deletions, sample.submapped)
                for index, key in enumerate(("AU", "CU", "GU", "TU")):
                    values[key] = sample.tier1[index], sample.tier2[index]
            target.write(record)
            count += 1
    if path.suffix == ".gz":
        pysam.tabix_index(str(path), preset="vcf", force=True)
    return count


def write_indel_vcf(path: str | Path, fasta: str | Path, calls: Iterable[IndelCall], *,
                    normal_name: str = "NORMAL", tumor_name: str = "TUMOR", report_features: bool = True,
                    wgs: bool = False) -> int:
    """Write indel evidence with optional EVS scores and filters."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with pysam.VariantFile(path, "wz" if path.suffix == ".gz" else "w",
                           header=_raw_header(fasta, "indel", normal_name, tumor_name, report_features, wgs)) as target:
        for call in calls:
            candidate = call.candidate
            record = target.new_record(contig=candidate.chrom, start=candidate.position - 1,
                                       stop=candidate.position - 1 + len(candidate.ref),
                                       alleles=(candidate.ref, candidate.alt))
            for value in call.filters:
                record.filter.add(value)
            record.info.update({"SOMATIC": True, "QSI": call.score.quality, "TQSI": call.score.tier,
                                "NT": call.score.normal_type, "QSI_NT": call.score.quality_from_normal,
                                "TQSI_NT": call.score.normal_type_tier, "SGT": call.score.somatic_genotype})
            if call.empirical_score is not None:
                mapped, squares, zeros = map(sum, zip(call.normal.mapping, call.tumor.mapping, strict=True))
                record.info.update({"MQ": _vcf_decimal(sqrt(fraction(squares, mapped))), "MQ0": zeros})
                edit = _candidate_edit(candidate)
                deleted = candidate.ref[-edit.deleted:].upper().encode() if edit.deleted else b""
                repeat = indel_repeat_unit(deleted, edit.inserted)
                alternate_count, homopolymer, reference_count, _ = call.tumor.context
                if repeat:
                    record.info.update({"RU": repeat.decode(), "RC": reference_count, "IC": alternate_count})
                record.info["IHP"] = homopolymer
                record.info["SomaticEVS"] = _vcf_decimal(call.empirical_score)
                if report_features:
                    record.info["EVSF"] = call.evs_features
            if call.overlapping:
                record.info["OVERLAP"] = True
            for name, sample in ((normal_name, call.normal), (tumor_name, call.tumor)):
                values = record.samples[name]
                values["DP"], values["DP2"] = sample.depth, sample.tier2_depth
                values["TAR"], values["TIR"], values["TOR"] = sample.ref, sample.indel, sample.other
                if sample.window is not None:
                    for field, value in zip(("DP50", "FDP50", "SUBDP50", "BCN50"), sample.window, strict=True):
                        values[field] = _vcf_decimal(value)
            target.write(record)
            count += 1
    if path.suffix == ".gz":
        pysam.tabix_index(str(path), preset="vcf", force=True)
    return count


def _vcf_decimal(value: float) -> float:
    return float(f"{value:.2f}")


def _read_bounds(sequence: bytes, reverse: bool) -> tuple[int, int]:
    if reverse:
        return len(sequence) - len(sequence.lstrip(b"N")), len(sequence)
    return 0, len(sequence.rstrip(b"N"))


def _mismatch_density(read, reference: pysam.FastaFile, flank: int = 20, *,
                      sequence: bytes | None = None, target: bytes | None = None) -> tuple[int, ...]:
    if sequence is None:
        sequence = read.query_sequence.upper().encode()
    if target is None:
        target = reference.fetch(read.reference_name, read.reference_start, read.reference_end).upper().encode()
    cigar = read.cigartuples or ()
    if len(cigar) == 1 and cigar[0][0] in (0, 7, 8) and sequence == target:
        return (0,) * len(sequence)
    begin, end = _read_bounds(sequence, read.is_reverse)
    bins = max(1, len(sequence) - 2 * flank)
    delta = [0] * (bins + 1)

    def add(position: int, length: int) -> None:
        delta[min(bins, max(0, position - 2 * flank))] += 1
        delta[min(bins, position + length)] -= 1

    matches = [index for index, (op, _) in enumerate(cigar) if op in (0, 7, 8)]
    if not matches:
        return (0,) * len(sequence)
    query = offset = 0
    for index, (op, length) in enumerate(cigar):
        if op in (0, 7, 8):
            left, right = max(begin, query), min(end, query + length)
            if left < right:
                observed, expected = sequence[left:right], target[offset + left - query:offset + right - query]
                if observed != expected:
                    for i in mismatch_offsets(observed, expected):
                        add(left + i, 1)
            query += length
            offset += length
        elif op in (1, 2) and matches[0] < index < matches[-1]:
            add(query, length if op == 1 else 0)
            if op == 1:
                query += length
            else:
                offset += length
        elif op in (1, 4):
            query += length
        elif op in (2, 3):
            offset += length
    density = tuple(accumulate(delta[:-1]))
    left = min(flank, len(sequence) - bins)
    return (density[0],) * left + density + (density[-1],) * (len(sequence) - bins - left)


@lru_cache(maxsize=2048)
def _tier_by_flag(flag, mapq):
    if flag & 0xF04:
        return ReadTier.REJECTED
    valid_pair = not flag & 0x1 or flag & 0xA == 0x2
    return ReadTier.TIER1 if mapq >= 20 and valid_pair else ReadTier.TIER2


def read_tier(read) -> ReadTier:
    """Classify a read using the Strelka 2.9.10 tier-1/tier-2 defaults."""
    flag = getattr(read, "flag", None)
    if flag is not None:
        return _tier_by_flag(flag, read.mapping_quality if not flag & 0xF04 else 0)
    if (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail
            or read.is_duplicate):
        return ReadTier.REJECTED
    singleton = read.is_paired and read.mate_is_unmapped
    anomalous = read.is_paired and not singleton and not read.is_proper_pair
    tier1 = read.mapping_quality >= 20 and not singleton and not anomalous
    return ReadTier.TIER1 if tier1 else ReadTier.TIER2


def _phred(error: float) -> int:
    log_probability = log10(error) if error > 0 else -inf
    return max(0, int(floor(-10 * max(float_info.min_10_exp, log_probability) + 0.5)))


@lru_cache(maxsize=8192)
def _mapped_quality(base_quality: int, mapq: int) -> int:
    if mapq > 80:
        return min(63, base_quality)
    base_error = 10 ** (-base_quality / 10)
    mapping_error = 10 ** (-max(5, mapq) / 10)
    return min(63, _phred((1 - mapping_error) * base_error + 0.75 * mapping_error))


def snv_likelihood_grid(observations: Iterable[BaseObservation], ref: str) -> np.ndarray:
    """Return natural-log likelihoods at Strelka's 21 allele fractions."""
    result = np.zeros(len(GRID_FRACTIONS), dtype=float)
    ref = ref.upper()
    counts = Counter((min(63, max(0, observation.quality)), observation.base.upper() == ref)
                     for observation in observations)
    for (quality, agrees), count in counts.items():
        result += count * _snv_log_probabilities(quality, agrees)
    return result


@lru_cache(maxsize=128)
def _snv_log_probabilities(quality: int, agrees: bool) -> np.ndarray:
    error = 10.0 ** (-quality / 10)
    ref, alt = (1 - error, error / 3) if agrees else (error / 3, 1 - error)
    tiny = np.finfo(float).tiny
    return np.asarray([log(max(ref * (1 - fraction) + alt * fraction, tiny)) for fraction in GRID_FRACTIONS])


_SNV_QUALITY_LOG_GRID = np.stack([_snv_log_probabilities(quality, agrees)
                                  for quality in range(64) for agrees in (False, True)])


def _snv_scoring_log_grid() -> np.ndarray:
    """Build the scoring table with the release's single-precision intermediates."""
    single = np.float32
    third = single(1 / 3)
    log_third = single(log(float(third)))
    log_half = single(log(0.5))
    increment = single(0.05)
    grid = np.empty((128, 21), dtype=single)
    for quality in range(64):
        probability = 10.0 ** (-quality / 10)
        error = single(probability)
        correct = single(1) - error
        other_base = error * third
        match = single(log1p(-probability)) if quality else single(-inf)
        mismatch = single(log(probability)) + log_third
        balanced = single(log(float(correct + other_base))) + log_half
        other, same = grid[quality * 2:quality * 2 + 2]
        same[0], same[10], same[20] = match, balanced, mismatch
        for index in range(1, 10):
            low = single(index) * increment
            high = single(1) - low
            same[index] = log(float(correct * high + other_base * low))
            same[20 - index] = log(float(correct * low + other_base * high))
        other[:] = same[::-1]
    return grid[:, np.rint(GRID_FRACTIONS * 20).astype(np.intp)]


_SNV_SCORING_LOG_GRID = _snv_scoring_log_grid()


def _candidate_snv_likelihood(observations: tuple[BaseObservation, ...], ref: str) -> np.ndarray:
    if not observations:
        return np.zeros(len(GRID_FRACTIONS), dtype=np.float32)
    encoded = np.fromiter((obs.quality * 2 + (obs.base == ref) for obs in observations),
                          dtype=np.intp, count=len(observations))
    # Strelka adds each read's contribution to the single-precision likelihood grid.
    return np.add.accumulate(_SNV_SCORING_LOG_GRID[encoded], axis=0)[-1]


def path_likelihood_grid(log_likelihoods: Iterable[tuple[float, float]]) -> np.ndarray:
    """Integrate reference/alternate read likelihoods over Strelka's fraction grid."""
    rows = np.asarray(tuple(log_likelihoods), dtype=float).reshape(-1, 2)
    with np.errstate(divide="ignore"):
        ref_weight = np.log1p(-GRID_FRACTIONS)
        alt_weight = np.log(GRID_FRACTIONS)
    return np.logaddexp(rows[:, :1] + ref_weight, rows[:, 1:] + alt_weight).sum(axis=0)


@lru_cache(maxsize=8)
def _log_prior(theta: float) -> np.ndarray:
    return np.asarray((log1p(-1.5 * theta), log(theta / 2), log(theta)), dtype=np.float32)


@lru_cache(maxsize=64)
def _somatic_prior_terms(shared_error_rate: float, contamination: float):
    states = []
    log_error_mod = np.float32(-log(20))
    log_shared_error = np.float32(log(shared_error_rate)) + log_error_mod
    log_shared_match = np.float32(log1p(-shared_error_rate))
    log_contaminated = log_error_mod + np.float32(log(0.5))
    for normal_genotype in range(3):
        for state in range(2):
            normal_indices, tumor_indices, priors = [], [], []
            for tumor_index, tumor_fraction in enumerate(GRID_FRACTIONS):
                contamination_allowed = np.float32(contamination) * np.float32(tumor_fraction) >= np.float32(0.05)
                for normal_index in range(21):
                    if state == 0:
                        if normal_index != tumor_index:
                            continue
                        prior = log_shared_match if normal_index == normal_genotype else log_shared_error
                    else:
                        if normal_index == tumor_index:
                            continue
                        if normal_genotype != 0:
                            if normal_index != normal_genotype:
                                continue
                            prior = log_error_mod
                        elif not contamination_allowed:
                            if normal_index != 0:
                                continue
                            prior = log_error_mod
                        else:
                            if normal_index not in (0, 3):
                                continue
                            prior = log_contaminated
                    normal_indices.append(normal_index)
                    tumor_indices.append(tumor_index)
                    priors.append(prior)
            states.append((np.asarray(normal_indices), np.asarray(tumor_indices), np.asarray(priors, dtype=float)))
    return tuple(states)


def _screen_somatic_indices(normal: np.ndarray, tumor: np.ndarray) -> np.ndarray:
    """Find observations with nonzero first-tier SNV quality."""
    normal = normal.astype(np.float32, copy=False)
    tumor = tumor.astype(np.float32, copy=False)
    genotype_prior = _log_prior(1e-3)
    state_priors = np.float32(log1p(-1e-4)), np.float32(log(1e-4))
    candidates = []
    for first in range(0, len(normal), 2048):
        left, right = normal[first:first + 2048], tumor[first:first + 2048]
        posterior = np.empty((len(left), 6))
        for index, (normal_indices, tumor_indices, priors) in enumerate(_somatic_prior_terms(5e-10, 0.15)):
            genotype, state = divmod(index, 2)
            terms = priors + left[:, normal_indices] + right[:, tumor_indices]
            posterior[:, index] = genotype_prior[genotype] + state_priors[state] + np.logaddexp.reduce(terms, axis=1)
        total = np.logaddexp.reduce(posterior, axis=1)
        non_somatic = np.exp(posterior[:, ::2] - total[:, None]).sum(axis=1)
        # Scalar Phred rounds half up; these are the only sites needing exact scores.
        candidates.extend(first + np.flatnonzero(non_somatic <= 10 ** -0.05 + 1e-12))
    return np.asarray(candidates, dtype=np.intp)


def somatic_grid_score(normal_likelihoods: Iterable[float], tumor_likelihoods: Iterable[float], *,
                        theta: float = 1e-3, somatic_rate: float = 1e-4,
                        shared_error_rate: float = 5e-10, contamination: float = 0.15,
                        normal_alt: str = "N", tumor_alt: str = "N", ref: str = "N") -> SomaticScore:
    """Port Strelka's weight-free ``calculate_result_set_grid`` posterior."""
    normal = np.asarray(normal_likelihoods if isinstance(normal_likelihoods, np.ndarray) else tuple(normal_likelihoods),
                        dtype=np.float32)
    tumor = np.asarray(tumor_likelihoods if isinstance(tumor_likelihoods, np.ndarray) else tuple(tumor_likelihoods),
                       dtype=np.float32)
    if normal.shape != (21,) or tumor.shape != (21,):
        raise ValueError("Strelka likelihood grids contain 21 states")
    genotype_prior = _log_prior(theta)
    state_priors = np.float32(log1p(-somatic_rate)), np.float32(log(somatic_rate))
    posterior = np.empty((3, 2), dtype=float)
    for index, (normal_indices, tumor_indices, priors) in enumerate(_somatic_prior_terms(shared_error_rate, contamination)):
        normal_genotype, state = divmod(index, 2)
        terms = priors + normal[normal_indices] + tumor[tumor_indices]
        terms_max = float(np.max(terms))
        if terms_max == -inf:
            posterior[normal_genotype, state] = -inf
            continue
        total = sum(exp(term - terms_max) for term in terms)
        prior = float(genotype_prior[normal_genotype] + state_priors[state])
        posterior[normal_genotype, state] = prior + terms_max + log(total)
    # Keep normalization on the same scale before the conditional Phred
    # complement. A direct unshifted log sum can erase errors at Q > 130.
    shifted = posterior - np.max(posterior)
    log_total = log(sum(exp(term) for term in shifted.ravel()))
    probabilities = tuple(exp(term - log_total) for term in shifted.ravel())
    quality = _phred(sum(probabilities[::2]))
    errors = [1 - probability for probability in probabilities[1::2]]
    normal_type = min(range(3), key=errors.__getitem__)
    quality_from_normal = _phred(errors[normal_type])
    max_state = int(np.argmax(posterior))
    labels = ("ref", "hom", "het")
    genotype_normal = max_state // 2
    genotype_somatic = bool(max_state % 2)
    if genotype_normal == 0:
        left = ref * 2
        right = "".join(sorted((ref, tumor_alt))) if genotype_somatic else left
    elif genotype_normal == 1:
        left = normal_alt * 2
        right = ref * 2 if genotype_somatic else left
    else:
        left = "".join(sorted((ref, normal_alt)))
        right = ref * 2 if genotype_somatic else left
    return SomaticScore(quality, quality_from_normal, labels[normal_type], f"{left}->{right}",
                         max_state, normal_alt, tumor_alt)


def _read_key(read):
    return read.query_name, read.flag, read.reference_start, read.cigarstring, read.query_sequence


def _normalize_mapped_read(read, region, region_start):
    cigar = read.cigartuples
    if len(cigar or ()) == 1 and cigar[0][0] in (0, 7, 8):
        return read
    if not cigar or not any(op in (1, 2) for op, _ in cigar) or not read.query_sequence:
        return read
    start, normalized = normalize_input_cigar(read.reference_start, cigar, read.query_sequence.upper().encode(),
                                              region, region_start)
    if normalized == cigar and start == read.reference_start:
        return read
    aligned = copy(read)
    aligned.reference_start = start
    aligned.cigartuples = normalized
    return aligned


def _read_target_hits(read, positions):
    """Project only selected positions through the accepted BAM records' CIGARs."""
    ref = read.reference_start
    query = 0
    for operation, length in read.cigartuples or ():
        if operation in (0, 2, 7, 8):
            left = bisect_left(positions, ref)
            right = bisect_left(positions, ref + length, lo=left)
            for i in range(left, right):
                pos = positions[i]
                yield pos, None if operation == 2 else query + pos - ref
        if operation in (0, 2, 3, 7, 8):
            ref += length
        if operation in (0, 1, 4, 7, 8):
            query += length


@dataclass(slots=True)
class _ReadEvidence:
    tier: ReadTier
    sequence: bytes
    qualities: bytes
    forward: bool
    mapq: int
    bounds: tuple[int, int]
    mismatch_density: tuple[int, ...]


def _make_read_evidence(read, reference, tier, region_start, region):
    sequence = (read.query_sequence or "").upper().encode()
    qualities = read.query_qualities
    target = None
    if read.reference_end is not None:
        left, right = read.reference_start - region_start, read.reference_end - region_start
        if 0 <= left <= right <= len(region):
            target = region[left:right]
    return _ReadEvidence(tier, sequence, bytes(qualities) if qualities is not None else b"", not read.is_reverse,
                         read.mapping_quality, _read_bounds(sequence, read.is_reverse),
                         _mismatch_density(read, reference, sequence=sequence, target=target)
                         if sequence and qualities is not None else ())


_base_observation = lru_cache(maxsize=32768)(BaseObservation)


class _SiteEvidence:
    __slots__ = "tier1", "tier2", "counts1", "counts2", "spanning", "filtered", "mapped", "squares", "zeros"

    def __init__(self):
        self.tier1, self.tier2 = [], []
        self.counts1, self.counts2 = [0] * 4, [0] * 4
        self.spanning = self.filtered = self.mapped = self.squares = self.zeros = 0

    def add(self, read, query, metrics):
        if query is None:
            self.spanning += 1
            return
        first_tier = read.tier == ReadTier.TIER1
        if not read.sequence or not read.qualities:
            self.filtered += first_tier
            return
        if not read.bounds[0] <= query < read.bounds[1]:
            return
        if metrics:
            self.mapped += 1
            self.squares += read.mapq * read.mapq
            self.zeros += read.mapq == 0
        base_index = b"ACGT".find(read.sequence[query])
        mismatches = read.mismatch_density[query]
        if base_index < 0 or mismatches > 10:
            self.filtered += first_tier
            return
        observation = _base_observation(BASES[base_index], _mapped_quality(read.qualities[query], read.mapq),
                                        read.forward, query if metrics else 0)
        self.tier2.append(observation)
        self.counts2[base_index] += 1
        if first_tier:
            if mismatches <= 3:
                self.tier1.append(observation)
                self.counts1[base_index] += 1
            else:
                self.filtered += 1

    def finish(self):
        counts = SampleCounts(len(self.tier1) + self.filtered, self.filtered, self.spanning, 0,
                              tuple(self.counts1), tuple(self.counts2), (self.mapped, self.squares, self.zeros))
        return tuple(self.tier1), tuple(self.tier2), counts


def _targeted_evidence(bam, reference, chrom, start, end, positions, changes, metrics, *, metric_position=None):
    sites = defaultdict(_SiteEvidence)
    replaced, moved, _ = changes
    region_start = max(0, start - 512)
    region_end = min(reference.get_reference_length(chrom), end + 512)
    region = reference.fetch(chrom, region_start, region_end).upper().encode()
    for read in bam.fetch(chrom, start, end):
        tier = read_tier(read)
        if tier == ReadTier.REJECTED or (replaced and _read_key(read) in replaced):
            continue
        input_start = read.reference_start
        read = _normalize_mapped_read(read, region, region_start)
        # The small-variant pileup excludes alignments with oversized internal gaps.
        if (_has_overlong_indel(read.cigartuples or ())
                or (isinstance(bam, ReadWindow) and not bam.keeps_for_pileup(read, input_start))):
            continue
        hits = _read_target_hits(read, positions)
        first = next(hits, None)
        if first is None:
            continue
        evidence = _make_read_evidence(read, reference, tier, region_start, region)
        for position, query in chain((first,), hits):
            sites[position].add(evidence, query, metrics or position == metric_position)
    moved_reads = {}
    for position in positions:
        for read, query, _ in moved.get(position, ()):
            key = id(read)
            if key not in moved_reads:
                moved_reads[key] = _make_read_evidence(read, reference, read_tier(read), region_start, region)
            sites[position].add(moved_reads[key], query, metrics or position == metric_position)
    return {position: evidence.finish() for position, evidence in sites.items()}


_BASE_INDEX = bytes(b"ACGT".find(base) % 256 for base in range(256))
_TIER1_DENSITY = bytes(1 if value <= 3 else 0 for value in range(256))


@lru_cache(maxsize=256)
def _mapped_quality_translation(mapq: int) -> bytes:
    return bytes(_mapped_quality(quality, mapq) for quality in range(256))


def _at_most_three_mismatches(sequence, target):
    changes = mismatch_offsets(sequence, target)
    for _ in range(3):
        if next(changes, None) is None:
            return True
    return next(changes, None) is None


def _tier1_screen(bam, reference, chrom, start, end, positions, changes, ref_bases):
    """Accumulate Tier 1 qualities for the somatic grid in batches of CIGAR blocks."""
    points = np.asarray(positions, dtype=np.intp)
    ref_indices = np.frombuffer(ref_bases.encode().translate(_BASE_INDEX), dtype=np.uint8)[points - start]
    quality_counts = np.zeros((len(points), 128), dtype=np.uint32)
    base_counts = np.zeros((len(points), 4), dtype=np.uint32)
    if not len(points):
        return quality_counts @ _SNV_QUALITY_LOG_GRID, base_counts
    region_start = max(0, start - 512)
    region_end = min(reference.get_reference_length(chrom), end + 512)
    region = reference.fetch(chrom, region_start, region_end).upper().encode()
    replaced, moved, _ = changes
    blocks = []
    bases, qualities, valid = bytearray(), bytearray(), bytearray()

    def count_observations(site_indices, observed, quality):
        encoded = quality * 2 + (observed == ref_indices[site_indices])
        for counts, values in ((base_counts, observed), (quality_counts, encoded)):
            width = counts.shape[1]
            histogram = np.bincount(site_indices * width + values, minlength=counts.size)
            np.add(counts, histogram.reshape(counts.shape), out=counts, casting="unsafe")

    def count_blocks():
        if not blocks:
            return
        left, right, offset = np.asarray(blocks, dtype=np.intp).T
        begin, stop = np.searchsorted(points, left), np.searchsorted(points, right)
        lengths = stop - begin
        end_offsets = np.cumsum(lengths)
        indexes = np.repeat(begin + lengths - end_offsets, lengths) + np.arange(end_offsets[-1])
        query = points[indexes] + np.repeat(offset - left, lengths)
        observed = np.frombuffer(bases, dtype=np.uint8)[query]
        keep = (observed < 4) & np.frombuffer(valid, dtype=np.uint8)[query].astype(bool)
        quality = np.frombuffer(qualities, dtype=np.uint8)[query[keep]]
        count_observations(indexes[keep], observed[keep], quality)

    moved_starts = {key[2] for key in replaced}
    for read in bam.fetch(chrom, start, end):
        if read_tier(read) != ReadTier.TIER1:
            continue
        original = read
        input_start = read.reference_start
        cigar = read.cigartuples or ()
        if len(cigar) != 1 or cigar[0][0] not in (0, 7, 8):
            read = _normalize_mapped_read(read, region, region_start)
            cigar = read.cigartuples or ()
        # Use the normalized alignment: an indel can move the start.
        # No CIGAR block can project a base outside the reference span.
        stop = read.reference_end
        index = bisect_left(positions, read.reference_start)
        if stop is None or index == len(positions) or positions[index] >= stop:
            continue
        if input_start in moved_starts and _read_key(original) in replaced:
            continue
        if isinstance(bam, ReadWindow) and not bam.keeps_for_pileup(read, input_start):
            continue
        sequence = read.query_sequence
        qualities_buffer = read.query_qualities
        if not sequence or not qualities_buffer or read.reference_end is None:
            continue
        sequence = sequence.upper().encode()
        mapped = read.reference_start
        if len(cigar) > 2 and _has_overlong_indel(cigar):
            continue
        left, right = mapped - region_start, read.reference_end - region_start
        target = region[left:right] if 0 <= left <= right <= len(region) else None
        begin, stop = _read_bounds(sequence, read.is_reverse)
        # A Tier 1 window never rejects a base if the entire ungapped
        # alignment has at most three differences, even before end trimming.
        if (len(cigar) == 1 and cigar[0][0] in (0, 7, 8) and target is not None
                and len(sequence) == len(target)
                and (sequence == target or _at_most_three_mismatches(sequence, target))):
            if begin >= stop:
                continue
            blocks.append((mapped + begin, mapped + stop, len(bases) + begin))
            valid.extend(b"\1" * len(sequence))
        else:
            query = 0
            first_block = len(blocks)
            for op, length in cigar:
                if op in (0, 7, 8):
                    left, right = max(begin, query), min(stop, query + length)
                    if left < right:
                        blocks.append((mapped + left - query, mapped + right - query, len(bases) + left))
                if op in (0, 1, 4, 7, 8):
                    query += length
                if op in (0, 2, 3, 7, 8):
                    mapped += length
            if len(blocks) == first_block:
                continue
            density = _mismatch_density(read, reference, sequence=sequence, target=target)
            valid.extend(bytes(density).translate(_TIER1_DENSITY))
        bases.extend(sequence.translate(_BASE_INDEX))
        qualities.extend(bytes(qualities_buffer).translate(_mapped_quality_translation(read.mapping_quality)))
        if len(blocks) >= 4096:
            count_blocks()
            blocks.clear()
            bases.clear()
            qualities.clear()
            valid.clear()
    count_blocks()
    moved_reads = {}
    for index, position in enumerate(points):
        for read, query, _ in moved.get(position, ()):
            if query is None or read_tier(read) != ReadTier.TIER1:
                continue
            key = id(read)
            if key not in moved_reads:
                moved_reads[key] = _make_read_evidence(read, reference, ReadTier.TIER1, region_start, region)
            evidence = moved_reads[key]
            if (not evidence.qualities or not evidence.bounds[0] <= query < evidence.bounds[1]
                    or evidence.mismatch_density[query] > 3):
                continue
            observed = _BASE_INDEX[evidence.sequence[query]]
            if observed < 4:
                quality = _mapped_quality(evidence.qualities[query], evidence.mapq)
                base_counts[index, observed] += 1
                quality_counts[index, quality * 2 + (observed == ref_indices[index])] += 1
    return quality_counts @ _SNV_QUALITY_LOG_GRID, base_counts


def _realigned_snv_columns(bam, reference, chrom, start, end, edits, targets, *, snv_pileup=False):
    replaced, moved, alternate = set(), defaultdict(list), set()
    if not edits:
        return replaced, moved, alternate
    length = reference.get_reference_length(chrom)
    first, last = max(0, min(start, edits[0].start) - 512), min(length, max(end, edits[-1].end) + 512)
    ref = reference.fetch(chrom, first, last).upper().encode()
    starts = [edit.start for edit in edits]
    target_starts = [left for left, _ in targets]
    fetch_start, fetch_end = max(0, start - 150), min(length, end + 150)
    alignments = None
    span_history = bam.span_history if snv_pileup and isinstance(bam, ReadWindow) else None
    if isinstance(bam, ReadWindow) and bam.chrom == chrom and bam.start <= fetch_start <= fetch_end <= bam.end:
        alignments = bam.realignments
    for read in bam.fetch(chrom, fetch_start, fetch_end):
        if read_tier(read) == ReadTier.REJECTED or read.query_sequence is None:
            continue
        read_start = read.reference_start - read.query_alignment_start
        read_end = read.reference_end + read.query_length - read.query_alignment_end
        lo = bisect_left(starts, read_start - 49)
        hi = bisect_left(starts, read_end + 49)
        if lo == hi or read.query_qualities is None:
            continue
        # A single aligned operation has the same unrolled endpoints as
        # realign_read's read-length zone. If no edit reaches that zone the
        # realigner would return None before computing its first score.
        cigar = read.cigartuples
        if (len(cigar or ()) == 1 and cigar[0][0] in (0, 7, 8) and cigar[0][1] == read.query_length
                and not any(edit.start < read_end and edit.end > read_start for edit in edits[lo:hi])):
            continue
        left = max(0, min(read_start, edits[lo].start) - 49)
        right = min(length, max(read_end, max(edit.end for edit in edits[lo:hi])) + 49)
        haplotype = ref[left-first:right-first] if first <= left <= right <= last else reference.fetch(
            chrom, left, right).upper().encode()
        candidates = tuple(edits[lo:hi])
        # Each cached BAM record stays alive for the batch. The reference
        # slice and candidates may differ between downstream indel windows.
        key = (id(read), haplotype, left, candidates, snv_pileup) if alignments is not None else None
        if key is not None and key in alignments:
            aligned = alignments[key]
        else:
            normalized = _normalize_mapped_read(read, haplotype, left)
            aligned = None
            if not isinstance(bam, ReadWindow) or bam.keeps_for_pileup(normalized, read.reference_start):
                bounds = span_history.realignment_range(read) if span_history is not None else None
                aligned = realign_read(normalized, haplotype, left, candidates, include_compound_pins=snv_pileup,
                                       realignment_range=bounds)
            if key is not None:
                alignments[key] = aligned
        if aligned is None:
            continue
        replaced.add(_read_key(read))
        if span_history is not None and not span_history.accepts(read, aligned):
            continue
        bases = aligned.query_sequence.upper()
        cigar = aligned.cigartuples
        if len(cigar) == 1 and cigar[0][0] in (0, 7, 8) and len(bases) == cigar[0][1]:
            # Intersect a gap-free alignment with whole target intervals.
            # The generic path below retains the last-start rule for overlaps.
            origin = aligned.reference_start
            lo, hi = max(start, origin), min(end, origin + len(bases))
            i = max(0, bisect_right(target_starts, lo) - 1)
            while i < len(targets) and targets[i][0] < hi:
                left, right = targets[i]
                if i + 1 < len(targets):
                    right = min(right, targets[i + 1][0])
                for position in range(max(lo, left), min(hi, right)):
                    query = position - origin
                    moved[position].append((aligned, query, False))
                    if bases[query] in BASES and ord(bases[query]) != ref[position-first]:
                        alternate.add(position)
                i += 1
            continue
        for query, position in aligned.get_aligned_pairs():
            if position is None or not start <= position < end:
                continue
            idx = bisect_right(target_starts, position) - 1
            if idx < 0 or position >= targets[idx][1]:
                continue
            moved[position].append((aligned, query, query is None))
            if query is not None and bases[query] in BASES and ord(bases[query]) != ref[position-first]:
                alternate.add(position)
    return replaced, moved, alternate


def call_snvs(normal_bam: BamInput, tumor_bam: BamInput, fasta: ReferenceInput, chrom: str,
              start: int, end: int, *, evs_model: EVSModel | None = None,
              positions: set[int] | None = None, indel_candidates: tuple[IndelCandidate, ...] = (),
              targets: list[tuple[int, int]] | None = None, chromosome_depth: float | None = None) -> Iterator[SNVCall]:
    """Call raw somatic SNVs in one zero-based half-open interval."""
    with (_source(normal_bam, pysam.AlignmentFile) as normal,
          _source(tumor_bam, pysam.AlignmentFile) as tumor,
          _source(fasta, pysam.FastaFile) as reference):
        edits = sorted({_candidate_edit(item) for item in indel_candidates
                        if item.chrom == chrom and max(len(item.ref), len(item.alt)) <= 50})
        snv_targets = targets if targets is not None else [(start, end)]
        overrides = [_realigned_snv_columns(bam, reference, chrom, start, end, edits, snv_targets, snv_pileup=True)
                     for bam in (normal, tumor)]
        if positions is not None:
            positions = positions | overrides[0][2] | overrides[1][2]

        sites = range(start, end) if positions is None else sorted(pos for pos in positions if start <= pos < end)
        ref_bases = reference.fetch(chrom, start, end).upper()
        normal_screen, tumor_screen = (_tier1_screen(bam, reference, chrom, start, end, sites, changes, ref_bases)
                                       for bam, changes in zip((normal, tumor), overrides, strict=True))
        normal_grid, normal_counts = normal_screen
        tumor_grid, tumor_counts = tumor_screen
        site_array = np.asarray(sites, dtype=np.intp)
        ref_indices = np.frombuffer(ref_bases.encode().translate(_BASE_INDEX), dtype=np.uint8)[site_array - start]
        valid = np.flatnonzero(ref_indices < 4)
        ref_alleles = ref_indices[valid]
        observed_alt = (normal_counts[valid].sum(axis=1) != normal_counts[valid, ref_alleles]
                        ) | (tumor_counts[valid].sum(axis=1) != tumor_counts[valid, ref_alleles])
        valid = valid[observed_alt]
        positions = [sites[index] for index in valid[_screen_somatic_indices(normal_grid[valid], tumor_grid[valid])]]
        if not positions:
            return
        # Only sites passing the approximate screen need ordered scoring and EVS read metrics.
        normal_columns, tumor_columns = (_targeted_evidence(bam, reference, chrom, start, end, positions, changes,
                                                            evs_model is not None)
                                         for bam, changes in zip((normal, tumor), overrides, strict=True))
        for position in positions:
            ref = ref_bases[position - start]
            ref_index = BASES.index(ref)
            n1, n2, normal_counts = normal_columns.get(position, _empty_observations())
            t1, t2, tumor_counts = tumor_columns.get(position, _empty_observations())
            first = _score_snv_tier(n1, t1, normal_counts.tier1, tumor_counts.tier1, ref, ref_index)
            if not first.quality:
                continue
            second = _score_snv_tier(n2, t2, normal_counts.tier2, tumor_counts.tier2, ref, ref_index)
            if not second.quality:
                continue
            score = _select_tiers(first, second)
            alt = score.tumor_alt if score.tumor_alt != ref else score.normal_alt
            if alt == ref:
                continue
            call = SNVCall(chrom, position + 1, ref, alt, score, normal_counts, tumor_counts)
            if evs_model is not None:
                call = _apply_evs(call, evs_model, _snv_features(call, t1, t2, chromosome_depth))
            yield call


def _score_snv_tier(normal, tumor, normal_counts, tumor_counts, ref, ref_index):
    return somatic_grid_score(_candidate_snv_likelihood(normal, ref), _candidate_snv_likelihood(tumor, ref),
                              normal_alt=_most_frequent_alt(normal_counts, ref_index),
                              tumor_alt=_most_frequent_alt(tumor_counts, ref_index), ref=ref)


def _apply_evs(call, model: EVSModel, features: tuple[float, ...]):
    empirical_score = model.score(features, call.score.normal_type)
    return replace(call, empirical_score=empirical_score, evs_features=features,
                   filters=model.filters(empirical_score, call.normal.depth, call.tumor.depth))


def _strand_likelihood_table():
    single = np.float32
    phred = np.arange(64) * (-log(10.0) / 10)
    probabilities = np.exp(phred)
    error = probabilities.astype(single)[:, None]
    ratios = single(0.05) * np.arange(1, 10, dtype=single)
    correct, incorrect = 1 - error, error * single(1.0 / 3)
    ref = correct * (1 - ratios) + incorrect * ratios
    alt = correct * ratios + incorrect * (1 - ratios)
    ref, alt = np.log(ref.astype(float)), np.log(alt.astype(float))
    symmetric = np.stack((np.c_[alt, ref[:, ::-1]], np.c_[ref, alt[:, ::-1]]), axis=1)
    with np.errstate(divide="ignore"):
        off = np.stack((phred.astype(single) + single(log(1.0 / 3)),
                        np.log1p(-probabilities).astype(single)), axis=1)
    return symmetric.astype(single).reshape(128, 18), off.reshape(128)


_SNV_STRAND_SYMMETRIC, _SNV_STRAND_OFF = _strand_likelihood_table()


def _snv_strand_bias(observations, ref):
    if not observations:
        return 0.0
    # Strelka rounds each per-read accumulation to single precision before
    # subtracting the symmetric likelihood from the strand-specific one.
    encoded = np.fromiter((obs.quality * 2 + (obs.base == ref) for obs in observations),
                          dtype=np.intp, count=len(observations))
    strand = np.fromiter((obs.forward for obs in observations), dtype=bool, count=len(observations))[:, None]
    symmetric = _SNV_STRAND_SYMMETRIC[encoded]
    on, off = symmetric[:, :9], _SNV_STRAND_OFF[encoded, None]
    forward = np.add.accumulate(np.where(strand, on, off), axis=0)[-1]
    reverse = np.add.accumulate(np.where(strand, off, on), axis=0)[-1]
    symmetric_max = np.add.accumulate(symmetric, axis=0)[-1].max()
    hi, lo = np.maximum(forward, reverse), np.minimum(forward, reverse)
    with np.errstate(invalid="ignore"):
        exponent = np.exp(lo - hi)
    correction = np.where(exponent < np.float32(0.01), np.log1p(exponent), np.log(1 + exponent))
    strand_max = (hi + correction + np.float32(log(0.5))).max()
    return float(max(0.0, strand_max - symmetric_max))


def _snv_features(call: SNVCall, tier1, tier2, chromosome_depth=None) -> tuple[float, ...]:
    ref = call.ref
    normal, tumor = call.normal, call.tumor
    index = BASES.index(ref)
    nr, tr = normal.tier1[index], tumor.tier1[index]
    na, ta = sum(normal.tier1) - nr, sum(tumor.tier1) - tr
    count, squares, zeros = map(sum, zip(normal.mapping, tumor.mapping, strict=True))
    read_rank = rank_sum((obs.read_position for obs in tier1 if obs.base == ref),
                         (obs.read_position for obs in tier1 if obs.base != ref))
    selected = tier2 if call.score.normal_type_tier == 2 else tier1
    bias = _snv_strand_bias(selected, ref)
    relative_depth = 1.0 if chromosome_depth is None else fraction(normal.depth, chromosome_depth)
    return (call.score.quality_from_normal if call.score.normal_type == "ref" else 0, relative_depth,
            min(.5, fraction(ta, tr + ta)), sqrt(fraction(squares, count)), fraction(zeros, count), bias,
            read_rank, log_odds(nr, na, tr, ta), fraction(normal.filtered, normal.depth),
            fraction(tumor.filtered, tumor.depth))


def _select_tiers(first: SomaticScore, second: SomaticScore) -> SomaticScore:
    tier = 2 if first.quality > second.quality else 1
    normal_tier = 2 if first.quality_from_normal > second.quality_from_normal else 1
    selected = second if normal_tier == 2 else first
    conflict = first.normal_type != second.normal_type
    return replace(selected, quality=min(first.quality, second.quality), tier=tier,
                   normal_type_tier=normal_tier, normal_type="conflict" if conflict else selected.normal_type,
                   quality_from_normal=0 if conflict else selected.quality_from_normal)


def _most_frequent_alt(counts: tuple[int, int, int, int], ref_index: int) -> str:
    alt_index, highest_count = ref_index, 0
    for index, count in enumerate(counts):
        if index != ref_index and count > highest_count:
            alt_index, highest_count = index, count
    return BASES[alt_index]


@lru_cache(maxsize=1)
def _empty_observations():
    counts = SampleCounts(0, 0, 0, 0, (0, 0, 0, 0), (0, 0, 0, 0))
    return (), (), counts


def manta_candidates(path: str | Path | pysam.VariantFile, chrom: str | None = None, start: int | None = None,
                     end: int | None = None, *, reference: ReferenceInput | None = None) -> Iterator[IndelCandidate]:
    """Convert Manta VCF alleles to Strelka's primitive candidate indels."""
    with (_source(path, pysam.VariantFile) as source,
          _source(reference, pysam.FastaFile) if reference is not None else nullcontext() as fasta):
        if chrom is not None and chrom not in source.header.contigs:
            return
        records = source.fetch(chrom, start, end) if chrom is not None else source
        for record in records:
            if not record.alts:
                continue
            ref = record.ref.upper()
            for value in record.alts:
                alt = value.upper()
                if len(ref) == len(alt) or any(base not in BASES for base in alt):
                    continue
                width = min(len(ref), len(alt))
                suffix = 0
                while suffix < width and ref[-1 - suffix] == alt[-1 - suffix]:
                    suffix += 1
                prefix = 0
                while prefix < width - suffix and ref[prefix] == alt[prefix]:
                    prefix += 1
                deleted = ref[prefix:len(ref) - suffix]
                inserted = alt[prefix:len(alt) - suffix]
                # The original only promotes external primitive alleles to candidate status.
                if (deleted and inserted) or max(len(deleted), len(inserted)) > 49:
                    continue
                breakpoint = record.start + prefix
                if breakpoint == 0:
                    continue
                if prefix:
                    anchor = ref[prefix - 1]
                elif fasta is not None:
                    anchor = fasta.fetch(record.chrom, breakpoint - 1, breakpoint).upper()
                else:
                    yield IndelCandidate(record.chrom, record.pos, ref, alt)
                    continue
                yield IndelCandidate(record.chrom, breakpoint, anchor + deleted, anchor + inserted)


def discover_indels(normal_bam: BamInput, tumor_bam: BamInput, fasta: ReferenceInput,
                    chrom: str, start: int, end: int, *, minimum_reads: int | None = None,
                    max_candidate_depth: float | None = None) -> list[IndelCandidate]:
    """Collect primitive CIGAR indels whose tier-1 support exceeds the error background."""
    with _source(fasta, pysam.FastaFile) as reference:
        anchor = max(0, start - 249)
        limit = min(reference.get_reference_length(chrom), end + 249)
        sequence = reference.fetch(chrom, anchor, limit).upper().encode()
    edits = set()
    normal_depths = None
    for sample_index, sample in enumerate((normal_bam, tumor_bam)):
        support: Counter[IndelEdit] = Counter()
        depth_changes = [0] * (end - start + 1)
        normal_changes = [0] * (end - start + 1) if sample_index == 0 and max_candidate_depth else None
        with _source(sample, pysam.AlignmentFile) as bam:
            for read in bam.fetch(chrom, max(0, start - 49), limit):
                tier = read_tier(read)
                use_normal_depth = normal_changes is not None and tier != ReadTier.REJECTED
                if (tier != ReadTier.TIER1 and not use_normal_depth) or not read.query_sequence:
                    continue
                cigar = read.cigartuples or ()
                mapped = read.reference_start
                if not use_normal_depth and len(cigar) == 1 and cigar[0][0] in (0, 7, 8):
                    # Exactly one get_blocks() interval and no indel observations.
                    left, right = max(start, mapped), min(end, mapped + cigar[0][1])
                    if left < right:
                        depth_changes[left - start] += 1
                        depth_changes[right - start] -= 1
                    continue
                gapped = any(op in (1, 2) for op, _ in cigar)
                if gapped:
                    bases = read.query_sequence.upper().encode()
                    mapped, cigar = normalize_input_cigar(mapped, cigar, bases, sequence, anchor)
                    if isinstance(bam, ReadWindow) and not bam.accepts_input_start(read.reference_start, mapped):
                        continue
                if use_normal_depth:
                    cursor = mapped
                    for code, length in cigar:
                        if code in (0, 7, 8):
                            left, right = max(start, cursor), min(end, cursor + length)
                            if left < right:
                                normal_changes[left - start] += 1
                                normal_changes[right - start] -= 1
                        if code in (0, 2, 3, 7, 8):
                            cursor += length
                if tier != ReadTier.TIER1:
                    continue
                for block_start, block_end in read.get_blocks():
                    left, right = max(start, block_start), min(end, block_end)
                    if left < right:
                        depth_changes[left - start] += 1
                        depth_changes[right - start] -= 1
                if not gapped:
                    continue
                observed = [(edit, point) for edit, point in cigar_indel_observations(mapped, cigar, bases)
                            if anchor <= edit.start <= edit.end <= limit and not (edit.deleted and edit.inserted)]
                if not observed:
                    continue
                begin, stop = reliable_read_interval(bases, sequence, anchor, mapped, cigar)
                # Insertions longer than ten bases are eligible even in noisy read ends.
                local = {edit for edit, point in observed if len(edit.inserted) > 10
                         or (begin <= max(0, point - 1) and min(len(bases), point + 1 + len(edit.inserted)) <= stop)}
                support.update(edit for edit in local if start <= edit.start - 1 < end)
        depths = np.cumsum(depth_changes)
        if normal_changes is not None:
            normal_depths = np.cumsum(normal_changes)
        for edit, count in support.items():
            index = edit.start - 1 - start
            if normal_depths is not None and normal_depths[index] > max_candidate_depth:
                continue
            if minimum_reads is not None:
                if count >= minimum_reads:
                    edits.add(edit)
                continue
            cut = edit.start - anchor
            _, reverse_error = error_rates(sequence, cut, sequence[cut:cut + edit.deleted], edit.inserted)
            if is_candidate_support(count, int(depths[index]), reverse_error):
                edits.add(edit)
    candidates = []
    for edit in sorted(edits):
        index = edit.start - anchor - 1
        if index < 0:
            continue
        base = sequence[index:index + 1]
        deleted = sequence[index + 1:index + 1 + edit.deleted]
        candidates.append(IndelCandidate(chrom, edit.start, (base + deleted).decode(),
                                        (base + edit.inserted).decode()))
    return candidates


def _candidate_edit(candidate: IndelCandidate) -> IndelEdit:
    ref, alt = candidate.ref.upper().encode(), candidate.alt.upper().encode()
    shared_anchor = int(ref[:1] == alt[:1])
    return IndelEdit(candidate.position - 1 + shared_anchor, len(ref) - shared_anchor, alt[shared_anchor:])


def add_indel_window(call: IndelCall, normal, tumor, reference, competing: tuple[IndelCandidate, ...], *,
                     targets: list[tuple[int, int]] | None = None, evs_model: EVSModel | None = None,
                     max_chromosome_depth: float | None = None) -> IndelCall:
    """Measure anchor depth and the rolling window of reportable pileup positions."""
    chrom = call.candidate.chrom
    anchor = call.candidate.position - 1
    start, end = max(0, anchor - 49), min(reference.get_reference_length(chrom), anchor + 51)
    if targets:
        last = bisect_left(targets, end, key=lambda span: span[0]) - 1
        if last < 0:
            return call
        # Calls crossing a gap longer than 5 kb start a separate rolling window.
        end = min(end, targets[last][1])
        start = max(0, end - 100)
        first = bisect_right(targets, start, key=lambda span: span[1])
        if first == 0 or targets[first][0] - targets[first - 1][1] > 5000:
            start = max(start, targets[first][0])
        spans = tuple((max(start, left), min(end, right)) for left, right in targets[first:last + 1])
    else:
        spans = ((start, end),)
    positions = tuple(pos for left, right in spans
                      for pos, base in enumerate(reference.fetch(chrom, left, right).upper(), left) if base != "N")
    # Target gaps inside the window contribute zero depth. Ambiguous reference bases are omitted.
    denominator = end - start - sum(right - left for left, right in spans) + len(positions)
    query_positions = sorted({anchor, *positions})
    query_start, query_end = min(start, anchor), max(end, anchor + 1)
    edits = sorted({_candidate_edit(item) for item in competing if item.chrom == chrom})
    result = []
    for bam, evidence in ((normal, call.normal), (tumor, call.tumor)):
        changes = _realigned_snv_columns(bam, reference, chrom, query_start, query_end, edits, [(query_start, query_end)])
        summaries = _targeted_evidence(bam, reference, chrom, query_start, query_end, query_positions, changes, False,
                                       metric_position=anchor)
        locus = summaries.get(anchor, _empty_observations())[-1]
        counts = [summaries[pos][-1] for pos in positions if pos in summaries]
        used = fraction(sum(count.depth - count.filtered for count in counts), denominator)
        filtered = fraction(sum(count.filtered for count in counts), denominator)
        submapped = fraction(sum(count.submapped for count in counts), denominator)
        window = (used + filtered, filtered, submapped, fraction(int(filtered), int(used + filtered)))
        result.append(replace(evidence, depth=locus.depth, tier2_depth=locus.depth, mapping=locus.mapping,
                              window=window))
    filters = (evs_model.filters(call.empirical_score, result[0].depth, result[1].depth)
               if evs_model is not None and call.empirical_score is not None else call.filters)
    if max_chromosome_depth is not None and result[0].depth > max_chromosome_depth:
        filters = ("HighDepth", *(value for value in filters if value != "PASS"))
    return replace(call, normal=result[0], tumor=result[1], filters=filters)


def _indel_switch_limit(candidate_count: int, read_length: int) -> int:
    """Return the 2.9.10 switch limit from the density and candidate-path caps."""
    if candidate_count > read_length * .15:
        return 1
    path_count = 1 + 2 * candidate_count
    for exchanges in range(2, min(candidate_count, 5) + 1):
        path_count += (1 << exchanges) * comb(candidate_count, exchanges)
        if path_count > 5000:
            return exchanges - 1
    return min(5, max(1, candidate_count))


def _compatible_indel_paths(bases, qualities, reference, start, end, target, backgrounds, private, excluded_reference,
                            *, include_reference=True, target_only=None, observed=(), move_anchors=False,
                            allow_before_start=False, input_keys=(), alternative_keys=(), expand_clipped=False):
    """Evaluate local haplotypes containing compatible edits on either allele."""
    if (target.end < start and not allow_before_start) or target.start >= end:
        return None, None
    penalties = dict.fromkeys(backgrounds, 0.0)
    penalties.update((edit, log(1e-5)) for edit in private)
    # Pinning the alternate can reach events outside the input reference span.
    alternate_start = start if target_only is None else min(start, target_only.start)
    alternate_end = end if target_only is None else max(end, target_only.end)
    eligible = tuple(sorted(edit for edit in penalties if edit.start < alternate_end and edit.end > alternate_start))
    # The release reduces its search to single toggles at high indel density.
    pairs = combinations(eligible, 2) if len(eligible) <= min(16, len(bases) * .15) else ()
    groups = chain(((edit,) for edit in eligible), (pair for pair in pairs if not pair[0].conflicts(pair[1])))
    eligible_set = set(eligible)
    observed = tuple(sorted(set(observed) & eligible_set))
    if len(observed) > 2 and not any(left.conflicts(right) for left, right in zip(observed, observed[1:])):
        # Keep the observed combination and try replacing a private repeat placement with the target.
        groups = chain(groups, (observed,))
        replaced = tuple(edit for edit in observed
                         if edit not in private or (edit.deleted, edit.inserted) != (target.deleted, target.inserted))
        if len(replaced) > 2 and replaced != observed:
            groups = chain(groups, (replaced,))
    if len(observed) == 3 or (len(observed) == 2 and any(edit in private for edit in observed)):
        # A known edit can complete the alignment while an observed private edit stays on the read.
        extensions = (tuple(sorted((*observed, edit))) for edit in eligible
                      if edit not in private and all(not edit.conflicts(other) for other in observed))
        groups = chain(groups, extensions)
    preferred_targets = tuple(edit for edit in eligible if target_only is not None and edit in observed and edit in backgrounds
                              and edit.start < target.start and edit.deleted == target.deleted
                              and edit.inserted == target.inserted)
    ref = alt = None
    reached_groups = {}
    alternate_anchors = {}
    reached_by_alternate = {}
    appended = []
    grown_groups = []
    outside = tuple(edit for edit in backgrounds if edit not in eligible_set)
    input_keys = frozenset(input_keys)
    longer_insertions = ()
    if include_reference and move_anchors and target.inserted:
        # The short repeat insertion may be a partial explanation of a
        # longer supported insertion in the clipped read.
        longer_insertions = tuple(edit for edit in backgrounds
                                  if len(edit.inserted) > len(target.inserted)
                                  and target.inserted in edit.inserted and edit.inserted in bases)
    if input_keys or longer_insertions or expand_clipped:
        input_candidates = {edit for edit in (*backgrounds, *alternative_keys, target)
                            if start < edit.end and edit.start < end}
        switch_limit = _indel_switch_limit(len(input_candidates | input_keys), len(bases))
    reference_replacements = set()
    if include_reference and target in input_keys and len(observed) >= 2:
        # Remove the observed target while retaining the other observed
        # edits, then allow up to two supported edits on the reference path.
        compatible = tuple(edit for edit in eligible if edit not in observed and edit not in private
                           and all(not edit.conflicts(kept) for kept in observed))
        for count in (1, 2):
            for additions in combinations(compatible, count):
                group = tuple(sorted((*observed, *additions)))
                if (len(input_keys.symmetric_difference(group)) <= switch_limit
                        and all(not left.conflicts(right) for left, right in zip(group, group[1:]))):
                    reference_replacements.add(group)
    for insertion in longer_insertions:
        companions = tuple(edit for edit in eligible if edit not in private and not edit.conflicts(insertion))
        for first, second in combinations(companions, 2):
            group = tuple(sorted((insertion, first, second)))
            if not first.conflicts(second) and len(input_keys.symmetric_difference(group)) <= switch_limit:
                reference_replacements.add(group)
    recovery_groups = []
    if expand_clipped:
        max_group_size = min(5, len(eligible), switch_limit + len(input_keys))
        for count in range(3, max_group_size + 1):
            for group in combinations(eligible, count):
                if any(left.conflicts(right) for left, right in zip(group, group[1:])):
                    continue
                reference_allowed = len(input_keys.symmetric_difference(group)) <= switch_limit
                alternate_allowed = len(input_keys.symmetric_difference((*group, target))) <= switch_limit
                if reference_allowed or alternate_allowed:
                    recovery_groups.append((group, reference_allowed, alternate_allowed))
    # A deletion spanning either original pin can use the opposite
    # endpoint established by a compatible reference path.
    target_crosses_pin = target.deleted and (target.start < start < target.end or target.start < end < target.end)
    for group, compare_reference, compare_alternate in chain(
            ((group, True, not expand_clipped or len(group) < 3) for group in groups),
            ((group, True, False) for group in sorted(reference_replacements)),
            recovery_groups,
            ((group, True, True) for group in appended),
            ((group, False, True) for group in grown_groups)):
        penalty = sum(penalties[edit] for edit in group)
        anchors = reached_by_alternate.get(group, reached_groups.get(group, ()))
        if (compare_reference and (include_reference or move_anchors) and group not in excluded_reference
                and (anchors or all(edit.start < end and edit.end > start for edit in group))):
            # Compare equally shaped edits with the other compound members held fixed.
            equivalent = []
            if include_reference and len(group) > 1:
                for i, edit in enumerate(group):
                    if ((edit not in private and target.start >= edit.start)
                            or (edit.deleted, edit.inserted) != (target.deleted, target.inserted)):
                        continue
                    counterpart = group[:i] + (target,) + group[i+1:]
                    if tuple(sorted(counterpart)) != counterpart:
                        continue
                    equivalent.extend(compound_alt_paths(bases, qualities, reference, start, end,
                                                         counterpart, penalty - penalties[edit]))
            paths = compound_alt_paths(bases, qualities, reference, start, end, group, penalty,
                                       other_anchors=anchors)
            # A single deletion can move a pinned endpoint past another
            # candidate. Only introduce candidates reached on that alignment.
            if outside and len(group) == 1 and group[0].deleted and len(eligible) <= min(16, len(bases) * .15):
                for edit in outside:
                    if group[0].conflicts(edit):
                        continue
                    reached = tuple((path.start, path.end) for path in paths
                                    if any(path.start < cut < path.end for cut in (edit.start, edit.end)))
                    if reached:
                        pair = tuple(sorted((*group, edit)))
                        reached_groups[pair] = reached
                        appended.append(pair)
            if move_anchors or target_crosses_pin or any(edit.start <= start < edit.end for edit in group):
                anchors = tuple((path.start, path.end) for path in paths
                                if path.start < target.start < path.end or path.start < target.end < path.end)
            for path in paths if include_reference else ():
                if (len(group) == 1 and target.start < group[0].start
                        and _equivalent_indel_path(target, group[0], target_only, path)):
                    continue
                if any(abs(path.score - other.score) <= log(10) for other in equivalent):
                    continue
                if ref is None or path.score > ref.score:
                    ref = path
        if not compare_alternate:
            continue
        compound = tuple(sorted((*group, target)))
        # A compound replacing the whole observed haplotype spends one switch
        # for each removed input edit as well as for each added edit.
        if (input_keys and len(compound) >= 3 and input_keys.isdisjoint(compound)
                and len(input_keys) + len(compound) > switch_limit):
            continue
        preferred_paths = []
        for preferred in preferred_targets:
            if any(preferred.conflicts(edit) for edit in group):
                continue
            equivalent = tuple(sorted((*group, preferred)))
            preferred_paths.extend(compound_alt_paths(bases, qualities, reference, start, end, equivalent, penalty,
                                                      other_anchors=anchors))
        terminal_target = compound[-1] == target and target.deleted and not target.inserted
        if move_anchors and len(group) > 1:
            # A clipped read can gain another edit after an earlier alternate
            # path moves a pin and reaches the edit's breakpoint.
            parent_anchors = ((path.start, path.end)
                              for edit in group
                              for path in alternate_anchors.get(tuple(other for other in group if other != edit), ())
                              if any(path.start < point < path.end for point in (edit.start, edit.end)))
            anchors = tuple(dict.fromkeys(chain(anchors, parent_anchors)))
        alt_placements = compound_alt_paths(bases, qualities, reference, start, end, compound, penalty,
                                            other_anchors=anchors, allow_terminal_deletion=terminal_target)
        if move_anchors:
            alternate_anchors[group] = alt_placements
        if expand_clipped and len(group) < 4:
            # The next edit can lie beyond the input interval. Only add it
            # from a real alternate placement that reaches a breakpoint.
            for edit in outside:
                if edit.conflicts(target) or any(edit.conflicts(prior) for prior in group):
                    continue
                expanded = tuple(sorted((*group, edit)))
                if len(input_keys.symmetric_difference((*expanded, target))) > switch_limit:
                    continue
                reached = tuple((path.start, path.end) for path in alt_placements
                                if any(path.start < point < path.end for point in (edit.start, edit.end)))
                if reached:
                    if expanded not in reached_by_alternate:
                        grown_groups.append(expanded)
                    previous = reached_by_alternate.get(expanded, ())
                    reached_by_alternate[expanded] = tuple(dict.fromkeys((*previous, *reached)))
        for path in alt_placements:
            if any(abs(path.score - preferred.score) <= log(10) for preferred in preferred_paths):
                continue
            left = path.query_offset(target.start - 1)
            right = path.query_offset(target.end)
            flank = max((min(query, len(bases) - query) for query in (left + 1, right) if query > 0), default=0)
            if (flank or terminal_target and path.overlap == 0) and (alt is None or path.score > alt.score):
                alt = replace(path, overlap=flank)
    return ref, alt


def _equivalent_indel_path(target, background, target_path, background_path):
    return (target_path is not None and background_path is not None
            and (target.deleted, target.inserted) == (background.deleted, background.inserted)
            and abs(target_path.score - background_path.score) <= log(10))


def indel_evidence(bam_path: BamInput, fasta: ReferenceInput, candidate: IndelCandidate,
                   *, minimum_breakpoint_flank: int = 5,
                   competing: tuple[IndelCandidate, ...] = (), metrics: bool = False,
                   buffer_left_extension: int = 0) -> IndelSampleEvidence:
    """Score a fixed candidate with reference and indel paths pinned at the read ends."""
    rows, tier1_rows = [], []
    counts = [[0, 0, 0], [0, 0, 0]]
    grids = np.zeros((2, len(GRID_FRACTIONS)))
    allele_support = [[0.0, 0.0, defaultdict(float)] for _ in range(2)]
    positions = ([], [])
    strands = ([0, 0], [0, 0])
    with _source(bam_path, pysam.AlignmentFile) as bam, _source(fasta, pysam.FastaFile) as reference:
        anchor = candidate.position - 1
        ref = candidate.ref.upper().encode()
        target = _candidate_edit(candidate)
        breakpoint, right = target.start, target.end
        deleted, inserted = ref[-target.deleted:] if target.deleted else b"", target.inserted
        contig_end = reference.get_reference_length(candidate.chrom)
        depth = 0
        mapped = squares = zeros = 0
        padding = max(len(deleted), len(inserted))
        # Fetch on the expanded range because a soft-clipped read may reach
        # the candidate even when its mapped interval is outside the window.
        reads = [read for read in bam.fetch(candidate.chrom, max(0, anchor - INDEL_REALIGN_CONTEXT),
                                           min(contig_end, right + INDEL_REALIGN_CONTEXT))
                 if read.reference_end is not None and read.query_sequence and read.query_qualities is not None
                 and read_tier(read) != ReadTier.REJECTED
                 and read.reference_start - read.query_alignment_start < right + 50
                 and read.reference_end + read.query_length - read.query_alignment_end > anchor - 49]
        lo = max(0, min([breakpoint - 16, *(r.reference_start - r.query_alignment_start for r in reads)]) - padding)
        hi = min(contig_end, max([right + 16, *(r.reference_end + r.query_length - r.query_alignment_end
                                                for r in reads)]) + padding)
        ref_hap = reference.fetch(candidate.chrom, lo, hi).upper().encode()
        cut = breakpoint - lo
        if ref_hap[anchor - lo:right - lo] != ref:
            raise ValueError(f"Indel REF disagrees with the FASTA at {candidate.chrom}:{candidate.position}")
        alt_hap = ref_hap[:cut] + inserted + ref_hap[cut + len(deleted):]
        ref_error, alt_error = error_rates(ref_hap, cut, deleted, inserted)
        normalized_target = target.left_normalize(ref_hap, lo)
        alternatives = set()
        backgrounds = set()
        nearby_edits = {target}
        for item in competing:
            if item.chrom != candidate.chrom:
                continue
            edit = _candidate_edit(item)
            if lo <= edit.start <= edit.end <= hi:
                nearby_edits.add(edit)
                edit = edit.left_normalize(ref_hap, lo)
                if edit != normalized_target and edit.conflicts(normalized_target):
                    alternatives.add(edit)
                elif edit != normalized_target:
                    backgrounds.add(edit)
        competing_paths = []
        for edit in sorted(alternatives):
            offset = edit.start - lo
            haplotype = ref_hap[:offset] + edit.inserted + ref_hap[offset + edit.deleted:]
            into_error, _ = error_rates(ref_hap, offset, ref_hap[offset:offset + edit.deleted], edit.inserted)
            competing_paths.append((offset, edit, haplotype, log(into_error)))
        local_backgrounds = tuple(replace(edit, start=edit.start - lo) for edit in sorted(backgrounds))
        local_alternatives = tuple(replace(edit, start=edit.start - lo) for edit in sorted(alternatives))
        local_target = IndelEdit(cut, len(deleted), inserted)
        local_edits = tuple(sorted(nearby_edits))
        breakpoints = (breakpoint, right)
        for read in reads:
            input_read = read
            input_start = read.reference_start
            read = _normalize_mapped_read(read, ref_hap, lo)
            if (_has_overlong_indel(read.cigartuples)
                    or (isinstance(bam, ReadWindow) and not bam.keeps_for_pileup(read, input_start))):
                continue
            tier = read_tier(read)
            unrolled_start = read.reference_start - read.query_alignment_start
            unrolled_end = read.reference_end + read.query_length - read.query_alignment_end
            # An earlier buffered deletion can admit candidate keys before
            # the winning alignment's first mapped reference base.
            left_admission = buffer_left_extension and right <= unrolled_start <= breakpoint + buffer_left_extension
            if not any(unrolled_start < point < unrolled_end for point in breakpoints):
                # Another intersecting candidate can initiate realignment. The
                # resulting paths may reach a target outside the input range.
                neighboring = any(unrolled_start < edit.start < unrolled_end or unrolled_start < edit.end < unrolled_end
                                  for edit in local_edits)
                # Scoring can retain a reference path beginning at a deletion's
                # right cut or a leading insertion on an ungapped input path.
                at_right_cut = target.deleted and unrolled_start == right
                at_leading_insertion = (
                    not target.deleted and unrolled_start == breakpoint
                    and (read.query_alignment_end < read.query_length
                         or all(op in (0, 7, 8) for op, _ in read.cigartuples))
                )
                # A buffered deletion outside the mapped range must still
                # be reachable by toggling a candidate on this particular read.
                at_scoring_edge = ((neighboring and (at_right_cut or at_leading_insertion
                                                     or (left_admission and not target.deleted)))
                                   or (at_right_cut and any(op in (1, 2) for op, _ in read.cigartuples)))
                if not at_scoring_edge:
                    # A change in the winning alignment's span does not make
                    # a conflicting edit reachable from the input alignment.
                    moved_read = (realign_read(read, ref_hap, lo, local_edits, required_edit=target)
                                  if neighboring else None)
                    if moved_read is not None:
                        read = moved_read
                    # The projection can represent a terminal insertion as a soft clip.
                    if moved_read is None or not any(
                        read.reference_start - read.query_alignment_start < point
                        < read.reference_end + read.query_length - read.query_alignment_end
                        for point in breakpoints
                    ):
                        # A read can cover the VCF anchor without reaching a
                        # breakpoint. Count it in depth, but not in support.
                        if any(left <= anchor < end for left, end in read.get_blocks()):
                            depth += tier == ReadTier.TIER1
                            if metrics:
                                mapped += 1
                                squares += read.mapping_quality ** 2
                                zeros += read.mapping_quality == 0
                        continue
            query_start, query_end = read.query_alignment_start, read.query_alignment_end
            bases = read.query_sequence.upper().encode()
            if query_start == query_end:
                continue
            qualities = bytes(read.query_qualities)
            clip = query_start, len(bases) - query_end
            start, end = read.reference_start - lo, read.reference_end - lo
            placements = [] if tier == ReadTier.TIER1 or metrics else None
            # Strelka's default candidate search starts with unrolled input soft clips.
            ref_path = pinned_path(bases, qualities, ref_hap, start, end, cut, 0, 0, clip=clip, placements=placements,
                                   retain_input_clips=False)
            # A deletion has two relevant breakpoints on the reference path.
            if deleted:
                right_ref = pinned_path(bases, qualities, ref_hap, start, end, cut + len(deleted), 0, 0,
                                        clip=clip, placements=placements, retain_input_clips=False)
                if right_ref and (ref_path is None or right_ref.score > ref_path.score):
                    ref_path = right_ref
            # A competing deletion can admit the input path from the buffered
            # interval after the cut, even when the read starts past the target.
            if ((start == local_target.end or left_admission)
                    and len(read.cigartuples) == 1 and read.cigartuples[0][0] in (0, 7, 8)):
                original_score = mapped_path_score(ref_hap, start, read.cigartuples, bases, qualities)
                if ref_path is None or original_score > ref_path.score:
                    ref_path = IndelPath(original_score, start, end, 0, cigar=tuple(read.cigartuples))
            # A deletion must stay in the left realignment buffer even when
            # the unrolled input starts before its first breakpoint.
            minimum_start = max(0, unrolled_start - lo - 48) if deleted else 0
            alt_path = pinned_path(bases, qualities, alt_hap, start, end, cut, len(deleted), len(inserted),
                                   clip=clip, placements=placements, retain_input_clips=False,
                                   minimum_start=minimum_start)
            noncandidate_path = None
            noncandidate_scores = None
            compatible_private = []
            observed_backgrounds = []
            excluded_reference = set()
            target_only = alt_path
            input_keys = ()
            if any(op in (1, 2) for op, _ in read.cigartuples):
                input_edits = tuple(cigar_indel_edits(read.reference_start, read.cigartuples, bases, keep_ambiguous=True))
                original_edits = {edit.left_normalize(ref_hap, lo) for edit in input_edits}
                input_keys = tuple(replace(edit, start=edit.start - lo) for edit in original_edits)
                alignment = _unroll_edges(start, read.cigartuples)
                original_start, original_cigar = alignment if alignment is not None else (start, tuple(read.cigartuples))
                original_end = original_start + sum(size for op, size in original_cigar if op in (0, 2, 3, 7, 8))
                valid_original = 0 <= original_start <= original_end <= len(ref_hap)
                known = backgrounds | alternatives | {normalized_target}
                unknown = original_edits - known
                conflicting = {edit for edit in unknown if edit.conflicts(normalized_target)}
                if valid_original and conflicting and not original_edits & (alternatives | {normalized_target}):
                    overlap = max(min(point - original_start, original_end - point) for point in (cut, local_target.end))
                    if overlap > 0:
                        path_score = mapped_path_score(ref_hap, original_start, original_cigar, bases, qualities)
                        path_score += len(unknown) * log(1e-5)
                        noncandidate_path = IndelPath(path_score, original_start, original_end, overlap,
                                                      cigar=original_cigar)
                        observed_error = max(error_rates(ref_hap, edit.start - lo,
                                                         ref_hap[edit.start - lo:edit.end - lo], edit.inserted)[0]
                                             for edit in conflicting)
                        noncandidate_scores = noncandidate_conflict_scores(path_score, observed_error, alt_error)
                        if len(unknown) == len(conflicting) == 1:
                            observed = next(iter(conflicting))
                            local_observed = replace(observed, start=observed.start - lo)
                            for background in local_backgrounds:
                                if (local_observed.conflicts(background)
                                        or background.end < original_start or background.start >= original_end):
                                    continue
                                _, path = paths_with_background(bases, qualities, ref_hap, start, end,
                                                                local_observed, background, clip, log(1e-5),
                                                                retain_input_clips=False)
                                if path is not None and path.score > noncandidate_path.score:
                                    noncandidate_path = path
                                    noncandidate_scores = noncandidate_conflict_scores(path.score, observed_error,
                                                                                      alt_error)
                for edit in input_edits:
                    normalized = edit.left_normalize(ref_hap, lo)
                    if edit.conflicts(target) or normalized.conflicts(normalized_target):
                        continue
                    if not (start <= edit.start - lo <= edit.end - lo <= end):
                        continue
                    # A read-private edit can remain on both compatible paths,
                    # with a likelihood penalty for the noncandidate event.
                    local_edit = replace(edit, start=edit.start - lo)
                    if normalized not in backgrounds:
                        compatible_private.append(local_edit)
                        observed_backgrounds.append(local_edit)
                    else:
                        observed_backgrounds.append(replace(normalized, start=normalized.start - lo))
                    ref_bg, alt_bg = paths_with_background(
                        bases, qualities, ref_hap, start, end, local_target,
                        local_edit, clip, 0.0 if normalized in backgrounds else log(1e-5),
                        retain_input_clips=False)
                    # Prefer a supported candidate, then the earlier breakpoint, for near-tied equivalent edits.
                    if ((normalized not in backgrounds or target.start < normalized.start)
                            and _equivalent_indel_path(target, normalized, target_only, ref_bg)):
                        excluded_reference.add((local_edit,))
                    elif ref_bg is not None and (ref_path is None or ref_bg.score > ref_path.score):
                        ref_path = ref_bg
                    if alt_bg is not None and (alt_path is None or alt_bg.score > alt_path.score):
                        observed_preferred = (valid_original and len(original_edits) == 2 and not unknown
                                              and any(rival.start < normalized_target.start
                                                      and rival.deleted == normalized_target.deleted
                                                      and rival.inserted == normalized_target.inserted
                                                      for rival in original_edits - {normalized}))
                        if observed_preferred:
                            observed_score = mapped_path_score(ref_hap, original_start, original_cigar, bases, qualities)
                            if abs(alt_bg.score - observed_score) <= log(10):
                                alt_bg = replace(alt_bg, score=-inf)
                        if alt_path is None or alt_bg.score > alt_path.score:
                            alt_path = alt_bg
                has_private_background = len(unknown) > 1 or any(b"N" in edit.inserted for edit in unknown)
                if (valid_original and (original_edits & (backgrounds | {normalized_target}) or has_private_background)
                        and not original_edits & alternatives and not conflicting):
                    # Retain the input alignment with all its compatible private indels.
                    original_overlap = cigar_breakpoint_overlap(original_start, original_cigar, cut, local_target.end)
                    if original_overlap >= minimum_breakpoint_flank:
                        original_score = mapped_path_score(ref_hap, original_start, original_cigar, bases, qualities)
                        original = IndelPath(original_score + len(unknown) * log(1e-5), original_start, original_end,
                                             original_overlap, cigar=original_cigar)
                        if normalized_target in original_edits:
                            if alt_path is None or original.score > alt_path.score:
                                alt_path = original
                        elif ref_path is None or original.score > ref_path.score:
                            equivalent = False
                            if has_private_background:
                                for edit in input_edits:
                                    normalized = edit.left_normalize(ref_hap, lo)
                                    if (normalized not in unknown or edit.deleted != local_target.deleted
                                            or edit.inserted != local_target.inserted):
                                        continue
                                    others = tuple(other for other in input_edits if other != edit)
                                    if any(target.conflicts(other) for other in others):
                                        continue
                                    counterpart = tuple(sorted((local_target,
                                        *(replace(other, start=other.start - lo) for other in others))))
                                    paths = compound_alt_paths(bases, qualities, ref_hap, original_start, original_end,
                                                               counterpart, (len(unknown) - 1) * log(1e-5))
                                    if any(abs(path.score - original.score) <= log(10) for path in paths):
                                        equivalent = True
                                        break
                            if not equivalent:
                                ref_path = original
            if local_backgrounds:
                shared_ref, shared_alt = _compatible_indel_paths(
                    bases, qualities, ref_hap, start - clip[0], end + clip[1], local_target, local_backgrounds,
                    compatible_private, excluded_reference, target_only=target_only,
                    observed=observed_backgrounds, move_anchors=any(clip), allow_before_start=left_admission,
                    input_keys=input_keys, alternative_keys=local_alternatives)
                if shared_ref is not None and (ref_path is None or shared_ref.score > ref_path.score):
                    ref_path = shared_ref
                if (shared_ref is not None and shared_ref.projection is not None and not shared_ref.background
                        and alt_path is not None and not alt_path.background):
                    _, _, rival_start, rival_deleted, rival_inserted = shared_ref.projection
                    rival = IndelEdit(rival_start, rival_deleted, inserted)
                    if (rival_start < local_target.start and rival_inserted == len(inserted)
                            and rival in local_backgrounds
                            and _equivalent_indel_path(local_target, rival, target_only, shared_ref)):
                        # Retain the breakpoint geometry while excluding the equivalent single-edit score.
                        alt_path = replace(alt_path, score=-inf)
                if shared_alt is not None and (alt_path is None or shared_alt.score > alt_path.score):
                    alt_path = shared_alt
                if deleted and len(local_backgrounds) >= 3:
                    left = input_read.reference_start - lo
                    right_pin = input_read.reference_end - lo
                    leading = input_read.query_alignment_start
                    trailing = input_read.query_length - input_read.query_alignment_end
                    clip_covers = any(left - leading < point <= left or right_pin <= point < right_pin + trailing
                                      for point in (local_target.start, local_target.end))
                    if clip_covers:
                        # Count switches from the BAM alignment. An admission
                        # realignment may already contain proposed edits.
                        raw_edits = cigar_indel_edits(input_read.reference_start, input_read.cigartuples, bases)
                        normalized_edits = (edit.left_normalize(ref_hap, lo) for edit in raw_edits)
                        raw_keys = tuple(replace(edit, start=edit.start - lo) for edit in normalized_edits)
                        recovered_ref, recovered_alt = _compatible_indel_paths(
                            bases, qualities, ref_hap, left - leading, right_pin + trailing, local_target,
                            local_backgrounds, compatible_private, excluded_reference, target_only=target_only,
                            observed=observed_backgrounds, move_anchors=True, allow_before_start=left_admission,
                            input_keys=raw_keys, alternative_keys=local_alternatives, expand_clipped=True)
                        if recovered_ref is not None and (ref_path is None or recovered_ref.score > ref_path.score):
                            ref_path = recovered_ref
                        if recovered_alt is not None and (alt_path is None or recovered_alt.score > alt_path.score):
                            alt_path = recovered_alt
            competitors = []
            for offset, edit, haplotype, into_error in competing_paths:
                path = pinned_path(bases, qualities, haplotype, start, end, offset,
                                   edit.deleted, len(edit.inserted), clip=clip, placements=placements,
                                   retain_input_clips=False)
                # A competing allele also needs the best compatible background
                # when another edit explains the rest of the same read.
                local_alternative = replace(edit, start=offset)
                known_backgrounds = tuple(bg for bg in local_backgrounds if not bg.conflicts(local_alternative))
                private_backgrounds = tuple(bg for bg in compatible_private if not bg.conflicts(local_alternative))
                if known_backgrounds or private_backgrounds:
                    _, with_background = _compatible_indel_paths(
                        bases, qualities, ref_hap, start - clip[0], end + clip[1], local_alternative,
                        known_backgrounds, private_backgrounds, (), include_reference=False, target_only=path,
                        observed=tuple(bg for bg in observed_backgrounds if not bg.conflicts(local_alternative)),
                        move_anchors=any(clip))
                    if with_background is not None and (path is None or with_background.score > path.score):
                        path = with_background
                if (path is not None and not path.background and edit.deleted and not edit.inserted
                        and ref_path is not None and ref_path.projection is not None and not ref_path.background):
                    _, _, ref_cut, ref_deleted, ref_inserted = ref_path.projection
                    earlier = IndelEdit(ref_cut, ref_deleted, b"")
                    if (not ref_inserted and ref_cut < offset and earlier in local_backgrounds
                            and _equivalent_indel_path(edit, earlier, path, ref_path)):
                        # A near-tied earlier candidate explains this reference read.
                        continue
                if (path is not None and alt_path is not None and target.start < edit.start
                        and alt_path.background and alt_path.background == path.background
                        and _equivalent_indel_path(target, edit, alt_path, path)):
                    # A shifted event with the same background is a placement of the same allele.
                    continue
                if path is not None:
                    competitors.append((path, into_error, edit))
            best_path = max((p for p in (ref_path, alt_path, noncandidate_path,
                                         *(path for path, _, _ in competitors)) if p is not None),
                            key=lambda p: p.score, default=None)
            if placements is not None:
                # Both depth columns use tier-1 bases from the realigned pileup.
                raw_depth = any(block_start <= anchor < block_end for block_start, block_end in read.get_blocks())
                if best_path is None:
                    has_base = raw_depth
                else:
                    placements.extend(p for p in (ref_path, alt_path, noncandidate_path) if p is not None)
                    has_base = pileup_covers(anchor - lo, best_path, placements)
                if has_base:
                    if tier == ReadTier.TIER1:
                        depth += 1
                    if metrics:
                        mapped += 1
                        squares += read.mapping_quality ** 2
                        zeros += read.mapping_quality == 0
            # Only alleles in the best alignment's reference interval are scored.
            if alt_path is None or best_path is None:
                continue
            if cut + len(deleted) < best_path.start:
                left = best_path.start
                if buffer_left_extension and best_path.projection is not None:
                    left -= max(0, best_path.query_offset(left) - best_path.projection[0])
                if left > cut + max(len(deleted), buffer_left_extension):
                    continue
            if cut >= best_path.end:
                # Terminal insertion bases extend the winning path's search range.
                # This also admits an alternate for which that path is reference evidence.
                last_query = best_path.query_offset(best_path.end - 1)
                trailing = len(bases) - 1 - last_query
                projected_insertion = (best_path.projection is not None and best_path.projection[-1] > 0
                                       and trailing <= best_path.projection[-1])
                terminal = not deleted and bool(inserted) and last_query >= 0 and (
                    (projected_insertion and cut < best_path.end + trailing)
                    or (best_path is alt_path and cut == best_path.end and trailing > 0)
                )
                if not terminal:
                    continue
            # A lone candidate ending at the start of an ungapped read
            # cannot trigger realignment from the original mapping.
            if cut + len(deleted) == start and len(read.cigartuples) == 1 and not (alternatives or backgrounds):
                continue
            # A start-pinned insertion cannot be introduced before the first
            # observed reference base. Internal gaps do not supply a left anchor.
            if (not deleted and start == cut == alt_path.start and not alt_path.background
                    and alt_path.projection == (0, cut, cut, 0, len(inserted))
                    and read.cigartuples[0][0] in (0, 7, 8)
                    and all(op in (0, 1, 2, 7, 8) for op, _ in read.cigartuples)):
                continue
            overlap = alt_path.overlap
            levels = (0, 1) if tier == ReadTier.TIER1 else (1,)
            if overlap < minimum_breakpoint_flank:
                if overlap > 0:
                    for level in levels:
                        counts[level][2] += 1
                continue
            scores = allele_scores(ref_path.score if ref_path else -inf, alt_path.score if alt_path else -inf,
                                   ref_error, alt_error)
            if noncandidate_scores is not None:
                scores = tuple(map(max, zip(scores, noncandidate_scores, strict=True)))
            # A conflicting path can still explain sequencing errors when
            # its own breakpoint evidence is insufficient to report it as
            # a separate allele on this read.
            supported_competitors = sorted(((path.score, edit) for path, _, edit in competitors
                                            if path.overlap >= minimum_breakpoint_flank), reverse=True)[:2]
            alternatives_scores = tuple(value for value, _ in supported_competitors)
            if competitors:
                ref_score = max(scores[0], *(path.score + penalty for path, penalty, _ in competitors))
                alt_score = max(scores[1], max(path.score for path, _, _ in competitors) + log(alt_error))
                scores = ref_score, alt_score
            genotype_scores = max(scores[0], *alternatives_scores) if alternatives_scores else scores[0], scores[1]
            called_bases = sum(base in b"ACGT" for base in bases)
            for level in levels:
                probabilities = allele_posteriors((*scores, *alternatives_scores), called_bases, bool(level))
                support = classify_support(probabilities)
                weights = allele_support[level]
                weights[0] += probabilities[0]
                weights[1] += probabilities[1]
                for (_, competing_edit), probability in zip(supported_competitors, probabilities[2:], strict=True):
                    weights[2][competing_edit] += probability
                counts[level][0 if support == 3 else support] += 1
                if metrics and level == 0 and support < 2:
                    strands[support][int(read.is_reverse)] += 1
                    if best_path is not None:
                        point = cut + len(deleted) if read.is_reverse else cut - 1
                        pos = best_path.read_position(point, len(bases), read.is_reverse)
                        positions[support].append(pos)
                grids[level] += read_grid(genotype_scores, GRID_FRACTIONS, len(read.query_sequence), called_bases,
                                          minimum_breakpoint_flank, len(deleted), len(inserted), bool(level))
            rows.append(scores)
            if tier == ReadTier.TIER1:
                tier1_rows.append(scores)
    competing_posteriors = tuple((r, a, tuple((e.start, e.deleted, e.inserted.decode(), v) for e, v in others.items()))
                                 for r, a, others in allele_support)
    return IndelSampleEvidence(depth, depth, *(tuple(pair) for pair in zip(*counts, strict=True)),
                               tuple(rows), tuple(tier1_rows), tuple(map(tuple, grids)), alt_error ** 2.2,
                               tuple(strands[0]), tuple(strands[1]), rank_sum(*positions),
                               indel_context(ref_hap, cut, deleted, inserted) if metrics else (1, 1, 1, 1),
                               (mapped, squares, zeros), competing_posteriors=competing_posteriors)


def _indel_allele_filter(normal, tumor) -> tuple[bool, bool]:
    normal_ref, normal_alt, normal_competitors = normal
    tumor_ref, tumor_alt, tumor_competitors = tumor
    scores = [(-(normal_alt + tumor_alt), -2, None), (-(normal_ref + tumor_ref), -1, None)]
    for index, (start, deleted, inserted, score) in enumerate((*normal_competitors, *tumor_competitors)):
        scores.append((-score, index, IndelEdit(start, deleted, inserted.encode())))
    scores.sort()
    while scores[0][2] is not None and scores[1][2] is not None and not scores[0][2].conflicts(scores[1][2]):
        del scores[1]
    first, second = scores[0][1], scores[1][1]
    if -2 not in (first, second):
        return False, False
    if len(scores) >= 3:
        top = scores[0][0] + scores[1][0]
        if top + scores[2][0] and top / (top + scores[2][0]) < 0.9:
            return False, False
    return True, -1 not in (first, second)


def _buffered_candidate_left_extension(normal_bam, tumor_bam, fasta, candidate):
    """Recover a preceding deletion spanning a candidate in either read buffer."""
    target = _candidate_edit(candidate)
    origin = target.start
    stop = target.end
    with _source(fasta, pysam.FastaFile) as ref:
        lo = max(0, origin - 160)
        hi = min(ref.get_reference_length(candidate.chrom), origin + 160)
        region = ref.fetch(candidate.chrom, lo, hi).upper().encode()
    for source in (normal_bam, tumor_bam):
        with _source(source, pysam.AlignmentFile) as bam:
            for read in bam.fetch(candidate.chrom, max(0, origin - 1), origin + 1):
                edits = read.cigartuples
                if not edits or not any(op == 2 and count <= 49 for op, count in edits):
                    continue
                if not read.query_sequence or read_tier(read) == ReadTier.REJECTED:
                    continue
                raw_start = read.reference_start
                read = _normalize_mapped_read(read, region, lo)
                if isinstance(bam, ReadWindow) and not bam.keeps_for_pileup(read, raw_start):
                    continue
                for edit in cigar_indel_edits(read.reference_start, read.cigartuples, read.query_sequence.upper().encode()):
                    if 0 < edit.deleted <= 49 and edit.start <= origin < edit.end:
                        stop = max(stop, edit.end)
    return stop - origin if stop > target.end else 0


def call_indel(normal_bam: BamInput, tumor_bam: BamInput, fasta: ReferenceInput,
               candidate: IndelCandidate, *, competing: tuple[IndelCandidate, ...] | None = None,
               evs_model: EVSModel | None = None) -> IndelCall | None:
    """Score one fixed Manta candidate without the empirical EVS model."""
    if competing is None:
        start = max(0, candidate.position - INDEL_REALIGN_CONTEXT)
        stop = candidate.position + len(candidate.ref) + INDEL_REALIGN_CONTEXT - 1
        competing = tuple(discover_indels(normal_bam, tumor_bam, fasta, candidate.chrom, start, stop))
    buffer_left_extension = _buffered_candidate_left_extension(normal_bam, tumor_bam, fasta, candidate)
    normal = indel_evidence(normal_bam, fasta, candidate, minimum_breakpoint_flank=1, competing=competing,
                            metrics=evs_model is not None, buffer_left_extension=buffer_left_extension)
    tumor = indel_evidence(tumor_bam, fasta, candidate, minimum_breakpoint_flank=5, competing=competing,
                           metrics=evs_model is not None, buffer_left_extension=buffer_left_extension)
    if not normal.log_likelihoods and not tumor.log_likelihoods:
        return None
    allele_filters = tuple(_indel_allele_filter(n, t) for n, t in
                           zip(normal.competing_posteriors, tumor.competing_posteriors, strict=True))
    if not all(accepted for accepted, _ in allele_filters):
        return None
    scores = []
    for normal_grid, tumor_grid in zip(normal.grids, tumor.grids, strict=True):
        scores.append(somatic_grid_score(normal_grid, tumor_grid, theta=1e-4, somatic_rate=1e-6,
                                         shared_error_rate=tumor.shared_error,
                                         ref="R", normal_alt="I", tumor_alt="I"))
    score = _select_tiers(*scores)
    normal_state, somatic_state = divmod(score.max_state, 2)
    label = ("ref", "hom", "het")[normal_state]
    tumor_label = (("het" if normal_state == 0 else "ref") if somatic_state else label)
    score = SomaticScore(score.quality, score.quality_from_normal, score.normal_type,
                         f"{label}->{tumor_label}", score.max_state, score.normal_alt,
                         score.tumor_alt, score.tier, score.normal_type_tier)
    call = IndelCall(candidate, score, normal, tumor, overlapping=allele_filters[score.normal_type_tier - 1][1])
    return _apply_evs(call, evs_model, _indel_features(call)) if evs_model is not None else call


def _indel_features(call: IndelCall) -> tuple[float, ...]:
    normal, tumor = call.normal, call.tumor
    nr, tr = sum(normal.ref_strands), sum(tumor.ref_strands)
    na, ta = normal.indel[0], tumor.indel[0]
    strand = strand_log_odds(tumor.ref_strands, tumor.alt_strands)
    normal_af = max(.0001, fraction(na, normal.ref[0] + na))
    tumor_af = max(.0001, fraction(ta, tumor.ref[0] + ta))
    noise = max(.0001, fraction(tumor.other[0], tumor.ref[0] + ta + tumor.other[0]))
    return (call.score.quality_from_normal if call.score.normal_type == "ref" else 0,
            tumor.rank, strand, *tumor.context, log(tumor_af / noise), log(tumor_af / normal_af),
            log_odds(nr, na, tr, ta))


def _json_default(value):
    if hasattr(value, "__dataclass_fields__"):
        return asdict(value)
    raise TypeError(type(value).__name__)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("normal_bam")
    parser.add_argument("tumor_bam")
    parser.add_argument("fasta")
    parser.add_argument("region", help="CHROM:START-END, one-based inclusive")
    parser.add_argument("--manta-indels")
    parser.add_argument("--output", required=True)
    parser.add_argument("--snv-vcf", help="Optional somatic SNV VCF")
    parser.add_argument("--indel-vcf", help="Optional somatic indel VCF")
    parser.add_argument("--snv-evs-model", type=Path, help="Optional published somatic SNV model JSON")
    parser.add_argument("--indel-evs-model", type=Path, help="Optional published somatic indel model JSON")
    args = parser.parse_args(argv)
    chrom, coordinates = args.region.split(":", 1)
    first, last = map(int, coordinates.replace(",", "").split("-"))
    snv_model = EVSModel.load(args.snv_evs_model, "SNV") if args.snv_evs_model else None
    indel_model = EVSModel.load(args.indel_evs_model, "INDEL") if args.indel_evs_model else None
    snv_calls = list(call_snvs(args.normal_bam, args.tumor_bam, args.fasta, chrom, first - 1, last,
                               evs_model=snv_model))
    indel_calls = []
    if args.manta_indels or args.indel_vcf:
        args_bam = args.normal_bam, args.tumor_bam, args.fasta
        scan_start, scan_end = max(0, first - INDEL_REALIGN_CONTEXT), last + INDEL_REALIGN_CONTEXT - 1
        local = discover_indels(*args_bam, chrom, scan_start, scan_end)
        seeds = list(manta_candidates(args.manta_indels, chrom, scan_start, scan_end,
                                      reference=args.fasta)) if args.manta_indels else []
        candidates = tuple(dict.fromkeys((*local, *seeds)))
        for candidate in sorted(candidates, key=lambda item: (item.position, item.ref, item.alt)):
            if first <= candidate.position <= last:
                call = call_indel(*args_bam, candidate, competing=candidates, evs_model=indel_model)
                if call and call.score.quality:
                    indel_calls.append(call)
    calls: list[SNVCall | IndelCall] = [*snv_calls, *indel_calls]
    Path(args.output).write_text(json.dumps(calls, default=_json_default, indent=2) + "\n")
    if args.snv_vcf:
        write_snv_vcf(args.snv_vcf, args.fasta, snv_calls)
    if args.indel_vcf:
        write_indel_vcf(args.indel_vcf, args.fasta, indel_calls)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
