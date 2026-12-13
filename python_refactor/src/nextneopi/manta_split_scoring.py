"""Manta split-read likelihoods around assembled and reference breakends."""

from dataclasses import dataclass, replace
from math import inf, log, log1p

import numpy as np

from .manta_genotyping import ReadEvidence, SplitEvidence
from .manta_pair_scoring import _empty_fragment

try:
    from numba import njit
except ImportError:
    njit = None


@dataclass(frozen=True)
class SplitAlignment:
    start: int
    flanks: tuple[int, int, int]
    mismatches: tuple[int, int, int]
    matches: int
    log_likelihood: float
    strict: bool
    permissive: bool
    evidence: float


def _quality_scores(prior):
    result = []
    for quality in range(256):
        qual = max(2, quality)
        error = 10 ** (-qual / 10.)
        adjusted = error * (1. - prior / 3.) + (1. - error) * prior
        match = log1p(-adjusted) if adjusted < .01 else log(1. - adjusted)
        mismatch = log(adjusted) + float(np.float32(log(float(np.float32(1. / 3.)))))
        result.append((match, mismatch))
    return np.asarray(result, dtype=np.float64)


_BASE_QUALITY = (_quality_scores(float(np.float32(.001))), _quality_scores(0.))
_RANDOM_BASE = np.float32(-log(4.))


def _scan(query, quality, target, scores, scan_start, scan_end, score_start, score_end):
    best_start, best_score = scan_start, np.float32(-inf)
    for start in range(scan_start, scan_end + 1):
        lower = max(0, score_start - start + 1)
        upper = min(len(query), score_end - start + 1)
        score = np.float32(0.)
        for i in range(lower, upper):
            base, ref_base = query[i], target[start + i]
            if base == 78 or ref_base == 78:
                score += _RANDOM_BASE
            else:
                score = np.float32(score + scores[quality[i], int(base != ref_base)])
            if score < best_score:
                break
        if score > best_score:
            best_start, best_score = start, score
    return best_start, best_score


_window = njit(cache=True, nogil=True)(_scan) if njit is not None else _scan


def align_split_read(query: str, qualities: bytes, target: str, breakend: tuple[int, int], *,
                     alternate: bool = False, flank_score_size: int = 50) -> SplitAlignment:
    """Place a read without gaps in windows crossing the breakend or its homology."""
    query_size = len(query)
    if not query_size or query_size != len(qualities) or query_size >= len(target):
        raise ValueError("Split alignment requires matching qualities and a target longer than the read")
    begin, end = breakend
    scan_start = max(0, begin - query_size + 2)
    scan_end = max(0, min(end, len(target) - query_size))
    if end < begin or scan_end < scan_start:
        raise ValueError("Split alignment breakend is outside the target window")
    start, score = _window(np.frombuffer(query.encode("ascii"), dtype=np.uint8),
                           np.frombuffer(qualities, dtype=np.uint8),
                           np.frombuffer(target.encode("ascii"), dtype=np.uint8), _BASE_QUALITY[alternate],
                           scan_start, scan_end, begin - flank_score_size, end + flank_score_size)
    left = max(0, begin + 1 - start)
    homology = min(query_size - left, end + 1 - start - left)
    right = query_size - left - homology
    mismatch = [0, 0, 0]
    for index, base in enumerate(query):
        if base == "N" or base != target[start + index]:
            portion = int(index > left) + int(index > left + homology)
            mismatch[portion] += 1
    matches = query_size - sum(mismatch)
    valid = (mismatch[0] * 4 < left and mismatch[2] * 4 < right and
             float(np.float32(matches) / np.float32(left + right)) >= .9)
    strict, permissive = valid and min(left, right) >= 16, valid and min(left, right) >= 8
    evidence = float(np.float32(2 * min(left, right) / (left + right))) if permissive else 0.
    return SplitAlignment(start, (left, homology, right), tuple(mismatch), matches, float(score),
                          bool(strict), bool(permissive), evidence)


def allele_split_evidence(query: str, qualities: bytes, ref_targets, alt_targets):
    """Score both alleles at both ends and assign support to the better DNA allele."""
    ref, alt = (tuple(align_split_read(query, qualities, target, breakend, alternate=alternate)
                      for target, breakend in targets)
                for alternate, targets in enumerate((ref_targets, alt_targets)))
    ref_score, alt_score = (max(result.log_likelihood for result in allele) for allele in (ref, alt))
    return tuple(tuple(SplitEvidence(True, use and result.strict, use and result.permissive, result.log_likelihood)
                       for result in alignments)
                 for alignments, use in ((ref, ref_score > alt_score), (alt, alt_score > ref_score)))


def _unclipped_bounds(read):
    cigar = read.cigartuples or ()
    matched = (0, 7, 8)
    aligned = [index for index, (op, _) in enumerate(cigar) if op in matched]
    if not aligned:
        return read.reference_start, read.reference_end
    first, last = aligned[0], aligned[-1]
    extra_left = sum(n for op, n in cigar[:first] if op in (1, 4))
    extra_right = sum(n for op, n in cigar[last + 1:] if op in (1, 4))
    end = read.reference_start + sum(n for op, n in cigar[first:last + 1] if op in (0, 2, 3, 7, 8))
    return read.reference_start - extra_left, end + extra_right


def add_split_evidence(source, breakends, ref_targets, alt_targets, evidence, *, minimum_mapq: int = 15,
                       tier2_mapq: int = 5):
    """Add DNA split-read likelihoods to a collected fragment evidence map."""
    if any(start + 1 < 100 or len(target) - 1 - stop < 100
           for target, (start, stop) in (*ref_targets, *alt_targets)):
        return evidence
    for bp in breakends:
        for read in source.fetch(bp.contig, max(0, bp.start - 200), bp.stop + 200):
            if read.flag & 0xF04 or read.query_sequence is None:
                continue
            start, stop = _unclipped_bounds(read)
            if start >= bp.stop or stop <= bp.start:
                continue
            index = 0 if read.is_read1 else 1
            fragment = evidence.get(read.query_name) or _empty_fragment()
            if fragment.alt[0].reads[index].evaluated:
                continue
            qualities = bytes(read.query_qualities) if read.query_qualities is not None else bytes([255]) * read.query_length
            ref_split, alt_split = allele_split_evidence(read.query_sequence, qualities, ref_targets, alt_targets)
            alleles = []
            for end_evidence, splits in ((fragment.ref, ref_split), (fragment.alt, alt_split)):
                updated = []
                for end, split in zip(end_evidence, splits, strict=True):
                    reads = list(end.reads)
                    reads[index] = split
                    updated.append(replace(end, reads=tuple(reads)))
                alleles.append(tuple(updated))
            reads = list(fragment.reads)
            if not reads[index].scanned:
                reads[index] = ReadEvidence(True, read.mapping_quality >= minimum_mapq, read.mapping_quality >= tier2_mapq)
            evidence[read.query_name] = replace(fragment, reads=tuple(reads), ref=alleles[0], alt=alleles[1])
    return evidence
