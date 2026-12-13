"""Collect hybrid-capture coverage and alignment metrics from BAM and interval lists."""

from bisect import bisect_right
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from functools import lru_cache, partial
import math
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pysam
from scipy.stats import binom

from .alignment_summary import _adapter, format_picard_decimal, indexed_contig_groups


_TARGET_DEPTHS = (1, 2, 10, 20, 30, 40, 50, 100, 250, 500, 1000, 2500, 5000, 10000, 25000, 50000, 100000)
_PENALTY_DEPTHS = (10, 20, 30, 40, 50, 100)
_BAIT_FIELDS = (
    "BAIT_SET", "BAIT_TERRITORY", "BAIT_DESIGN_EFFICIENCY", "ON_BAIT_BASES", "NEAR_BAIT_BASES",
    "OFF_BAIT_BASES", "PCT_SELECTED_BASES", "PCT_OFF_BAIT", "ON_BAIT_VS_SELECTED",
    "MEAN_BAIT_COVERAGE", "PCT_USABLE_BASES_ON_BAIT", "PCT_USABLE_BASES_ON_TARGET", "FOLD_ENRICHMENT",
    "HS_LIBRARY_SIZE", *(f"HS_PENALTY_{depth}X" for depth in _PENALTY_DEPTHS),
)
_PANEL_FIELDS = (
    "TARGET_TERRITORY", "GENOME_SIZE", "TOTAL_READS", "PF_READS", "PF_BASES", "PF_UNIQUE_READS",
    "PF_UQ_READS_ALIGNED", "PF_BASES_ALIGNED", "PF_UQ_BASES_ALIGNED", "ON_TARGET_BASES",
    "PCT_PF_READS", "PCT_PF_UQ_READS", "PCT_PF_UQ_READS_ALIGNED", "MEAN_TARGET_COVERAGE",
    "MEDIAN_TARGET_COVERAGE", "MAX_TARGET_COVERAGE", "MIN_TARGET_COVERAGE", "ZERO_CVG_TARGETS_PCT",
    "PCT_EXC_DUPE", "PCT_EXC_ADAPTER", "PCT_EXC_MAPQ", "PCT_EXC_BASEQ", "PCT_EXC_OVERLAP",
    "PCT_EXC_OFF_TARGET", "FOLD_80_BASE_PENALTY", *(f"PCT_TARGET_BASES_{depth}X" for depth in _TARGET_DEPTHS),
    "AT_DROPOUT", "GC_DROPOUT", "HET_SNP_SENSITIVITY", "HET_SNP_Q",
)
_QUALITY_BINS = 127
_JAVA_MULTIPLIER = 0x5DEECE66D
_JAVA_ADDEND = 0xB
_JAVA_MASK = (1 << 48) - 1
_DRAW_BLOCK = 131_072


@dataclass(frozen=True)
class Interval:
    chrom: str
    start: int
    end: int
    name: str

    @property
    def length(self):
        return self.end - self.start


class IntervalIndex:
    def __init__(self, path: Path, reference_lengths: dict[str, int]):
        rows = defaultdict(list)
        self.original_count = 0
        with path.open() as stream:
            for raw in stream:
                if not raw.strip() or raw.startswith("@"):
                    continue
                chrom, first, last, _, name = raw.rstrip("\r\n").split("\t", 4)
                start, end = int(first) - 1, int(last)
                if not 0 <= start < end <= reference_lengths.get(chrom, 0):
                    raise ValueError(f"{path}: invalid interval {chrom}:{first}-{last}")
                rows[chrom].append((start, end, name))
                self.original_count += 1
        self.by_chrom = {}
        self.ends = {}
        self.intervals = []
        for chrom in reference_lengths:
            intervals = []
            end = -1
            names = {}
            for first, last, name in sorted(rows.get(chrom, ()), key=lambda row: row[:2]):
                if first > end:
                    if names:
                        intervals.append(Interval(chrom, start, end, "|".join(names)))
                    start, end = first, last
                    names = {}
                end = max(end, last)
                names[name] = None
            if names:
                intervals.append(Interval(chrom, start, end, "|".join(names)))
                self.by_chrom[chrom] = intervals
                self.ends[chrom] = [interval.end for interval in intervals]
                self.intervals.extend(intervals)
        self.territory = sum(interval.length for interval in self.intervals)

    def overlapping(self, chrom: str, start: int, end: int):
        intervals = self.by_chrom.get(chrom, ())
        index = bisect_right(self.ends.get(chrom, ()), start)
        while index < len(intervals) and intervals[index].start < end:
            yield intervals[index]
            index += 1


def _match_blocks(start, cigar, limit=None):
    offset = 0
    for op, length in cigar:
        if op in (0, 7, 8):
            count = length if limit is None else min(length, limit - offset)
            if count > 0:
                yield start, start + count, offset
        if op in (0, 1, 4, 7, 8):
            offset += length
        if limit is not None and offset >= limit:
            return
        if op in (0, 2, 3, 7, 8):
            start += length


def _overlap_clip(read, cigar) -> int:
    if not read.is_paired or read.mate_is_unmapped:
        return 0
    start, mate = read.reference_start, read.next_reference_start
    if mate < start or (mate == start and read.is_read1):
        return 0
    clipped = 0
    for op, length in cigar:
        ref_length = length if op in (0, 2, 3, 7, 8) else 0
        if mate < start + ref_length:
            if op == 0:
                clipped += start + ref_length - max(start, mate)
            elif op in (1, 7, 8):
                clipped += length
        start += ref_length
    return clipped


def _library_size(pairs, unique):
    if unique <= 0 or pairs <= unique:
        return None

    def residual(multiplier):
        size = multiplier * unique
        return unique / size - 1 + math.exp(-pairs / size)

    low, high = 1.0, 100.0
    while residual(high) > 0:
        high *= 10
    for _ in range(40):
        mid = (low + high) / 2
        value = residual(mid)
        if value == 0:
            break
        if value > 0:
            low = mid
        else:
            high = mid
    return int(unique * (low + high) / 2)


def _ratio(numerator, denominator):
    return numerator / denominator if denominator else math.inf if numerator else math.nan


def _penalty(size, coverage, unique, pairs, fold80, fraction, goal):
    if size is None:
        return 0
    desired = _ratio(goal, coverage) * fold80
    if not math.isfinite(desired) or desired <= 0:
        return -1
    multiplier, step, increasing = desired, 1.0, desired >= 1
    for _ in range(10_000):
        predicted = size * (1 - math.exp(-(multiplier * pairs) / size)) / unique
        if abs(predicted - desired) / desired <= 0.001:
            return fold80 / fraction / (unique * desired / (pairs * multiplier))
        if (predicted > desired and increasing) or (predicted < desired and not increasing):
            step /= 2
            increasing = not increasing
        multiplier += step if increasing else -step
    return -1


@lru_cache(maxsize=1)
def _draw_steps():
    multipliers = np.empty(_DRAW_BLOCK, dtype=np.uint64)
    offsets = np.empty(_DRAW_BLOCK, dtype=np.uint64)
    stride = pow(_JAVA_MULTIPLIER, 4, _JAVA_MASK + 1)
    shift = 0
    for _ in range(4):
        shift = (_JAVA_MULTIPLIER * shift + _JAVA_ADDEND) & _JAVA_MASK
    multiplier, offset = 1, 0
    for i in range(_DRAW_BLOCK):
        multipliers[i], offsets[i] = multiplier, offset
        multiplier = (stride * multiplier) & _JAVA_MASK
        offset = (stride * offset + shift) & _JAVA_MASK
    return multipliers, offsets


def _quality_draws(weights: np.ndarray, size: int) -> np.ndarray:
    """Reproduce Java Random(51) and Picard's stochastic acceptance in blocks."""
    probabilities = weights / weights.max()
    multipliers, offsets = _draw_steps()
    rng = 51 ^ _JAVA_MULTIPLIER
    output = np.empty(size, dtype=np.int16)
    filled = rejected = 0

    def advance(state):
        return (state * np.uint64(_JAVA_MULTIPLIER) + np.uint64(_JAVA_ADDEND)) & np.uint64(_JAVA_MASK)

    def next_double(state):
        top = advance(state)
        bottom = advance(top)
        return ((top >> np.uint64(22)) * np.uint64(1 << 27) + (bottom >> np.uint64(21))) / float(1 << 53), bottom

    while filled < size:
        starts = (multipliers * np.uint64(rng) + offsets) & np.uint64(_JAVA_MASK)
        proposal, after = next_double(starts)
        coin, after = next_double(after)
        rng = int(after[-1])
        choices = (proposal * len(weights)).astype(np.intp)
        accepted = np.flatnonzero(coin < probabilities[choices])
        gaps = np.diff(np.r_[-1 - rejected, accepted, len(proposal)]) - 1
        fallbacks = gaps // 600
        values = np.zeros(len(accepted) + fallbacks.sum(), dtype=np.int16)
        values[np.arange(len(accepted)) + np.cumsum(fallbacks[:-1])] = choices[accepted]
        rejected = int(gaps[-1] % 600)
        count = min(len(values), size - filled)
        output[filled:filled + count] = values[:count]
        filled += count
    return output


def _het_sensitivity(depth: np.ndarray, quality: np.ndarray, samples: int) -> float:
    if not quality.any() or not depth[1:].any():
        return 0.0
    rows = len(depth)
    draws = _quality_draws(quality, samples * rows).reshape(samples, rows)
    sums = np.zeros_like(draws, dtype=np.int32)
    sums[:, 1:] = np.cumsum(draws[:, :-1], axis=1, dtype=np.int32)
    limits = (10 * (np.arange(rows) * math.log10(2) + 3))
    by_count = np.sort(sums, axis=0)
    above = np.array([(samples - np.searchsorted(by_count[:, m], limits)) / samples for m in range(rows)])
    weighted = math.fsum(depth[n] * float(binom.pmf(np.arange(n + 1), n, 0.5) @ above[:n + 1, n])
                         for n in np.flatnonzero(depth))
    return min(1.0, weighted / depth.sum())


def _format(value):
    if value is None:
        return ""
    if not isinstance(value, (float, np.floating)):
        return str(value)
    return format_picard_decimal(float(value))


def _collect(bam, baits, targets, high_depth, raw_depth, *,
             min_mapq, min_bq, clip_mates, cap, contigs=()):
    counts = Counter()
    read_counts = Counter()
    baseq_hist = np.zeros(_QUALITY_BINS, dtype=np.int64)
    capped_baseq = baseq_hist.copy()
    records = (read for contig in contigs for read in bam.fetch(contig)) if contigs else bam.fetch(until_eof=True)
    for read in records:
        if read.is_secondary:
            continue
        primary = not read.is_supplementary
        if primary:
            counts["TOTAL_READS"] += 1
        if read.is_qcfail:
            continue
        if primary:
            counts["PF_READS"] += 1
            counts["PF_BASES"] += read.query_length
            if not read.is_duplicate:
                counts["PF_UNIQUE_READS"] += 1
                counts["PF_UQ_READS_ALIGNED"] += not read.is_unmapped
        if read.is_unmapped or read.reference_end is None:
            continue
        chrom, start, end = read.reference_name, read.reference_start, read.reference_end
        cigar = read.cigartuples or ()
        blocks = tuple(_match_blocks(start, cigar))
        aligned = sum(last - first for first, last, _ in blocks)
        counts["PF_BASES_ALIGNED"] += aligned
        if not read.is_duplicate:
            counts["PF_UQ_BASES_ALIGNED"] += aligned
        nearby = tuple(baits.overlapping(chrom, start - 250, end + 250))
        paired = read.is_paired and primary and not read.mate_is_unmapped
        if nearby:
            on_bait = sum(max(0, min(last, bait.end) - max(first, bait.start))
                          for first, last, _ in blocks for bait in nearby)
            counts["ON_BAIT_BASES"] += on_bait
            counts["NEAR_BAIT_BASES"] += aligned - on_bait
            if paired and read.is_read1:
                counts["selected_pairs"] += 1
                counts["unique_pairs"] += not read.is_duplicate
        else:
            counts["OFF_BAIT_BASES"] += aligned
        if read.is_duplicate:
            counts["PCT_EXC_DUPE"] += aligned
            continue
        if read.mapping_quality == 0 and _adapter(read, (read.query_sequence or "").upper().encode()):
            counts["PCT_EXC_ADAPTER"] += aligned
            continue
        if read.mapping_quality < min_mapq:
            counts["PCT_EXC_MAPQ"] += aligned
            continue
        clipped = _overlap_clip(read, cigar) if clip_mates else 0
        if clipped:
            counts["PCT_EXC_OVERLAP"] += clipped
            if read.next_reference_start <= start:
                continue
            soft = cigar[-1][1] if cigar[-1][0] == 4 else 0
            blocks = tuple(_match_blocks(start, cigar, read.query_length - clipped - soft))
        qualities = read.query_qualities
        if qualities is None:
            qualities = bytes(read.query_length)
        qualities = np.frombuffer(qualities, dtype=np.uint8)
        covered = set()
        for first, last, offset in blocks:
            quality = qualities[offset:offset + last - first]
            high = quality >= min_bq
            passing = np.count_nonzero(high)
            counts["PCT_EXC_BASEQ"] += len(quality) - passing
            for target in targets.overlapping(chrom, first, last):
                lo, hi = max(first, target.start), min(last, target.end)
                depth_slice = slice(lo - target.start, hi - target.start)
                block_slice = slice(lo - first, hi - first)
                target_qualities = quality[block_slice]
                pass_target = high[block_slice]
                on_target = np.count_nonzero(pass_target)
                passing -= on_target
                counts["ON_TARGET_BASES"] += on_target
                if paired:
                    counts["on_target_paired"] += on_target
                usable = (target_qualities > 2) & (target_qualities < _QUALITY_BINS)
                unfiltered = raw_depth[target][depth_slice]
                under_cap = usable & (unfiltered < cap)
                baseq_hist += np.bincount(target_qualities[usable], minlength=_QUALITY_BINS)
                capped_baseq += np.bincount(target_qualities[under_cap], minlength=_QUALITY_BINS)
                unfiltered += usable
                hq = usable & pass_target
                high_depth[target][depth_slice] += hq
                if hq.any():
                    covered.add(target)
            counts["PCT_EXC_OFF_TARGET"] += passing
        read_counts.update(covered)
    return counts, read_counts, baseq_hist, capped_baseq


def _count_depths(bam, baits, targets, *, min_mapq, min_bq, clip_mates, cap, contigs=()):
    high_depth = {target: np.zeros(target.length, dtype=np.int32) for target in targets.intervals
                  if not contigs or target.chrom in contigs}
    raw_depth = {target: np.zeros_like(depth) for target, depth in high_depth.items()}
    metrics = _collect(bam, baits, targets, high_depth, raw_depth, min_mapq=min_mapq, min_bq=min_bq,
                       clip_mates=clip_mates, cap=cap, contigs=contigs)
    raw_hist = np.zeros(cap + 1, dtype=np.int64)
    for depth in raw_depth.values():
        bins = np.bincount(np.minimum(depth, cap))
        raw_hist[:len(bins)] += bins
    return (*metrics, high_depth, raw_hist)


def _capture_group(contigs, *, alignment, bait_intervals, target_intervals, min_mapq, min_bq, clip_mates, cap):
    with pysam.AlignmentFile(str(alignment), "rb", require_index=True) as bam:
        lengths = dict(zip(bam.references, bam.lengths, strict=True))
        baits = IntervalIndex(bait_intervals, lengths)
        targets = IntervalIndex(target_intervals, lengths)
        return _count_depths(bam, baits, targets, min_mapq=min_mapq, min_bq=min_bq, clip_mates=clip_mates,
                             cap=cap, contigs=contigs)


def write_hybrid_metrics(
    alignment: Path, reference: Path | None, bait_intervals: Path, target_intervals: Path,
    output: Path, per_target: Path | None, *, threads: int = 1, min_mapq: int = 20,
    min_bq: int = 20, clip_mates: bool = True, cap: int = 200, samples: int = 10_000,
) -> dict:
    with ExitStack() as inputs:
        mode = "r" if alignment.suffix == ".sam" else "rb"
        bam = inputs.enter_context(pysam.AlignmentFile(str(alignment), mode, threads=threads))
        lengths = dict(zip(bam.references, bam.lengths, strict=True))
        baits = IntervalIndex(bait_intervals, lengths)
        targets = IntervalIndex(target_intervals, lengths)
        if not baits.territory or not targets.territory or cap < 1 or samples < 1:
            raise ValueError("HS metrics require baits, targets, a positive coverage cap and a positive sample count")
        groups = indexed_contig_groups(alignment, threads)
        if groups:
            counts, per_read = Counter(), Counter()
            baseq_hist = np.zeros(_QUALITY_BINS, dtype=np.int64)
            capped_baseq = np.zeros_like(baseq_hist)
            depths = {}
            raw_hist = np.zeros(cap + 1, dtype=np.int64)
            count_group = partial(_capture_group, alignment=alignment, bait_intervals=bait_intervals,
                                  target_intervals=target_intervals, min_mapq=min_mapq, min_bq=min_bq,
                                  clip_mates=clip_mates, cap=cap)
            with ProcessPoolExecutor(max_workers=min(threads, len(groups)), mp_context=get_context("spawn")) as pool:
                for part_counts, part_reads, part_baseq, part_capped, part_depths, part_raw in pool.map(count_group, groups):
                    counts.update(part_counts)
                    per_read.update(part_reads)
                    baseq_hist += part_baseq
                    capped_baseq += part_capped
                    depths.update(part_depths)
                    raw_hist += part_raw
            high_depth = {target: depths[target] for target in targets.intervals}
        else:
            counts, per_read, baseq_hist, capped_baseq, high_depth, raw_hist = _count_depths(
                bam, baits, targets, min_mapq=min_mapq, min_bq=min_bq, clip_mates=clip_mates, cap=cap,
            )
        max_depth = max(int(depth.max()) for depth in high_depth.values())
        depth_hist = np.zeros(max_depth + 1, dtype=np.int64)
        for depth in high_depth.values():
            bins = np.bincount(depth)
            depth_hist[:len(bins)] += bins
        if not raw_hist[cap]:
            raw_hist = raw_hist[:-1]
        mean = float(depth_hist @ np.arange(len(depth_hist)) / targets.territory)
        cumulative = np.cumsum(depth_hist)
        middle = np.searchsorted(cumulative, [(targets.territory + 1) // 2, targets.territory // 2 + 1])
        at_20 = int(np.searchsorted(cumulative, targets.territory * 0.2))
        total_bait = counts["ON_BAIT_BASES"] + counts["NEAR_BAIT_BASES"] + counts["OFF_BAIT_BASES"]
        selected = counts["ON_BAIT_BASES"] + counts["NEAR_BAIT_BASES"]
        fraction = _ratio(counts["ON_TARGET_BASES"], counts["PF_UQ_BASES_ALIGNED"])
        pairs, unique = counts["selected_pairs"], counts["unique_pairs"]
        size = _library_size(pairs, unique)
        fold80 = _ratio(mean, at_20)
        sensitivity = _het_sensitivity(raw_hist, capped_baseq, samples)
        metrics = {key: counts[key] for key in (
            "TOTAL_READS", "PF_READS", "PF_BASES", "PF_UNIQUE_READS", "PF_UQ_READS_ALIGNED",
            "PF_BASES_ALIGNED", "PF_UQ_BASES_ALIGNED", "ON_TARGET_BASES",
            "ON_BAIT_BASES", "NEAR_BAIT_BASES", "OFF_BAIT_BASES",
        )}
        metrics.update(
            BAIT_SET=bait_intervals.name.split(".", 1)[0], BAIT_TERRITORY=baits.territory,
            TARGET_TERRITORY=targets.territory, GENOME_SIZE=sum(lengths.values()),
            BAIT_DESIGN_EFFICIENCY=_ratio(targets.territory, baits.territory),
            PCT_SELECTED_BASES=_ratio(selected, total_bait), PCT_OFF_BAIT=_ratio(counts["OFF_BAIT_BASES"], total_bait),
            ON_BAIT_VS_SELECTED=_ratio(counts["ON_BAIT_BASES"], selected),
            MEAN_BAIT_COVERAGE=_ratio(counts["ON_BAIT_BASES"], baits.territory),
            PCT_USABLE_BASES_ON_BAIT=_ratio(counts["ON_BAIT_BASES"], counts["PF_BASES"]),
            PCT_USABLE_BASES_ON_TARGET=_ratio(counts["ON_TARGET_BASES"], counts["PF_BASES"]),
            FOLD_ENRICHMENT=_ratio(counts["ON_BAIT_BASES"], total_bait) * sum(lengths.values()) / baits.territory,
            HS_LIBRARY_SIZE=size, PCT_PF_READS=_ratio(counts["PF_READS"], counts["TOTAL_READS"]),
            PCT_PF_UQ_READS=_ratio(counts["PF_UNIQUE_READS"], counts["TOTAL_READS"]),
            PCT_PF_UQ_READS_ALIGNED=_ratio(counts["PF_UQ_READS_ALIGNED"], counts["PF_UNIQUE_READS"]),
            MIN_TARGET_COVERAGE=int(np.flatnonzero(depth_hist)[0]), MAX_TARGET_COVERAGE=max_depth,
            MEAN_TARGET_COVERAGE=mean, MEDIAN_TARGET_COVERAGE=0 if targets.territory == 1 else float(middle.mean()),
            FOLD_80_BASE_PENALTY=fold80, ZERO_CVG_TARGETS_PCT=_ratio(
                sum(not per_read[target] for target in targets.intervals), targets.original_count),
            HET_SNP_SENSITIVITY=sensitivity, HET_SNP_Q=math.floor(-10 * math.log10(1 - sensitivity) + 0.5)
            if sensitivity < 1 else -1, AT_DROPOUT=0.0, GC_DROPOUT=0.0,
        )
        for depth in _PENALTY_DEPTHS:
            metrics[f"HS_PENALTY_{depth}X"] = _penalty(
                size, counts["on_target_paired"] / targets.territory, unique, pairs, fold80, fraction, depth)
        for depth in _TARGET_DEPTHS:
            metrics[f"PCT_TARGET_BASES_{depth}X"] = int(depth_hist[depth:].sum()) / targets.territory
        for key in _PANEL_FIELDS:
            if key.startswith("PCT_EXC_"):
                metrics[key] = _ratio(counts[key], counts["PF_BASES_ALIGNED"])

        if reference is not None:
            fasta = inputs.enter_context(pysam.FastaFile(str(reference)))
            report = inputs.enter_context(per_target.open("w")) if per_target is not None else None
            if report is not None:
                report.write("chrom\tstart\tend\tlength\tname\t%gc\tmean_coverage\tnormalized_coverage\t"
                             "min_normalized_coverage\tmax_normalized_coverage\tmin_coverage\tmax_coverage\tpct_0x\tread_count\n")
            by_gc = np.zeros((2, 101), dtype=np.int64)
            for interval, depth in high_depth.items():
                bases = fasta.fetch(interval.chrom, interval.start, interval.end).upper()
                gc = (bases.count("C") + bases.count("G")) / interval.length
                depth_sum = int(depth.sum(dtype=np.int64))
                by_gc[:, math.floor(gc * 100 + 0.5)] += (interval.length, depth_sum)
                if report is not None:
                    low, high = int(depth.min()), int(depth.max())
                    average = depth_sum / interval.length
                    values = (interval.chrom, interval.start + 1, interval.end, interval.length, interval.name,
                              gc, average, _ratio(average, mean), _ratio(low, mean), _ratio(high, mean),
                              low, high, (interval.length - np.count_nonzero(depth)) / interval.length,
                              per_read[interval])
                    report.write("\t".join(map(_format, values)) + "\n")
            if by_gc[1].sum():
                dropout = np.maximum(0, by_gc[0] / by_gc[0].sum() - by_gc[1] / by_gc[1].sum())
                metrics["AT_DROPOUT"] = float(dropout[:51].sum() * 100)
                metrics["GC_DROPOUT"] = float(dropout[50:].sum() * 100)

    names = (*_BAIT_FIELDS, *_PANEL_FIELDS, "SAMPLE", "LIBRARY", "READ_GROUP")
    with output.open("w") as stream:
        stream.write(f"# nextneopi input={alignment}\n\n## METRICS CLASS\tpicard.analysis.directed.HsMetrics\n")
        stream.write("\t".join(names) + "\n")
        stream.write("\t".join(_format(metrics.get(key)) for key in names) + "\n")
        stream.write("\n## HISTOGRAM\tjava.lang.Integer\n")
        stream.write("coverage_or_base_quality\thigh_quality_coverage_count\tunfiltered_baseq_count\n")
        for bin_id in range(max(len(depth_hist), len(baseq_hist))):
            depth = depth_hist[bin_id] if bin_id < len(depth_hist) else 0
            baseq = baseq_hist[bin_id] if bin_id < len(baseq_hist) else 0
            stream.write(f"{bin_id}\t{depth}\t{baseq}\n")
    return metrics
