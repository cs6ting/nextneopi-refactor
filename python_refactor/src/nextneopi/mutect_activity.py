"""Calculate paired-sample Mutect2 activity evidence and candidate assembly windows."""

import argparse
from array import array
from bisect import bisect_left
from collections import defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pysam
from scipy.special import betaln, digamma, expit

from .genome_intervals import load_targets
from .germline_activity import _RADIUS, _smooth_activity
from .mutect_downsample import SampledReads
from .mutect_evidence import eligible_read
from .mutect_orientation_counts import OrientationCounts, WindowPileup, next_reference_operator
from .mutect_orientation_traversal import OrientationTraversal
from .mutect_read_clip import clip_palindromic_end


_BASE_INDEX = {base: index for index, base in enumerate(b"ACGT")}
_ALTERNATES = ("A", "C", "G", "T", "other", "indel")
_MIN_BASE_QUALITY = 6
_DEFAULT_TUMOR_LOD = 2.0


@lru_cache(maxsize=8192)
def _evidence_odds(reference_reads: int, qualities: tuple[int, ...]) -> float:
    alternate_reads = len(qualities)
    log_fraction_ratio = digamma(reference_reads + 1) - digamma(alternate_reads + 1)
    error = np.power(10.0, -np.asarray(qualities, dtype=float) / 10.0)
    log_correct = np.log1p(-error) - np.log(error)
    posterior = expit(log_correct - log_fraction_ratio)
    # Activity selection in Mutect2 4.6.1 uses a Padé approximation to Bernoulli entropy.
    # Its rounding relative to exact entropy matters at the initial log-odds cutoff.
    variance = posterior * (1 - posterior)
    entropy = variance * (11 + 33 * variance) / (2 + 20 * variance)
    return float(betaln(alternate_reads + 1, reference_reads + 1) + (posterior * log_correct + entropy).sum())


def evidence_odds(reference_reads: int, qualities: list[int] | tuple[int, ...]) -> float:
    return _evidence_odds(reference_reads, tuple(sorted(qualities)))


def _preferred(buffers):
    if not buffers:
        return 0, ()
    index = min(buffers, key=lambda allele: (-sum(buffers[allele]), allele))
    return index, buffers[index]


@dataclass(frozen=True)
class ActiveSite:
    tumor_depth: int
    normal_depth: int
    alternate: str
    tumor_alt_reads: int
    normal_alt_reads: int
    tumor_log10_odds: float
    active: bool
    callable: bool


def site_activity(tumor_depth: int, normal_depth: int, tumor, normal, *,
                  panel: bool = False, threshold: float = _DEFAULT_TUMOR_LOD) -> ActiveSite:
    index, qualities = _preferred(tumor)
    normal_index, normal_qualities = _preferred(normal)
    depth = tumor_depth + normal_depth
    log10_odds = evidence_odds(tumor_depth - len(qualities), qualities) / np.log(10)
    matched_normal = normal_qualities if normal_index == index else ()
    normal_signal = len(matched_normal) > 0.3 * normal_depth and sum(matched_normal) > 100
    active = depth > 0 and log10_odds >= threshold and not normal_signal and not panel
    return ActiveSite(tumor_depth, normal_depth, _ALTERNATES[index] if qualities else ".", len(qualities),
                      len(matched_normal), float(log10_odds), active, depth >= 10 or active)


def _indel_quality(length: int) -> int:
    return min(30 + (length - 1) * 10, 127)


def _read_evidence(source, chrom, start, stop, reference_bases, reference_length, fetch_reference, orientation_pileup=None,
                   *, count_activity=True):
    depth_events = np.zeros(stop - start + 1, dtype=np.int32) if count_activity else None
    evidence = defaultdict(dict)
    reads_per_start = defaultdict(int)

    def add(position, kind, quality):
        evidence[position].setdefault(kind, []).append(quality)

    prechecked = isinstance(source, SampledReads) and source.screening_length >= 30
    reads = source.fetch_unmodified(start, stop) if prechecked else source.fetch(chrom, start, stop)
    for read in reads:
        if not prechecked and (not eligible_read(read, reference_length, minimum_mapq=20, excluded_flags=0x704,
                                                 same_chromosome_mate=False) or read.query_length < 30):
            continue
        cigar = read.cigartuples
        if len(cigar) != 1:
            clipped = clip_palindromic_end(read, fetch_reference, chrom, reference_length)
            if clipped is not read:
                read, cigar = clipped, clipped.cigartuples
        left = read.reference_start
        if reads_per_start[left] >= 50:
            continue
        reads_per_start[left] += 1
        sequence = np.frombuffer((read.query_sequence or "").upper().encode(), dtype=np.uint8)
        qualities = np.frombuffer(read.query_qualities, dtype=np.uint8)
        mate = read.next_reference_start if read.is_paired and read.is_proper_pair and not read.mate_is_unmapped else -1
        read_offset = 0
        for i, (operation, length) in enumerate(cigar):
            if operation in (0, 2, 7, 8):
                right = left + length
                a, b = max(left, start), min(right, stop)
                if a < b:
                    if count_activity:
                        depth_events[a - start] += 1
                        depth_events[b - start] -= 1
                    if operation == 2 and count_activity:
                        quality = _indel_quality(length)
                        for position in range(a, b):
                            add(position, 5, quality)
                    elif operation != 2:
                        offset = read_offset + a - left
                        seq_range = sequence[offset:offset + b - a]
                        quals = qualities[offset:offset + b - a]
                        next_op, next_len = cigar[i + 1] if i + 1 < len(cigar) else (-1, 0)
                        prev_op = cigar[i - 1][0] if i else -1
                        if orientation_pileup is not None:
                            following = next_op if b == right else -1
                            if following not in (-1, 0, 2, 7, 8):
                                following = next_reference_operator(cigar, i + 2)
                            orientation_pileup.add_match(a, seq_range, quals, read,
                                                         prev_op if a == left else -1, following)
                        if not count_activity:
                            left = right
                            read_offset += length
                            continue
                        nonref = set(np.flatnonzero((seq_range != reference_bases[a - start:b - start])
                                                    & (quals > _MIN_BASE_QUALITY)).tolist())
                        indels = {}
                        if b == right and next_op in {1, 2}:
                            indels[b - 1] = _indel_quality(next_len)
                        elif (b == right and next_op == 4 and quals[-1] > _MIN_BASE_QUALITY
                              and qualities[offset + len(quals)] > _MIN_BASE_QUALITY):
                            indels[b - 1] = _indel_quality(1)
                        if (a == left and prev_op == 4 and quals[0] > _MIN_BASE_QUALITY
                                and qualities[offset - 1] > _MIN_BASE_QUALITY):
                            indels[a] = _indel_quality(1)
                        for position, quality in indels.items():
                            add(position, 5, quality)
                            nonref.discard(position - a)
                        for index in nonref:
                            position = a + index
                            quality = int(quals[index])
                            if mate >= 0 and mate <= position < mate + len(sequence):
                                quality = min(20, quality)
                            base = _BASE_INDEX.get(seq_range[index], 4)
                            add(position, base, min(93, quality + 5) if base < 4 else quality)
                left = right
            if operation in (0, 1, 4, 7, 8):
                read_offset += length
    return (np.cumsum(depth_events[:-1]), evidence) if count_activity else None


def _cut_profile(probability, start, max_length, min_split):
    stop = start + max_length
    positions = np.arange(max(1, start + min_split - 1), min(stop, len(probability) - 1))
    minima = positions[(probability[positions] < probability[positions - 1])
                       & (probability[positions] <= probability[positions + 1])]
    if len(minima):
        stop = 1 + int(minima[::-1][probability[minima[::-1]].argmin()])
    return stop


def _profile_windows(probability, cutoff, max_length, min_split, *, final=True):
    edges = np.flatnonzero(np.diff(np.r_[False, probability > cutoff, False]))
    windows, retained = [], len(probability)
    for start, end in zip(edges[::2], edges[1::2], strict=True):
        incomplete = not final and end == len(probability)
        # Keep the last unresolved run until there is a right-hand neighbor
        # for every minimum considered in its next region cut.
        limit = end - int(incomplete)
        while limit - start >= max_length:
            stop = _cut_profile(probability, start, max_length, min_split)
            windows.append((int(start), int(stop)))
            start = stop
        if incomplete:
            retained = start
        elif start < end:
            windows.append((int(start), int(end)))
    return windows, retained


def assembly_windows(active: np.ndarray, *, cutoff: float = 0.002, max_length: int = 300,
                     min_split: int = 50) -> list[tuple[int, int]]:
    if not len(active) or not active.any():
        return []
    if not 0 < min_split <= max_length:
        raise ValueError("Invalid Mutect2 activity-region length bounds")
    # Accumulate Gaussian contributions in pileup order so equal-height
    # minima resolve like the original assembly-region traversal.
    probability = _smooth_activity(np.asarray(active, dtype=float))
    return _profile_windows(probability, cutoff, max_length, min_split)[0]


def sparse_assembly_windows(positive, start: int, stop: int, *, block_size: int):
    """Smooth sparse one-based active loci without materializing a WGS interval."""
    if block_size < 1:
        raise ValueError("Mutect2 activity block size must be positive")
    if not len(positive):
        return
    tail = np.empty(0, dtype=float)
    for left in range(start, stop, block_size):
        right = min(left + block_size, stop)
        lo, hi = max(start, left - _RADIUS), min(stop, right + _RADIUS)
        first, last = bisect_left(positive, lo + 1), bisect_left(positive, hi + 1)
        active = np.zeros(hi - lo, dtype=float)
        active[np.asarray(positive[first:last], dtype=np.int64) - lo - 1] = 1
        profile = _smooth_activity(active)[left - lo:right - lo]
        offset = left - len(tail)
        profile = np.concatenate((tail, profile))
        windows, retained = _profile_windows(profile, .002, 300, 50, final=right == stop)
        for begin, end in windows:
            yield offset + begin, offset + end
        tail = profile[retained:]


def activity_block(tumor, normal, reference, panel, chrom: str, start: int, stop: int,
                   length: int, initial_lod: float = _DEFAULT_TUMOR_LOD,
                   orientation: OrientationCounts | OrientationTraversal | None = None, *, details=True):
    bases = np.frombuffer(reference.fetch(chrom, start, stop).upper().encode(), dtype=np.uint8)
    orientation_pileup = WindowPileup(start, stop) if orientation is not None else None
    tumor_depth, t_evidence = _read_evidence(tumor, chrom, start, stop, bases, length, reference.fetch, orientation_pileup)
    if orientation is not None:
        context = reference.fetch(chrom, max(0, start - 1), min(length, stop + 1)).upper()
        orientation.add_window(orientation_pileup, ("N" if start == 0 else "") + context)
    normal_depth, n_evidence = _read_evidence(normal, chrom, start, stop, bases, length, reference.fetch)
    total = tumor_depth + normal_depth
    callable_sites = int(np.count_nonzero(total >= 10))
    active = np.zeros(len(bases))
    blocked = np.zeros(len(bases), dtype=bool)
    if panel is not None and chrom in panel.header.contigs:
        for variant in panel.fetch(chrom, start, stop):
            blocked[max(0, variant.start - start):min(stop, variant.stop) - start] = True
    sites = []
    for position, evidence in sorted(t_evidence.items()):
        offset = position - start
        site = site_activity(int(tumor_depth[offset]), int(normal_depth[offset]), evidence,
                             n_evidence.get(position), threshold=initial_lod, panel=blocked[offset])
        active[offset] = site.active
        callable_sites += site.active and total[offset] < 10
        if details:
            sites.append((position, site))
    return active, callable_sites, sites


def scan_activity(tumor, normal, reference, panel, chrom: str, start: int, stop: int,
                  length: int, initial_lod: float = _DEFAULT_TUMOR_LOD,
                  orientation: OrientationCounts | OrientationTraversal | None = None):
    active, callable_sites, sites = activity_block(tumor, normal, reference, panel, chrom, start, stop, length,
                                                  initial_lod, orientation)
    return assembly_windows(active), callable_sites, sites


def write_mutect_activity(tumor_path: Path, normal_path: Path, fasta: Path, intervals: Path,
                          output: Path, *, panel: Path | None = None, initial_lod: float = _DEFAULT_TUMOR_LOD,
                          block_size: int | None = None) -> None:
    if not np.isfinite(initial_lod) or initial_lod <= 0:
        raise ValueError("Paired-sample Mutect2 activity requires a positive initial LOD")
    if block_size is not None and block_size < 1:
        raise ValueError("Mutect2 activity block size must be positive")
    with ExitStack() as files:
        tumor = files.enter_context(pysam.AlignmentFile(str(tumor_path), "rb", require_index=True))
        normal = files.enter_context(pysam.AlignmentFile(str(normal_path), "rb", require_index=True))
        reference = files.enter_context(pysam.FastaFile(str(fasta)))
        pon = files.enter_context(pysam.VariantFile(str(panel))) if panel else None
        if (normal.references, normal.lengths) != (tumor.references, tumor.lengths):
            raise ValueError("Mutect2 activity requires matching tumor and normal BAM reference dictionaries")
        lengths = dict(zip(tumor.references, tumor.lengths, strict=True))
        windows = load_targets(intervals, lengths, join_adjacent=True)
        output.mkdir(parents=True, exist_ok=True)
        table = files.enter_context((output / "activity.tsv").open("w"))
        regions = files.enter_context((output / "active-regions.bed").open("w"))
        table.write("chrom\tposition\ttumor_depth\tnormal_depth\talt\ttumor_alt\tnormal_alt\tinitial_lod\tactive\tcallable\n")
        callable_sites = 0

        def write_sites(chrom, sites):
            for position, site in sites:
                table.write(f"{chrom}\t{position + 1}\t{site.tumor_depth}\t{site.normal_depth}\t{site.alternate}\t"
                            f"{site.tumor_alt_reads}\t{site.normal_alt_reads}\t{site.tumor_log10_odds:.9g}\t"
                            f"{int(site.active)}\t{int(site.callable)}\n")

        for chrom, first, stop in windows:
            start = first - 1
            if block_size is not None:
                positive = array("I")
                for left in range(start, stop, block_size):
                    right = min(left + block_size, stop)
                    active, count, sites = activity_block(tumor, normal, reference, pon, chrom, left, right,
                                                          lengths[chrom], initial_lod)
                    positive.extend((np.flatnonzero(active) + left + 1).tolist())
                    callable_sites += count
                    write_sites(chrom, sites)
                for lo, hi in sparse_assembly_windows(positive, start, stop, block_size=block_size):
                    regions.write(f"{chrom}\t{lo}\t{hi}\n")
                continue
            active_windows, count, details = scan_activity(
                tumor, normal, reference, pon, chrom, start, stop, lengths[chrom], initial_lod,
            )
            callable_sites += count
            write_sites(chrom, details)
            for lo, hi in active_windows:
                regions.write(f"{chrom}\t{start + lo}\t{start + hi}\n")
        (output / "callable.tsv").write_text(f"statistic\tvalue\ncallable\t{int(callable_sites)}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for item in ("tumor", "normal", "fasta", "intervals", "output"):
        parser.add_argument(item, type=Path)
    parser.add_argument("--panel", type=Path)
    parser.add_argument("--initial-lod", type=float, default=_DEFAULT_TUMOR_LOD)
    args = parser.parse_args()
    write_mutect_activity(args.tumor, args.normal, args.fasta, args.intervals, args.output,
                          panel=args.panel, initial_lod=args.initial_lod)


if __name__ == "__main__":
    main()
