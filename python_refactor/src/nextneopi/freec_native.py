"""Matched-normal depth, allelic imbalance, and copy-number inference."""

from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from functools import partial
from itertools import groupby, pairwise
from multiprocessing import get_context
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, ImageDraw
from pysam import AlignmentFile, FastaFile, VariantFile
from scipy.linalg import solveh_banded
from scipy.optimize import minimize_scalar
from scipy.special import xlog1py, xlogy
from scipy.stats import ks_2samp, mannwhitneyu

from .allele_count import BASE_INDEX, _count_contig
from .cnvkit_native import Bin, _bin_depth, _capture_bins
from .mpileup import mpileup_base_counts


_COPY, _MINOR = np.tril_indices(13)
_ALLOWED = _MINOR <= _COPY // 2
_COPY, _MINOR = _COPY[_ALLOWED], _MINOR[_ALLOWED]


@dataclass(frozen=True, slots=True)
class Segment:
    chrom: str
    start: int
    end: int
    first: int
    stop: int
    ratio: float
    minor_fraction: float
    informative: int
    sex_copy: int
    observations: int = 0
    ratio_noise: float = 0.08
    baf_noise: float = 0.07


@dataclass(frozen=True, slots=True)
class CopyState:
    copies: int
    minor: int
    fitted_baf: float
    uncertainty: float
    subclone_copies: int | None = None
    subclone_minor: int | None = None
    subclone_fraction: float = 0.0

    @property
    def genotype(self):
        return "A" * (self.copies - self.minor) + "B" * self.minor or "-"


def _read_chromosomes(path, fasta):
    aliases = {name.removeprefix("chr"): name for name in fasta.references}
    fasta_sizes = dict(zip(fasta.references, fasta.lengths, strict=True))
    with path.open() as source:
        for line in source:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            chromosome, size = fields[-2:]
            name = chromosome if chromosome in fasta_sizes else aliases.get(chromosome.removeprefix("chr"))
            if name is not None:
                yield name, min(int(size), fasta_sizes[name])


def _sites(record_stream, variants, chrom, starts, ends):
    contig = variants.get(chrom.removeprefix("chr"))
    if contig is None:
        return
    for entry in record_stream(contig, starts[0], ends[-1]):
        if len(entry.ref) != 1 or entry.ref not in BASE_INDEX or not entry.alts or len(entry.alts) != 1:
            continue
        alternate = entry.alts[0]
        if alternate not in BASE_INDEX or alternate == entry.ref:
            continue
        index = bisect_right(ends, entry.start)
        if index < len(starts) and starts[index] <= entry.start:
            yield entry.start, index, BASE_INDEX[entry.ref], BASE_INDEX[alternate]


def _allele_fractions(bams, snps, bins, covered, min_coverage, fasta, paired):
    """Read panel loci in batches and retain only normal heterozygotes for inference."""
    with ExitStack() as resources:
        readers = [resources.enter_context(AlignmentFile(str(path), "rb", require_index=True,
                                                        reference_filename=str(fasta))) for path in bams]
        variant = resources.enter_context(VariantFile(str(snps)))
        variants = {chrom.removeprefix("chr"): chrom for chrom in variant.header.contigs}
        try:
            variant.fetch()
            # In pysam an unindexed VCF supports a full traversal but its
            # interval traversal requires tabix or CSI.
            if variants:
                next(iter(variant.fetch(next(iter(variants.values())), 0, 1)), None)
        except (OSError, ValueError):
            # A plain VCF can be streamed once, retaining only biallelic SNPs
            # for the current chromosome.
            stream = groupby(variant, key=lambda record: record.contig)
            following = next(stream, None)
            order = {chrom: index for index, chrom in enumerate(variant.header.contigs)}

            def records(contig, start, stop):
                nonlocal following
                while following is not None and order[following[0]] < order[contig]:
                    following = next(stream, None)
                if following is not None and following[0] == contig:
                    yield from (record for record in following[1] if start <= record.start < stop)
                    following = next(stream, None)
        else:
            records = variant.fetch

        for chrom, indexed in groupby(enumerate(bins), key=lambda entry: entry[1].chrom):
            selected = [(index, row) for index, row in indexed if covered[index]]
            if not selected or any(chrom not in reader.references for reader in readers):
                continue
            indices, batch = zip(*selected, strict=True)
            starts = [row.start for row in batch]
            ends = [row.end for row in batch]
            sites = _sites(records, variants, chrom, starts, ends)
            # Reuse the CIGAR-aware counting path for sparse dbSNP positions.
            for chunk in _site_batches(sites):
                positions = sorted({position for position, *_ in chunk})
                offsets = {position: index * 4 for index, position in enumerate(positions)}
                counts = [_count_contig(reader, chrom, positions, 13, 1, 3 if paired else 0,
                                        0x4 | 0x100 | 0x200 | 0x400 | 0x800, False) for reader in readers]
                for position, index, ref, alt in chunk:
                    start = offsets[position]
                    t_ref, n_ref = (bases[start + ref] for bases in counts)
                    t_alt, n_alt = (bases[start + alt] for bases in counts)
                    tumor_depth, normal_depth = t_ref + t_alt, n_ref + n_alt
                    if min(tumor_depth, normal_depth) < max(1, min_coverage):
                        continue
                    tumor = t_alt / tumor_depth
                    het = 0.25 <= n_alt / normal_depth <= 0.75 and min(n_ref, n_alt) >= 2
                    yield indices[index], position, tumor, het and tumor_depth >= 2, t_alt, tumor_depth


def _site_batches(sites, maximum=25_000):
    batch = []
    for row in sites:
        if len(batch) >= maximum and row[0] != batch[-1][0]:
            yield batch
            batch = []
        batch.append(row)
    if batch:
        yield batch


def _minor_fraction(counts):
    """Fit the symmetric allele mixture without averaging folded noisy depths."""
    observed, depth = np.asarray(counts, dtype=float).T
    minor = np.minimum(observed, depth - observed)
    major = depth - minor
    if not np.any(minor):
        return 0.0

    def loss(fraction):
        flank_a = xlogy(minor, fraction) + xlog1py(major, -fraction)
        flank_b = xlogy(major, fraction) + xlog1py(minor, -fraction)
        return -float(np.logaddexp(flank_a, flank_b).sum())

    grid = np.linspace(0.0, 0.5, 11)
    best = int(np.argmin([loss(fraction) for fraction in grid]))
    lo, hi = grid[max(best - 1, 0)], grid[min(best + 1, len(grid) - 1)]
    candidate = minimize_scalar(loss, bounds=(lo, hi), method="bounded", options={"xatol": 1e-4}).x
    return float(min((lo, candidate, hi), key=loss))


def _pileup_chromosome(bams, fasta, snps, scratch, min_coverage, task):
    number, rows = task
    chrom = rows[0].chrom
    coverage = np.zeros((2, len(rows)), dtype=np.int64)
    bed = scratch / f"{number}.bed"
    baf_path = scratch / f"{number}.baf.tsv"
    bed.write_text("".join(f"{chrom}\t{row.start}\t{row.end}\n" for row in rows), encoding="utf-8")
    index = 0
    bin_baf = {}
    starts, ends = [row.start for row in rows], [row.end for row in rows]
    with VariantFile(str(snps)) as index_vcf, baf_path.open("w", encoding="utf-8") as output:
        names = {name.removeprefix("chr"): name for name in index_vcf.header.contigs}
        sites = _sites(index_vcf.fetch, names, chrom, starts, ends)
        site = next(sites, None)
        columns = mpileup_base_counts(bams, fasta, chrom=chrom, bed=bed, min_mapq=1, min_baseq=13)
        for _, position, _, depths in columns:
            while index < len(rows) and rows[index].end < position:
                index += 1
            if rows[index].start >= position:
                continue
            coverage[0, index] += depths[0][0]
            coverage[1, index] += depths[1][0]
            while site is not None and site[0] + 1 <= position:
                if site[0] + 1 == position:
                    _, _, ref, alt = site
                    n_ref, n_alt = depths[0][1][ref], depths[0][1][alt]
                    t_ref, t_alt = depths[1][1][ref], depths[1][1][alt]
                    if min(n_ref + n_alt, t_ref + t_alt) >= max(1, min_coverage):
                        baf = t_alt / (t_ref + t_alt)
                        output.write(f"{chrom.removeprefix('chr')}\t{position}\t{baf:.6g}\n")
                        if t_ref + t_alt >= 2 and min(n_ref, n_alt) >= 2 and 0.25 <= n_alt / (n_ref + n_alt) <= 0.75:
                            bin_baf.setdefault(index, []).append((t_alt, t_ref + t_alt))
                site = next(sites, None)
    baf = np.full(len(rows), np.nan)
    for index, values in bin_baf.items():
        baf[index] = _minor_fraction(values)
    return coverage, baf, baf_path


def _matched_depth(normal, tumor, fasta, snps, bins, workers, min_coverage, baf_output):
    chunks = [(index, tuple(rows)) for index, (_, rows) in enumerate(groupby(bins, key=lambda row: row.chrom))]
    with TemporaryDirectory(prefix="freec-coverage-") as temporary:
        counter = partial(_pileup_chromosome, (normal, tumor), fasta, snps, Path(temporary), min_coverage)
        if workers > 1:
            with ProcessPoolExecutor(max_workers=min(workers, len(chunks)), mp_context=get_context("spawn")) as pool:
                summary = list(pool.map(counter, chunks))
        else:
            summary = [counter(chunk) for chunk in chunks]
        depth, baf, paths = zip(*summary, strict=True)
        with baf_output.open("w", encoding="utf-8") as output:
            output.write("Chromosome\tPosition\tBAF\n")
            for path in paths:
                with path.open(encoding="utf-8") as source:
                    copyfileobj(source, output)
    return np.concatenate(depth, axis=1) / np.asarray([row.width for row in bins]), np.concatenate(baf)


def _lasso_boundaries(values, strength, minimum):
    """Solve one-dimensional fused lasso using a banded linear system."""
    size = len(values)
    if size < 2 * minimum:
        return [0, size]
    changes = np.diff(values)
    noise = max(0.025, 1.4826 * np.median(np.abs(changes - np.median(changes))) / np.sqrt(2))
    threshold = strength * noise * np.sqrt(2 * np.log(size))
    system = np.ones((2, size))
    system[0] = -1
    system[1] = 3
    system[1, [0, -1]] = 2
    values = np.asarray(values)
    estimate, differences, dual = values, changes.copy(), np.zeros(size - 1)
    for _ in range(400):
        adjusted = differences - dual
        rhs = values + np.r_[-adjusted[0], adjusted[:-1] - adjusted[1:], adjusted[-1]]
        estimate = solveh_banded(system, rhs, check_finite=False)
        derivative = np.diff(estimate)
        updates = derivative + dual
        after = np.sign(updates) * np.maximum(0.0, np.abs(updates) - threshold)
        dual += derivative - after
        converged = max(np.max(np.abs(after - differences)), np.max(np.abs(derivative - after))) < 1e-5
        differences = after
        if converged:
            break
    boundaries = [0]
    for index in np.argsort(-np.abs(differences), kind="stable"):
        if abs(differences[index]) < max(noise * 0.25, 0.005):
            break
        cut = int(index) + 1
        if size - cut >= minimum and all(abs(cut - previous) >= minimum for previous in boundaries):
            boundaries.append(cut)
    return sorted((*boundaries, size))


def _segments(bins, ratio, het_baf, sex, wes):
    starts = np.asarray([row.start for row in bins])
    ends = np.asarray([row.end for row in bins])
    for chrom, rows in groupby(enumerate(bins), key=lambda entry: entry[1].chrom):
        indices = np.asarray([index for index, _ in rows])
        valid = indices[np.isfinite(ratio[indices])]
        if not len(valid):
            continue
        name = chrom.removeprefix("chr")
        normal_copy = (2 if sex == "female" else 1) if name == "X" else (
            (0 if sex == "female" else 1) if name == "Y" else 2)
        signal = np.log2(np.maximum(ratio[valid], 0.015))
        # Segment allelic imbalance independently where normal heterozygotes
        # occur so a copy-neutral LOH can contribute its own breakpoints.
        boundaries = set(_lasso_boundaries(signal, 1.2 if wes else 0.8, 3))
        informative = valid[np.isfinite(het_baf[valid])]
        if len(informative) >= 6:
            minor = het_baf[informative]
            for cut in _lasso_boundaries(minor, 1.5, 3)[1:-1]:
                midpoint = (informative[cut - 1] + informative[cut] + 1) // 2
                boundary = int(np.searchsorted(valid, midpoint))
                if all(abs(boundary - current) >= 3 for current in boundaries):
                    boundaries.add(boundary)
        for first, stop in pairwise(sorted(boundaries)):
            bins_in_segment = valid[first:stop]
            first_index, last_index = int(bins_in_segment[0]), int(bins_in_segment[-1])
            baf = het_baf[bins_in_segment]
            baf = baf[np.isfinite(baf)]
            depths = ratio[bins_in_segment]
            median_ratio = float(np.median(depths))
            median_baf = float(np.median(baf)) if len(baf) else np.nan
            ratio_noise = float(np.clip(1.4826 * np.median(np.abs(depths - median_ratio)), 0.03, 0.3))
            baf_noise = float(np.clip(1.4826 * np.median(np.abs(baf - median_baf)), 0.025, 0.15)) if len(baf) else 0.07
            yield Segment(chrom, int(starts[first_index]), int(ends[last_index]), first_index, last_index + 1,
                          median_ratio, median_baf, len(baf), normal_copy, len(depths), ratio_noise, baf_noise)


def _state_costs(segment, ploidy, purity):
    mixed = (1 - purity) * segment.sex_copy + purity * _COPY
    baseline = 2 * (1 - purity) + ploidy * purity
    distance = ((segment.ratio - mixed / baseline) / segment.ratio_noise) ** 2
    if segment.informative and segment.sex_copy == 2:
        minor_expected = np.divide(1 - purity + purity * _MINOR, mixed, out=np.zeros_like(mixed), where=mixed > 0)
        support = min(1, segment.informative / 5)
        distance += support * ((segment.minor_fraction - minor_expected) / segment.baf_noise) ** 2
    return distance + 0.015 * np.abs(_COPY - ploidy)


def _subclone_state(row, ploidy, purity, index, minimum_fraction):
    copies, minor = int(_COPY[index]), int(_MINOR[index])
    normal_b = 1 - purity if row.sex_copy == 2 else 0.0
    baseline = 2 * (1 - purity) + ploidy * purity
    mixed = row.sex_copy * (1 - purity) + purity * copies
    fitted_baf = (normal_b + purity * minor) / mixed if mixed and row.sex_copy == 2 else np.nan
    costs = _state_costs(row, ploidy, purity)
    best_cost = float(costs[index])
    best = CopyState(copies, minor, fitted_baf, np.sqrt(best_cost))
    observations = row.observations or row.stop - row.first
    if observations < 5 or row.sex_copy == 0:
        return best

    # The lesser and total copy signals are linear before their division
    # into BAF. Use both to seed a continuous mixture fraction.
    total_observed = row.ratio * baseline
    allelic = row.informative >= 2 and row.sex_copy == 2
    baf_weight = min(1, row.informative / 5)
    penalty = 2 * np.log(observations) / observations
    for dominant in np.argsort(costs, kind="stable")[:4]:
        copies, minor = int(_COPY[dominant]), int(_MINOR[dominant])
        copy_delta = _COPY - copies
        minor_delta = _MINOR - minor
        mask = (np.abs(copy_delta) <= 2) & (np.abs(minor_delta) <= 1)
        mask[dominant] = False
        if not allelic:
            mask &= copy_delta != 0
        secondary = np.flatnonzero(mask)
        if not len(secondary):
            continue
        copy_slope = purity * copy_delta[secondary]
        minor_slope = purity * minor_delta[secondary]
        mixed = row.sex_copy * (1 - purity) + purity * copies
        minor_amount = normal_b + purity * minor
        total_scale = baseline * row.ratio_noise
        linear = copy_slope * (total_observed - mixed) / total_scale ** 2
        scale = (copy_slope / total_scale) ** 2
        if allelic:
            minor_scale = max(total_observed, 0.1) * row.baf_noise
            linear += baf_weight * minor_slope * (total_observed * row.minor_fraction - minor_amount) / minor_scale ** 2
            scale += baf_weight * (minor_slope / minor_scale) ** 2
        fitted = np.clip(np.divide(linear, scale, out=np.full_like(scale, minimum_fraction), where=scale > 0),
                         minimum_fraction, 0.5)
        fractions = np.clip(fitted + np.linspace(-0.06, 0.06, 13)[:, None], minimum_fraction, 0.5)
        total = mixed + fractions * copy_slope
        predicted_minor = minor_amount + fractions * minor_slope
        baf = np.divide(predicted_minor, total, out=np.zeros_like(total), where=total > 0)
        loss = ((total_observed - total) / total_scale) ** 2 + penalty + 0.015 * abs(copies - ploidy)
        if allelic:
            loss += baf_weight * ((row.minor_fraction - baf) / row.baf_noise) ** 2
        selected = np.unravel_index(loss.argmin(), loss.shape)
        if loss[selected] >= best_cost:
            continue
        best_cost = float(loss[selected])
        subclone = secondary[selected[1]]
        expected = float(baf[selected]) if row.sex_copy == 2 else np.nan
        best = CopyState(copies, minor, expected, np.sqrt(best_cost), int(_COPY[subclone]), int(_MINOR[subclone]),
                         float(fractions[selected]))
    return best


def _fit(segments, minimum_fraction):
    autosomal = [segment for segment in segments if segment.chrom.removeprefix("chr").isdigit()]
    informative = autosomal or segments
    size = sum(row.observations or row.stop - row.first for row in informative)
    grid = np.asarray([(ploidy, percent / 100) for ploidy in (2, 3, 4) for percent in range(100, 14, -1)])
    ploidies, purities = grid[:, :1], grid[:, 1:]
    loss = np.zeros(len(grid))
    for row in informative:
        loss += (row.observations or row.stop - row.first) * _state_costs(row, ploidies, purities).min(axis=1)
    loss = loss / size + 0.025 * (grid[:, 0] - 2) + 0.025 * (1 - grid[:, 1])
    ploidy, purity = grid[loss.argmin()]
    states = [int(_state_costs(segment, ploidy, purity).argmin()) for segment in segments]
    return int(ploidy), float(purity), [_subclone_state(row, ploidy, purity, index, minimum_fraction)
                                      for row, index in zip(segments, states, strict=True)]


def _reports(output, name, ratio, segments, states, neutral, ploidy):
    with (output / f"{name}.bed").open("w") as bed, (output / f"{name}.circos").open("w") as circos, \
            (output / f"{name}.pileup.gz_CNVs.p.value.txt").open("w") as significance:
        significance.write("Chromosome\tStart\tEnd\tCopyNumber\tWilcoxonPvalue\tKSPvalue\n")
        for row, state in zip(segments, states, strict=True):
            chrom = row.chrom.removeprefix("chr")
            copies = state.copies
            reference_copy = ploidy if row.sex_copy == 2 else row.sex_copy
            circos.write(f"hs{chrom}\t{row.start}\t{row.end}\t{copies}\n")
            if copies == reference_copy:
                continue
            bed.write(f"chr{chrom}\t{row.start}\t{row.end}\t{copies}\n")
            segment_values = ratio[row.first:row.stop]
            observed = segment_values[np.isfinite(segment_values)]
            if len(neutral) > 1:
                rank_p = mannwhitneyu(observed, neutral, method="asymptotic").pvalue
                ks_p = ks_2samp(observed, neutral, method="asymp").pvalue
            else:
                rank_p = ks_p = np.nan
            significance.write(f"{chrom}\t{row.start + 1}\t{row.end}\t{copies}\t{rank_p:.6g}\t{ks_p:.6g}\n")
    image = Image.new("RGB", (1400, 480), "white")
    drawing = ImageDraw.Draw(image)
    drawing.text((32, 20), name, fill="#35485d")
    drawing.line((32, 250, 1367, 250), fill="#b6c2cb")

    def x(index):
        return 32 + round(1335 * index / len(ratio))

    def y(value):
        return 250 - round(95 * np.log2(np.clip(value, 0.25, 4)))

    finite = np.flatnonzero(np.isfinite(ratio))
    for index in finite[::max(1, len(finite) // 45_000)]:
        drawing.point((x(index), y(ratio[index])), fill="#68859d")
    for row in segments:
        drawing.line((x(row.first), y(row.ratio), x(row.stop), y(row.ratio)), fill="#992e47", width=2)
    image.save(output / f"{name}.pileup.gz_ratio.png")


def write_freec(tumor: Path, normal: Path, fasta: Path, chrom_sizes: Path, snps: Path, output: Path, *,
                case: str, sex: str, paired: bool, targets: Path | None, reports: bool,
                minimum_subclone_fraction: float | None = None, depth_mode="pileup", workers=1):
    wes = targets is not None
    if minimum_subclone_fraction is None:
        minimum_subclone_fraction = 0.3 if wes else 0.2
    if not 0 < minimum_subclone_fraction <= 0.5 or workers < 1:
        raise ValueError("Control-FREEC requires a subclone fraction in (0, .5] and positive worker count")
    output.mkdir(parents=True, exist_ok=True)
    with FastaFile(str(fasta)) as reference:
        lengths = dict(_read_chromosomes(chrom_sizes, reference))
    with AlignmentFile(str(normal), "rb") as normal_reads, AlignmentFile(str(tumor), "rb") as tumor_reads:
        shared = set(normal_reads.references) & set(tumor_reads.references)
    lengths = {chrom: length for chrom, length in lengths.items() if chrom in shared}
    if targets is not None:
        bins = list(_capture_bins(targets, lengths))
    else:
        bins = [Bin(chrom, start, min(length, start + 50_000)) for chrom, length in lengths.items()
                for start in range(0, length, 50_000)]
    if not bins:
        raise ValueError("No Control-FREEC bins match the FASTA chromosome dictionary")
    prefix = output / f"{case}.pileup.gz"
    baf_output = Path(f"{prefix}_BAF.txt")
    min_coverage = 5 if wes else 0
    if depth_mode == "pileup":
        (control, sample), baf_bins = _matched_depth(normal, tumor, fasta, snps, bins, workers, min_coverage, baf_output)
    elif depth_mode == "cigar":
        control, sample = (_bin_depth(path, bins, 1) for path in (normal, tumor))
    else:
        raise ValueError(f"Unknown Control-FREEC depth mode: {depth_mode}")
    widths = np.asarray([row.width for row in bins])
    names = np.asarray([row.chrom.removeprefix("chr") for row in bins])
    autosome = np.asarray([name.isdigit() for name in names])
    if sex not in {"male", "female"}:
        x_depth = control[(names == "X") & (control > 0)]
        baseline = control[autosome & (control > 0)]
        sex = "male" if len(x_depth) and len(baseline) and np.median(x_depth) < 0.75 * np.median(baseline) else "female"
    covered = control * widths >= (50 if wes else 10)
    if sex == "female":
        covered &= names != "Y"
    normalized = np.divide(sample, control, out=np.full(len(bins), np.nan), where=covered)
    center = normalized[covered & autosome & (sample > 0)]
    if not len(center):
        center = normalized[covered & (sample > 0)]
    if not len(center):
        raise ValueError("No Control-FREEC bins have depth in both samples")
    normalized /= np.median(center)
    if sex == "male":
        # A normal male has one X/Y copy. Convert within-chromosome
        # tumor/control ratios to the autosomal diploid copy scale.
        normalized[(names == "X") | (names == "Y")] *= 0.5
    if depth_mode == "cigar":
        per_bin_baf = {}
        with baf_output.open("w", encoding="utf-8") as stream:
            stream.write("Chromosome\tPosition\tBAF\n")
            for index, position, baf, heterozygous, alt, depth in _allele_fractions(
                    (tumor, normal), snps, bins, covered, min_coverage, fasta, paired):
                chromosome = bins[index].chrom.removeprefix("chr")
                stream.write(f"{chromosome}\t{position + 1}\t{baf:.6g}\n")
                if heterozygous:
                    per_bin_baf.setdefault(index, []).append((alt, depth))
        baf_bins = np.full(len(bins), np.nan)
        for index, values in per_bin_baf.items():
            baf_bins[index] = _minor_fraction(values)
    segments = list(_segments(bins, normalized, baf_bins, sex, wes))
    ploidy, purity, states = _fit(segments, minimum_subclone_fraction)
    copy = np.full(len(bins), -1)
    fitted = np.full(len(bins), np.nan)
    estimated_baf = np.full(len(bins), np.nan)
    uncertainty = np.full(len(bins), np.nan)
    profile = ["-"] * len(bins)
    keep_neutral = np.zeros(len(bins), dtype=bool)
    with Path(f"{prefix}_CNVs").open("w") as stream, Path(f"{prefix}_subclones.txt").open("w") as subclones:
        subclones.write("Chromosome\tStart\tEnd\tCopyNumber\tGenotype\tSubcloneCopyNumber\tSubcloneGenotype\tSubcloneFraction\n")
        for row, state in zip(segments, states, strict=True):
            segment = slice(row.first, row.stop)
            copies, minor, genotype = state.copies, state.minor, state.genotype
            copy[segment], fitted[segment] = copies, row.ratio
            estimated_baf[segment], uncertainty[segment] = state.fitted_baf, state.uncertainty
            profile[segment] = [genotype] * (row.stop - row.first)
            neutral_copy = ploidy if row.sex_copy == 2 else row.sex_copy
            neutral = copies == neutral_copy
            keep_neutral[segment] = neutral and state.subclone_copies is None
            chrom = row.chrom.removeprefix("chr")
            if not neutral or (neutral_copy > 1 and row.informative and minor == 0):
                status = "gain" if copies > neutral_copy else "loss" if copies < neutral_copy else "LOH"
                stream.write(f"{chrom}\t{row.start + 1}\t{row.end}\t{copies}\t{status}\t{genotype}\n")
            if state.subclone_copies is not None:
                minor = state.subclone_minor
                subgenotype = "A" * (state.subclone_copies - minor) + "B" * minor or "-"
                subclones.write(f"{chrom}\t{row.start + 1}\t{row.end}\t{copies}\t{genotype}\t"
                                f"{state.subclone_copies}\t{subgenotype}\t{state.subclone_fraction:.6g}\n")
    with Path(f"{prefix}_ratio.txt").open("w") as stream:
        stream.write("Chromosome\tStart\tRatio\tMedianRatio\tCopyNumber\tBAF\testimatedBAF\tGenotype\tUncertainty\n")
        for i, row in enumerate(bins):
            if wes and not covered[i]:
                continue
            fields = (row.chrom.removeprefix("chr"), row.start + 1, normalized[i], fitted[i],
                      copy[i], baf_bins[i], estimated_baf[i], profile[i], uncertainty[i])
            print(*(f"{value:.6g}" if isinstance(value, float) and np.isfinite(value) else
                    "NA" if isinstance(value, float) else value for value in fields), sep="\t", file=stream)
    Path(f"{prefix}_info.txt").write_text(f"Ploidy\tContamination\n{ploidy}\t{1 - purity:.6g}\n")
    if reports:
        _reports(output, case, normalized, segments, states, normalized[keep_neutral & covered], ploidy)
