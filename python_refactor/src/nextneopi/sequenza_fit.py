"""Sequenza 3.0.0 depth-ratio and BAF segmentation and copy-number fitting."""

import argparse
import csv
from dataclasses import astuple, dataclass
from functools import lru_cache
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import binom, t

from .ascat_segmentation import _fast_aspcf, _winsorize
from ._sequenza_gaussian import density_kernel


# The teacher's SequenzaScript.R leaves the package's hg19 segmentation
# assembly at its default, including when the SEQZ coordinates are from hg38.
_P_ARM_END = dict(zip(
    (*(str(number) for number in range(1, 23)), "X", "Y"),
    (125000000, 93300000, 91000000, 50400000, 48400000, 61000000,
     59900000, 45600000, 49000000, 40200000, 53700000, 35800000,
     17900000, 17600000, 19000000, 36600000, 24000000, 17200000,
     26500000, 27500000, 13200000, 14700000, 60600000, 12500000),
    strict=True,
))
_COLUMNS = ("chromosome", "position", "depth.normal", "depth.tumor", "depth.ratio", "Af",
            "Bf", "zygosity.normal", "GC.percent", "good.reads", "AB.normal", "AB.tumor", "tumor.strand")
_SEGMENT_HEADER = ("chromosome", "start.pos", "end.pos", "Bf", "N.BAF",
                   "sd.BAF", "depth.ratio", "N.ratio", "sd.ratio")


@dataclass(frozen=True)
class Segment:
    chrom: str
    start: int
    end: int
    baf: float
    n_baf: int
    sd_baf: float
    ratio: float
    n_ratio: int
    sd_ratio: float

    @property
    def length_mb(self) -> float:
        return (self.end - self.start) / 1e6


@dataclass(frozen=True)
class Mutation:
    chrom: str
    position: int
    gc: int
    depth: int
    ratio: float
    frequency: float
    change: str


@dataclass(frozen=True)
class CopyNumberGrid:
    cellularity: np.ndarray
    ploidy: np.ndarray
    probability: np.ndarray

    def interval(self, level: float = 0.95) -> tuple[tuple[float, ...], tuple[float, ...]]:
        scores = np.sort(self.probability.ravel())[::-1]
        cutoff = scores[min(int(np.searchsorted(np.cumsum(scores), level)), len(scores) - 1)]
        result = []
        for values, profile in ((self.cellularity, self.probability.max(axis=0)),
                                (self.ploidy, self.probability.max(axis=1))):
            accepted = values[profile >= cutoff]
            result.append((accepted[0], values[profile.argmax()], accepted[-1]))
        return result[0], result[1]

    def alternatives(self) -> list[tuple[float, float, float]]:
        profile = self.probability.max(axis=1)
        peaks = np.flatnonzero(np.diff(np.sign(np.diff(profile))) == -2) + 1
        if not len(peaks):
            row, column = profile.argmax(), self.probability.max(axis=0).argmax()
            return [(self.cellularity[column], self.ploidy[row], self.probability[row, column])]
        solutions = []
        for row in peaks:
            column = self.probability[row].argmax()
            solutions.append((self.cellularity[column], self.ploidy[row], self.probability[row, column]))
        return sorted(solutions, key=lambda solution: solution[2], reverse=True)


def copy_number_states(maximum: int = 7, normal_copies: int = 2) -> tuple[np.ndarray, np.ndarray]:
    total, minor = zip(*((total, minor) for total in range(maximum + 1)
                         for minor in range(1 + (total // 2 if normal_copies == 2 else 0))))
    return np.asarray(total), np.asarray(minor)


def model_points(total, minor, cellularity, ploidy, average_ratio=1.0, normal_copies=2):
    normal_fraction = 1 - cellularity
    ratio = average_ratio * (normal_fraction + total / normal_copies * cellularity)
    ratio = ratio / (ploidy / 2 * cellularity + normal_fraction)
    with np.errstate(invalid="ignore", divide="ignore"):
        baf = (minor * cellularity + normal_fraction) / (total * cellularity + normal_copies * normal_fraction)
    if normal_copies == 1:
        baf = np.full_like(ratio, np.nan)
    return ratio, baf


def _posterior(ratios, baf, ratio_sd, baf_sd, total, minor, cellularity, ploidy, average_ratio, *,
               normal_copies=2, diploid_prior=1):
    expected_ratio, expected_baf = model_points(total, minor, cellularity, ploidy, average_ratio, normal_copies)
    priors = np.where(total == 2, diploid_prior, 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio_score = t.logpdf((np.log(expected_ratio) - np.log(ratios)) / ratio_sd, df=5)
        baf_score = t.logpdf((expected_baf - baf) / baf_sd, df=5)
    # dt2() evaluates a standardized residual without dividing the density by its scale.
    observed_baf = ~np.isnan(baf) & ~np.isnan(baf_sd)
    scores = ratio_score + np.log(priors / priors.sum()) + np.where(observed_baf, baf_score, 0)
    return np.where(np.isnan(scores), -np.inf, scores)


def fit_copy_number(segments: list[Segment], average_ratio: float, *,
                    cellularity=None, ploidy=None) -> CopyNumberGrid:
    cellularity = np.arange(10, 101) / 100 if cellularity is None else np.asarray(cellularity)
    ploidy = np.arange(10, 71) / 10 if ploidy is None else np.asarray(ploidy)
    selected = [segment for segment in segments if segment.chrom != "Y" and segment.n_ratio > 10
                and segment.n_baf > 1 and segment.length_mb >= 3]
    if not selected:
        raise ValueError("Sequenza fitting requires segments of at least 3 Mb with depth and BAF support")
    ratios, baf = (np.array([getattr(segment, field) for segment in selected])[None, :, None]
                   for field in ("ratio", "baf"))
    weight = np.sqrt([segment.length_mb for segment in selected])
    deviations = []
    for field in ("sd_ratio", "sd_baf"):
        values = np.array([getattr(segment, field) for segment in selected])
        max_sd = max((getattr(segment, field) for segment in segments
                      if np.isfinite(getattr(segment, field))), default=0)
        deviations.append((np.where(values == 0, max_sd, values) / weight)[None, :, None])

    total, minor = copy_number_states()
    surface = np.empty((len(ploidy), len(cellularity)))
    for column, fraction in enumerate(cellularity):
        scores = _posterior(ratios, baf, *deviations, total, minor, fraction,
                            ploidy[:, None, None], average_ratio, diploid_prior=2)
        surface[:, column] = scores.max(axis=-1).sum(axis=-1)
    normalizer = logsumexp(surface)
    if not np.isfinite(normalizer):
        raise ValueError("Sequenza copy-number likelihood is undefined for the input segments")
    return CopyNumberGrid(cellularity, ploidy, np.exp(surface - normalizer))


def _width(values: np.ndarray) -> float:
    ordered = np.sort(values)
    quartiles = []
    for fraction in (0.25, 0.75):
        index = (len(ordered) - 1) * fraction
        lower = ordered[int(index)]
        upper = ordered[int(np.ceil(index))]
        weight = index - int(index)
        quartiles.append(lower if lower == upper else (1 - weight) * lower + weight * upper)
    extended = values.astype(np.longdouble)
    mean = extended.sum() / len(extended)
    mean = float(mean + (extended - mean).sum() / len(extended))
    residual = extended - mean
    sd = sqrt(float((residual * residual).sum() / (len(extended) - 1)))
    low = min(sd, (quartiles[1] - quartiles[0]) / 1.34)
    return 0.9 * (low or sd or abs(values[0]) or 1) * len(values) ** -0.2


@lru_cache(maxsize=5)
def _density_twiddles(span: int) -> np.ndarray:
    """Build the radix-4 rotations, restarting the recurrence every 32 steps."""
    increment = 8.0 / span * (pi / 4)
    step_sine = sin(increment)
    step_cosine = sin(increment * 0.5)
    step_cosine = 2 * step_cosine * step_cosine
    factors = np.empty((3, span // 4, 2))
    for index in range(span // 4):
        if index % 32 == 0:
            c1, s1 = cos(index * increment), sin(index * increment)
        else:
            c1, s1 = (c1 - (step_cosine * c1 + step_sine * s1),
                      (step_sine * c1 - step_cosine * s1) + s1)
        c2, s2 = c1 * c1 - s1 * s1, 2 * (c1 * s1)
        factors[:, index] = ((c1, s1), (c2, s2), (c2 * c1 - s2 * s1, c2 * s1 + s2 * c1))
    return factors


def _density_fft(values: np.ndarray, *, inverse: bool = False) -> np.ndarray:
    """Radix-4 DIF for the 1024-point density convolution, unscaled in both directions."""
    # R 4.2 uses radix-4 butterflies for this transform size. The rounding
    # matters because an exactly flat peak is excluded if a sharp peak exists.
    work = np.array(values, dtype=np.complex128, copy=True)
    direction = 1 if inverse else -1
    span = len(work)
    stages = 0
    while span > 1:
        groups = work.reshape(-1, 4, span // 4)
        first, second, third, fourth = groups.transpose(1, 0, 2).copy()
        even_sum, odd_sum = first + third, second + fourth
        even_diff, odd_diff = first - third, second - fourth
        groups[:, 0] = even_sum + odd_sum
        rotated = direction * 1j * odd_diff
        for index, values in enumerate((even_diff + rotated, even_sum - odd_sum, even_diff - rotated), 1):
            cosine, sine = _density_twiddles(span)[index - 1].T
            sine = direction * sine
            groups[:, index].real = values.real * cosine - values.imag * sine
            groups[:, index].imag = values.real * sine + values.imag * cosine
        span //= 4
        stages += 1
    return work.reshape((4,) * stages).transpose().ravel()


def _baf_mode(af: np.ndarray, bf: np.ndarray, depth: np.ndarray) -> float:
    return _baf_interval(af, bf, depth)[0]


def _baf_interval(af: np.ndarray, bf: np.ndarray, depth: np.ndarray) -> tuple[float, float, float]:
    if len(bf) < 2:
        return (float(bf[0]) if len(bf) else np.nan,) * 3
    values, weights = np.r_[bf, af], np.tile(depth / (2 * depth.sum()), 2)
    valid = np.isfinite(values)
    values, weights = values[valid], weights[valid]
    if len(values) < 2:
        return (float(np.nanmedian(bf)) if valid.any() else np.nan,) * 3
    bandwidth = _width(values)
    start, end = values.min() - 3 * bandwidth, values.max() + 3 * bandwidth
    lo, hi = start - 4 * bandwidth, end + 4 * bandwidth
    n = 512
    bins = (values - lo) / ((hi - lo) / (n - 1))
    left = bins.astype(int)
    frac = bins - left
    histogram = np.zeros(2 * n)
    # Accumulate both contributions from each observation in input order.
    indices = np.column_stack((left, left + 1)).ravel()
    contributions = np.column_stack((weights * (1 - frac), weights * frac)).ravel()
    np.add.at(histogram, indices, contributions)
    offsets = np.arange(n + 1) * (2 * (hi - lo) / (2 * n - 1))
    left_kernel = density_kernel(offsets, bandwidth)
    kernel = np.r_[left_kernel, left_kernel[n - 1:0:-1]]
    weight_fft, kernel_fft = _density_fft(histogram), _density_fft(kernel)
    product = np.empty_like(weight_fft)
    # Keep each product rounded before addition. NumPy's complex multiply
    # may fuse operations and turn an exactly flat peak into a sharp one.
    product.real = weight_fft.real * kernel_fft.real + weight_fft.imag * kernel_fft.imag
    product.imag = weight_fft.imag * kernel_fft.real - weight_fft.real * kernel_fft.imag
    density = _density_fft(product, inverse=True).real[:n] / (2 * n)
    coords = np.linspace(start, end, n)
    x = np.linspace(lo, hi, n)
    density = np.maximum(density, 0)
    before = np.searchsorted(x, coords, side="right") - 1
    after = before + 1
    interpolated = density[before] + (density[after] - density[before]) * (
        (coords - x[before]) / (x[after] - x[before]))
    turns = np.diff(np.sign(np.diff(interpolated)))
    peaks = np.flatnonzero(turns == -2) + 1
    if not len(peaks):
        peaks = np.flatnonzero(turns == -1) + 1
    peak = int(peaks[interpolated[peaks].argmax()]) if len(peaks) else interpolated.argmax()
    mode = float(min(coords[peak], 1 - coords[peak]))
    band = coords[interpolated >= interpolated[peak] - interpolated[peak] * (1 - 0.95)]
    radius = min(band[-1] - mode, mode - band[0])
    return mode, mode - radius, mode + radius


def _arm_breaks(pos: np.ndarray, ratio: np.ndarray, baf: np.ndarray) -> list[tuple[int, int]]:
    log_ratio = np.round(_winsorize(np.log2(ratio)), 4)
    valid_baf = (baf >= 0) & (baf <= 0.5)
    typed = np.flatnonzero(valid_baf)
    if not len(typed):
        return [(int(pos[0]), int(pos[-1]))]
    after = np.minimum(np.searchsorted(pos[typed], pos), len(typed) - 1)
    before = np.maximum(after - 1, 0)
    nearest = np.where(pos - pos[typed[before]] <= pos[typed[after]] - pos, before, after)
    nearest[typed] = np.arange(len(typed))
    aggregated = np.bincount(nearest, log_ratio) / np.bincount(nearest)
    fitted, _ = _fast_aspcf(aggregated, baf[typed], 80, False, minimum=10)
    edges = np.r_[0, np.flatnonzero(np.diff(np.round(fitted[nearest], 4))) + 1, len(pos)]
    return [(int(pos[start]), int(pos[stop - 1])) for start, stop in zip(edges[:-1], edges[1:], strict=True)]


def _sample_sd(values: np.ndarray) -> float:
    values = values[np.isfinite(values)]
    return float(values.std(ddof=1)) if len(values) > 1 else np.nan


def _chromosome_segments(chrom: str, sites: pd.DataFrame, ratio: np.ndarray) -> list[Segment]:
    pos, normal, af, bf, zygosity, good = (sites[key].to_numpy() for key in
                                       ("position", "depth.normal", "Af", "Bf", "zygosity.normal", "good.reads"))
    heterozygous = (zygosity == "het") & (good >= 1)
    cutoff = _P_ARM_END.get(chrom.removeprefix("chr"), 0)
    informative = np.flatnonzero(heterozygous)
    breaks = []
    if len(informative) and np.all(np.isfinite(ratio[informative]) & (ratio[informative] > 0)):
        for arm in (informative[pos[informative] <= cutoff], informative[pos[informative] > cutoff]):
            if len(arm):
                breaks.extend(_arm_breaks(pos[arm], ratio[arm], bf[arm]))
    if not breaks:
        breaks = [(int(pos.min()), int(pos.max()))]
    result = []
    for index, (start, end) in enumerate(breaks):
        if index + 1 < len(breaks) and end == breaks[index + 1][0]:
            end -= 1
        if end <= start:
            continue
        lo, hi = np.searchsorted(pos, (start, end), side="right")
        n_ratio = int(hi - lo)
        if n_ratio * 1e6 < 2 * (end - start):
            continue
        selected = np.flatnonzero(heterozygous[lo:hi]) + lo
        weights = np.sqrt(normal[lo:hi])
        mean = np.nansum(ratio[lo:hi] * weights) / weights.sum() if weights.sum() else np.nan
        result.append(Segment(chrom, start, end, _baf_mode(af[selected], bf[selected], good[selected]),
                              len(selected), _sample_sd(bf[selected]), float(mean),
                              n_ratio, _sample_sd(ratio[lo:hi])))
    return result


def _chromosome_chunks(path: Path):
    tail = None
    for chunk in pd.read_csv(path, sep="\t", usecols=_COLUMNS, chunksize=200_000):
        if tail is not None:
            chunk = pd.concat((tail, chunk), ignore_index=True)
        ends = np.r_[0, np.flatnonzero(chunk["chromosome"].to_numpy()[1:]
                                     != chunk["chromosome"].to_numpy()[:-1]) + 1, len(chunk)]
        for start, stop in zip(ends[:-2], ends[1:-1], strict=True):
            yield chunk.iloc[start:stop]
        tail = chunk.iloc[ends[-2]:].copy()
    if tail is not None:
        yield tail


def chromosome_mutations(frame: pd.DataFrame, ratios: np.ndarray, segments: list[Segment]) -> list[Mutation]:
    eligible = ((frame["zygosity.normal"] == "hom") & (frame["AB.tumor"] != ".")
                & (frame["good.reads"] >= 40) & (frame["depth.normal"] >= 10) & (frame["Af"] <= 0.9))
    rows = frame.loc[eligible, ["chromosome", "position", "GC.percent", "good.reads",
                                "Af", "AB.normal", "AB.tumor", "tumor.strand"]]
    result = []
    sorted_segments = sorted(segments, key=lambda segment: segment.start)
    starts = np.array([segment.start for segment in sorted_segments], dtype=int)
    for values, ratio in zip(rows.itertuples(index=False, name=None), ratios[eligible], strict=True):
        chrom, pos, gc, depth, af, original, mutated, strand = values
        if not isinstance(mutated, str) or not isinstance(strand, str) or ":" in mutated:
            continue
        updated = strand.split(":", 1)[0]
        try:
            frequency, forward = float(mutated[1:]), float(updated[1:])
        except ValueError:
            continue
        if frequency < 0.1 or frequency < 0.9 * (1 - af) or not 0 < forward < 1:
            continue
        index = np.searchsorted(starts, pos, side="right") - 1
        if index >= 0 and pos <= sorted_segments[index].end:
            ratio = sorted_segments[index].ratio
        if np.isfinite(ratio):
            result.append(Mutation(str(chrom), pos, gc, depth, float(ratio), frequency, f"{original}>{mutated[0]}"))
    return result


def extract_segments(path: Path, chromosomes: tuple[str, ...] | None = None, *,
                     mutations: list[Mutation] | None = None, plot_data=None) -> tuple[list[Segment], float]:
    counts = np.zeros(101, dtype=np.int64)
    depth_totals = np.zeros((2, 101))
    for frame in pd.read_csv(path, sep="\t", usecols=("depth.normal", "depth.tumor", "GC.percent"), chunksize=200_000):
        gc = frame["GC.percent"].astype(int)
        counts += np.bincount(gc, minlength=101)
        for totals, col in zip(depth_totals, ("depth.normal", "depth.tumor"), strict=True):
            totals += np.bincount(gc, frame[col], minlength=101)
        if plot_data is not None:
            plot_data.add_gc("raw", gc.to_numpy(), frame[["depth.normal", "depth.tumor"]].to_numpy().T)
    if not counts.sum():
        raise ValueError(f"{path}: no SEQZ sites")
    with np.errstate(invalid="ignore", divide="ignore"):
        means = depth_totals / counts
    mean_depths = depth_totals.sum(axis=1) / counts.sum()
    normalized_totals = np.zeros(2)
    normalized_counts = np.zeros(2, dtype=np.int64)
    by_chromosome = {}
    mutations_by_chromosome = {}
    for frame in _chromosome_chunks(path):
        frame = frame.sort_values("position", kind="stable")
        chrom = str(frame["chromosome"].iat[0])
        if chromosomes is not None and chrom not in chromosomes:
            continue
        gc = frame["GC.percent"].astype(int)
        raw = frame[["depth.normal", "depth.tumor"]].to_numpy().T
        with np.errstate(invalid="ignore", divide="ignore"):
            normalized = raw / means[:, gc]
            ratio = np.round(normalized[1] / normalized[0], 3)
        scaled = np.round(normalized * mean_depths[:, None])
        if plot_data is not None:
            plot_data.add_gc("normalized", gc.to_numpy(), scaled)
            plot_data.add_chromosome(chrom, frame, raw, normalized, mean_depths, ratio, _baf_interval)
        present = np.isfinite(scaled)
        normalized_totals += np.where(present, scaled, 0).sum(axis=1)
        normalized_counts += present.sum(axis=1)
        by_chromosome[chrom] = _chromosome_segments(chrom, frame, ratio)
        if mutations is not None:
            mutations_by_chromosome[chrom] = chromosome_mutations(frame, ratio, by_chromosome[chrom])
    selected_order = tuple(by_chromosome) if chromosomes is None else chromosomes
    segments = [segment for chrom in selected_order if chrom in by_chromosome for segment in by_chromosome[chrom]]
    if mutations is not None:
        mutations.extend(mutation for chrom in selected_order for mutation in mutations_by_chromosome.get(chrom, ()))
    if not np.all(normalized_counts) or not np.all(mean_depths):
        raise ValueError(f"{path}: Sequenza requires coverage in both samples")
    scaled_coverage = normalized_totals / normalized_counts / mean_depths
    return segments, float(scaled_coverage[1] / scaled_coverage[0])


def _call_segment(segment: Segment, cellularity: float, ploidy: float, average_ratio: float):
    total, minor = copy_number_states(maximum=20)
    scores = _posterior(segment.ratio, segment.baf, segment.sd_ratio / np.sqrt(segment.length_mb),
                        segment.sd_baf, total, minor, cellularity, ploidy, average_ratio)
    best = scores.argmax()
    a, b = (total[best] - minor[best], minor[best]) if np.isfinite(segment.baf) else (np.nan, np.nan)
    return int(total[best]), a, b, scores[best]


def mutation_copy_number(mutation: Mutation, cellularity: float, ploidy: float, average_ratio: float):
    wt_normal = 2
    total = np.arange(1, 21)
    ratio, _ = model_points(total, np.zeros_like(total), cellularity, ploidy, average_ratio)
    ratio_score = binom.logpmf(round(100 * mutation.ratio / (1 + mutation.ratio)), 100, ratio / (1 + ratio))
    copy = int(total[ratio_score.argmax()])
    mutant = np.arange(copy + 1)
    frequencies = mutant * cellularity / (copy * cellularity + wt_normal * (1 - cellularity))
    frequencies[0] = 0.01
    prior = np.log(sum(total + 1))
    weights = ratio_score[copy - 1] - prior + binom.logpmf(round(mutation.frequency * 100), 100, frequencies)
    weights = np.maximum(weights, np.log(1e-323))
    best = int(weights.argmax())
    return wt_normal, copy, best, float(weights[best])


def _write_rows(path: Path, names, rows) -> None:
    def number(value):
        if isinstance(value, (str, int, np.integer)):
            return value
        if np.isnan(value):
            return "NA"
        if np.isinf(value):
            return "-Inf" if value < 0 else "Inf"
        return format(value, ".15g")

    with path.open("w", newline="") as handle:
        output = csv.writer(handle, delimiter="\t", lineterminator="\n")
        output.writerow(names)
        for row in rows:
            output.writerow(map(number, row))


def write_sequenza_fit(path: Path, case: str, output: Path, *, chromosomes: tuple[str, ...] | None = None,
                       plots: bool = True) -> None:
    from datetime import datetime

    from .sequenza_plots import PlotData, write_plots

    mutations = []
    plot_data = PlotData() if plots else None
    extracted, average_ratio = extract_segments(path, chromosomes, mutations=mutations, plot_data=plot_data)
    grid = fit_copy_number(extracted, average_ratio)
    cellularity_ci, ploidy_ci = grid.interval()
    # SequenzaScript.R uses sequenza.results defaults (female=TRUE and Y label "Y").
    usable = [segment for segment in extracted if segment.chrom != "Y"]
    calls = [_call_segment(segment, cellularity_ci[1], ploidy_ci[1], average_ratio) for segment in usable]
    mean_cn = np.average([call[0] for call in calls], weights=[segment.length_mb for segment in usable])
    output.mkdir(exist_ok=True, parents=True)
    _write_rows(output / f"{case}_confints_CP.txt", ("cellularity", "ploidy.estimate", "ploidy.mean.cn"),
                zip(cellularity_ci, ploidy_ci, (mean_cn,) * 3, strict=True))
    _write_rows(output / f"{case}_segments.txt", (*_SEGMENT_HEADER, "CNt", "A", "B", "LPP"),
                ((*astuple(segment), *call)
                 for segment, call in zip(usable, calls, strict=True)))
    _write_rows(output / f"{case}_cp_grid.tsv", ("ploidy", "cellularity", "probability"),
                ((p, c, grid.probability[i, j]) for i, p in enumerate(grid.ploidy)
                 for j, c in enumerate(grid.cellularity)))
    _write_rows(output / f"{case}_alternative_solutions.txt", ("cellularity", "ploidy", "SLPP"),
                grid.alternatives())
    rows = [mutation for mutation in mutations if mutation.chrom != "Y"]
    mutation_table = output / f"{case}_mutations.txt"
    if rows:
        _write_rows(mutation_table,
                    ("chromosome", "position", "GC.percent", "good.reads", "adjusted.ratio", "F", "mutation",
                     "CNn", "CNt", "Mt", "LPP"),
                    ((*astuple(mutation), *mutation_copy_number(mutation, cellularity_ci[1], ploidy_ci[1], average_ratio))
                     for mutation in rows))
    else:
        mutation_table.unlink(missing_ok=True)
    if plot_data is not None:
        write_plots(output, case, plot_data, usable, calls, rows, grid, average_ratio)
    (output / f"{case}_sequenza_log.txt").write_text(
        f"{datetime.now().astimezone():%a %b %d %H:%M:%S %Y %Z}\nSequenza version: 3.0.0 (Python)\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seqz", type=Path)
    parser.add_argument("case")
    parser.add_argument("output", type=Path)
    parser.add_argument("--chromosomes", nargs="+")
    args = parser.parse_args()
    write_sequenza_fit(args.seqz, args.case, args.output,
                       chromosomes=tuple(args.chromosomes) if args.chromosomes else None)
