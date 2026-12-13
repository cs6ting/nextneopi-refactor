"""Segment ASCAT log ratios and B-allele frequencies with penalized least squares."""

import argparse
from math import ceil, log
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

from .ascat_signals import NON_PSEUDOAUTOSOMAL_X, r_uniform_bits
from .task_graph import write_status

HET_LENGTH = 6
WINDOW = 1000
WINDOW_BUFFER = 100


def running_median(values: np.ndarray, half_width: int = 25) -> np.ndarray:
    half = min(half_width, (len(values) - 1) // 2)
    if half < 1:
        return values.copy()
    fit = median_filter(values, size=half * 2 + 1)
    fit[:half], fit[-half:] = values[:half], values[-half:]
    edge_input = fit.copy()
    for index in range(1, half):
        width = 2 * index + 1
        fit[index] = np.median(edge_input[:width])
        fit[-index - 1] = np.median(edge_input[-width:])
    fit[0] = np.median((values[0], fit[1], fit[1] - 2 * (fit[2] - fit[1])))
    fit[-1] = np.median((values[-1], fit[-2], fit[-2] - 2 * (fit[-3] - fit[-2])))
    return fit


def _mad(values: np.ndarray) -> float:
    return float(1.4826 * np.median(np.abs(values - np.median(values)))) if len(values) else np.nan


def _noise(values: np.ndarray) -> float:
    values = values[values != 0]
    return _mad(values - running_median(values))


def _winsorize(values: np.ndarray) -> np.ndarray:
    trend = running_median(values)
    residuals = values - trend
    radius = 2.5 * _mad(residuals)
    return trend + np.clip(residuals, -radius, radius)


def pcf_boundaries(tracks: tuple[np.ndarray, ...], variances: tuple[float, ...], penalty: float,
                   minimum: int = HET_LENGTH) -> np.ndarray:
    """Return boundaries of the least-squares segmentation with a per-split penalty."""
    length = len(tracks[0])
    if length < 2 * minimum:
        return np.array([0, length])
    cumulative = [(np.r_[0, np.cumsum(track)], np.r_[0, np.cumsum(track**2)]) for track in tracks]
    costs = np.zeros(length + 1)
    previous = np.zeros(length + 1, dtype=np.int32)
    candidates = np.arange(length + 1)

    def segment_cost(stop: int, starts: np.ndarray) -> np.ndarray:
        lengths = stop - starts
        cost = np.zeros(len(starts))
        for (sums, square_sums), variance in zip(cumulative, variances, strict=True):
            total = sums[stop] - sums[starts]
            cost += (square_sums[stop] - square_sums[starts] - total * (total / lengths)) / variance
        return cost

    for stop in range(minimum, length + 1):
        starts = candidates[minimum:stop - minimum + 1]
        alternatives = candidates[:1] if not len(starts) else np.r_[0, starts]
        projected = segment_cost(stop, alternatives)
        if len(starts):
            projected[1:] += costs[starts] + penalty
        best = int(projected.argmin())
        if best == 0 and len(starts) and projected[best] == projected[1:].min():
            best = int(projected[1:].argmin()) + 1
        costs[stop] = projected[best]
        previous[stop] = alternatives[best]

    boundaries = [length]
    while boundaries[-1] > 0:
        boundaries.append(int(previous[boundaries[-1]]))
    return np.array(boundaries[::-1])


def _mean(values: np.ndarray) -> float:
    return float(np.mean(values, dtype=np.longdouble))


def _finite_mean(values: np.ndarray, fallback: float = np.nan) -> float:
    valid = values[np.isfinite(values)]
    return _mean(valid) if len(valid) else fallback


def _fit_means(values: np.ndarray, boundaries: np.ndarray) -> np.ndarray:
    levels = np.empty_like(values)
    for start, end in zip(boundaries[:-1], boundaries[1:], strict=True):
        levels[start:end] = _mean(values[start:end])
    return levels


def _fast_aspcf(logr: np.ndarray, baf: np.ndarray, penalty: int, targeted: bool,
                minimum: int = HET_LENGTH) -> tuple[np.ndarray, np.ndarray]:
    total = len(logr)
    left, right = -WINDOW_BUFFER, WINDOW - WINDOW_BUFFER
    boundaries, variances = [0], []
    flipped = np.minimum(baf, 1 - baf)
    while True:
        start, stop = max(1, left) - 1, min(right, total)
        log_window, baf_window = logr[start:stop], flipped[start:stop]
        log_sd, baf_sd = _noise(log_window), _noise(baf_window)
        if np.isfinite(log_sd) and np.isfinite(baf_sd) and log_sd > 0 and baf_sd > 0:
            local = pcf_boundaries((log_window, baf_window), (log_sd**2, baf_sd**2), penalty, minimum) + start
            use_from, use_to = max(1, left + WINDOW_BUFFER), min(total, right - WINDOW_BUFFER)
            boundaries.extend(local[(local >= use_from) & (local <= use_to) & (local > boundaries[-1])].tolist())
            variances.append(baf_sd**2)
        if right >= total + WINDOW_BUFFER:
            break
        left = min(right - 2 * WINDOW_BUFFER + 1, total - 2 * WINDOW_BUFFER)
        right = left + WINDOW
    if boundaries[-1] != total:
        boundaries.append(total)

    noise = np.sqrt(_mean(np.asarray(variances))) if variances else 0.0
    segmented_baf = np.empty_like(baf)
    for start, stop in zip(boundaries[:-1], boundaries[1:], strict=True):
        imbalance = _mean(np.abs(baf[start:stop] - 0.5))
        if np.hypot(noise, imbalance) < 2 * noise or (targeted and imbalance <= 0.05):
            imbalance = 0.0
        segmented_baf[start:stop] = 0.5 + imbalance
    return _fit_means(logr, np.asarray(boundaries)), segmented_baf


def _homozygous_runs(normal: np.ndarray, threshold: int) -> list[tuple[int, int]]:
    finite = np.flatnonzero(np.isfinite(normal))
    hom = (normal[finite] < 0.3) | (normal[finite] > 0.7)
    edges = np.r_[0, np.flatnonzero(np.diff(hom)) + 1, len(hom)]
    return [(finite[start], finite[end - 1] + 1) for start, end in zip(edges[:-1], edges[1:], strict=True)
            if end - start >= threshold and hom[start] and (end < len(hom) or finite[-1] == len(normal) - 1)]


def _breakpoint(logr: np.ndarray, left: int, right: int, before: float, after: float) -> int:
    between = logr[left + 1:right + 1]
    start_cost = np.nan_to_num(np.abs(between - before))
    end_cost = np.nan_to_num(np.abs(between - after))
    distance = np.r_[start_cost[0] + np.nansum(np.abs(logr[left] - before)),
                     np.cumsum(start_cost[:-1])]
    distance += np.r_[np.cumsum(end_cost[::-1])[::-1]]
    return left + 1 + int(np.argmin(distance))


def _refit_levels(logr: np.ndarray, levels: np.ndarray, fallback: float = np.nan) -> np.ndarray:
    starts = np.r_[0, np.flatnonzero(np.diff(levels) != 0) + 1, len(levels)]
    result = np.empty_like(levels)
    for start, stop in zip(starts[:-1], starts[1:], strict=True):
        fallback = _finite_mean(logr[start:stop], fallback)
        result[start:stop] = fallback
    return result


def _segment_region(logr: np.ndarray, baf: np.ndarray, heterozygous: np.ndarray, runs: list[tuple[int, int]],
                    penalty: int, targeted: bool) -> tuple[np.ndarray, tuple[np.ndarray, np.ndarray]]:
    het = np.flatnonzero(heterozygous & np.isfinite(logr) & np.isfinite(baf))
    selected = baf[het]
    if len(het):
        valid = np.isfinite(logr)
        lr_clamped = np.full_like(logr, np.nan)
        lr_clamped[valid] = _winsorize(logr[valid])
        baf_upper = _winsorize(np.maximum(selected, 1 - selected))
        baf_wins = np.where(selected > 0.5, baf_upper, 1 - baf_upper)
        edges = np.r_[0, (het[1:] + het[:-1] + 1) // 2, len(logr)]
        averaged = np.array([_finite_mean(lr_clamped[start:end])
                             for start, end in zip(edges[:-1], edges[1:], strict=True)])
        if len(het) < HET_LENGTH:
            fit_lr = np.full_like(averaged, _mean(averaged))
            level = _mean(baf_upper)
            fit_baf = np.full_like(averaged, 0.5 if targeted and level <= 0.55 else level)
        else:
            fit_lr, fit_baf = _fast_aspcf(averaged, baf_wins, penalty, targeted)
        splits = np.flatnonzero(np.diff(fit_lr) != 0)
        boundaries = [0, *(_breakpoint(logr, het[x], het[x + 1], fit_lr[x], fit_lr[x + 1]) for x in splits), len(logr)]
        levels = _fit_means(logr, np.asarray(boundaries))
        if np.any(~valid):
            for start, stop in zip(boundaries[:-1], boundaries[1:], strict=True):
                levels[start:stop] = _finite_mean(logr[start:stop])
    else:
        levels = np.full_like(logr, _finite_mean(logr))
        fit_baf = np.empty(0)
    for start, stop in runs:
        outer_start, outer_end = max(0, start - 100), min(len(logr), stop + 100)
        inner_start, inner_end = max(0, start - 5), min(len(logr), stop + 5)
        window = logr[outer_start:outer_end]
        valid = np.isfinite(window)
        wins = _winsorize(window[valid])
        fit = np.zeros_like(window)
        if len(wins):
            breaks = pcf_boundaries((wins,), (1.0,), penalty // 4)
            fit[valid] = _fit_means(wins, breaks)
        section = fit[inner_start - outer_start:inner_end - outer_start]
        target = levels[inner_start:inner_end]
        difference = np.abs(section - target)
        if np.all(np.isfinite(difference)) and np.count_nonzero(difference > 0.3) > 5:
            np.copyto(target, section, where=difference > 0.3)
    return levels, (het, fit_baf)


def _fill_missing(levels: np.ndarray) -> None:
    missing = (levels == 0) | ~np.isfinite(levels)
    if not np.any(missing) or np.all(missing):
        return
    boundaries = np.r_[0, np.flatnonzero(np.diff(missing)) + 1, len(levels)]
    for start, stop in zip(boundaries[:-1], boundaries[1:], strict=True):
        if not missing[start]:
            continue
        if start == 0:
            levels[start:stop] = levels[stop]
        elif stop == len(levels):
            levels[start:stop] = levels[start - 1]
        else:
            split = start + 1 if stop - start == 1 else min(stop - 1, start + ceil((stop - start) / 2) + 1)
            levels[start:split] = levels[start - 1]
            levels[split:stop] = levels[stop]


def aspcf(logr: np.ndarray, baf: np.ndarray, normal_baf: np.ndarray, chrom: np.ndarray,
          positions: np.ndarray, *, seed: int, sex: str, genome: str = "hg38",
          targeted: bool = False) -> tuple[np.ndarray, np.ndarray]:
    heterozygous = (normal_baf >= 0.3) & (normal_baf <= 0.7)
    homozygous = (normal_baf < 0.3) | (normal_baf > 0.7)
    called = np.count_nonzero(np.isfinite(normal_baf))
    proportion = np.count_nonzero(homozygous) / called if called else 0.0
    run_minimum = ceil(log(0.001, proportion)) if 0 < proportion < 1 else len(logr) + 1
    gaps = chrom[1:] != chrom[:-1]
    if not targeted:
        gaps |= np.diff(positions) >= 5_000_000
    regions = np.r_[0, np.flatnonzero(gaps) + 1, len(logr)]
    if sex == "XY":
        lo, hi = NON_PSEUDOAUTOSOMAL_X[genome]
        x = np.flatnonzero((chrom == "X") & (positions >= lo) & (positions <= hi) & np.isfinite(normal_baf))
        autosomes = ~np.isin(chrom, ("X", "Y")) & np.isfinite(normal_baf)
        if len(x) > 5 and np.any(autosomes):
            quota = round(len(x) * np.count_nonzero(heterozygous & autosomes) / np.count_nonzero(autosomes))
            ranking = np.lexsort((r_uniform_bits(seed, len(x)), np.minimum(normal_baf[x], 1 - normal_baf[x])))
            heterozygous[x] = False
            heterozygous[x[ranking[:quota]]] = True

    runs = [_homozygous_runs(normal_baf[start:stop], run_minimum)
            for start, stop in zip(regions[:-1], regions[1:], strict=True)]
    for penalty in (70, 100, 140):
        lr_fit = np.empty_like(logr)
        baf_fit = np.full_like(baf, np.nan)
        for (start, stop), homozygous_runs in zip(zip(regions[:-1], regions[1:], strict=True), runs, strict=True):
            levels, (sites, site_baf) = _segment_region(logr[start:stop], baf[start:stop], heterozygous[start:stop],
                                                       homozygous_runs, penalty, targeted)
            lr_fit[start:stop] = levels
            baf_fit[start + sites] = site_baf
        _fill_missing(lr_fit)
        lr_fit = _refit_levels(logr, lr_fit, fallback=0.0)
        if len(np.unique(lr_fit)) < 800:
            break
    return lr_fit, baf_fit


def write_segmentation(tumor_logr: Path, tumor_baf: Path, normal_baf: Path, output: Path, sample: str,
                       *, sex: str, seed: int) -> None:
    source = pd.read_csv(tumor_logr, sep="\t", index_col=0, dtype={"Chromosome": str})
    sort_rank = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24}
    source = source.assign(rank=source["Chromosome"].map(sort_rank)).dropna(subset="rank").sort_values(["rank", "Position"])
    baf, normal = (pd.read_csv(path, sep="\t", index_col=0, dtype={"Chromosome": str}).loc[source.index, sample].to_numpy()
                   for path in (tumor_baf, normal_baf))
    lr, segmented_baf = aspcf(source[sample].to_numpy(), baf, normal, source["Chromosome"].to_numpy(),
                              source["Position"].to_numpy(), seed=seed, sex=sex)
    output.mkdir(parents=True, exist_ok=True)
    ids = source.index.to_numpy()
    for name, data in (("LogR", lr), ("BAF", segmented_baf)):
        with (output / f"{sample}.{name}.PCFed.txt").open("w", encoding="utf-8") as dest:
            dest.writelines(f'"{key}"\t{value:.15g}\n' for key, value in zip(ids, data, strict=True) if np.isfinite(value))
    write_status(output / f"{sample}.segmentation.json", {"seed": seed})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tumor_logr", type=Path)
    parser.add_argument("tumor_baf", type=Path)
    parser.add_argument("normal_baf", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("sample")
    parser.add_argument("sex", choices=("XX", "XY"))
    parser.add_argument("--seed", type=int, default=int(time.time()))
    args = parser.parse_args()
    write_segmentation(args.tumor_logr, args.tumor_baf, args.normal_baf, args.output, args.sample, sex=args.sex, seed=args.seed)


if __name__ == "__main__":
    main()
