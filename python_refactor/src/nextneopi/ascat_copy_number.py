"""Fit tumor cell fraction and allele-specific copy numbers to segmented ASCAT signals."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import minimum_filter

from .ascat_plots import write_fit_plots
from .ascat_qc import write_ascat_qc
from .ascat_signals import NON_PSEUDOAUTOSOMAL_X
from .task_graph import write_status


@dataclass(frozen=True, slots=True)
class Fit:
    purity: float
    grid_ploidy: float
    goodness: float
    nonaberrant: bool


def _starts(*covariates: np.ndarray) -> np.ndarray:
    changes = np.logical_or.reduce([values[1:] != values[:-1] for values in covariates])
    return np.r_[0, np.flatnonzero(changes) + 1]


def _copy_numbers(logr: np.ndarray, baf: np.ndarray, purity: np.ndarray, ploidy: np.ndarray,
                  gamma: float) -> tuple[np.ndarray, np.ndarray]:
    amount = np.exp2(logr / gamma) * ((1 - purity) * 2 + purity * ploidy)
    return (purity - 1 - (baf - 1) * amount) / purity, (purity - 1 + baf * amount) / purity


def _minima(distance: np.ndarray) -> np.ndarray:
    window = np.ones((7, 7), dtype=bool)
    window[3, 3] = False
    candidates = distance < minimum_filter(distance, footprint=window, mode="constant", cval=np.inf)
    candidates[:3, :] = candidates[-3:, :] = candidates[:, :3] = candidates[:, -3:] = False
    return np.argwhere(candidates)


def fit_grid(logr: np.ndarray, baf: np.ndarray, gamma: float = 1.0) -> tuple[Fit | None, np.ndarray | None]:
    valid = np.isfinite(logr) & np.isfinite(baf)
    logr, baf = logr[valid], baf[valid]
    if not len(baf):
        return None, None
    groups = _starts(logr, baf)
    length = np.diff(np.r_[groups, len(baf)])
    logr, baf = logr[groups], baf[groups]
    aberrant = baf != 0.5
    probes = length.sum()
    aberrant_probes = length[aberrant].sum()
    nonaberrant = aberrant_probes / probes <= 0.03 and length[aberrant].max(initial=0) / probes <= 0.005
    weights = length * np.where(aberrant, 1, 0.05)
    worst = 0.25 * weights.sum()
    ploidies = np.arange(20, 121) / 20
    purities = np.arange(10, 106) / 100
    rho = purities[None, :, None]
    psi = ploidies[:, None, None]
    major, minor = _copy_numbers(logr, baf, rho, psi, gamma)
    lower = np.where((major.sum(axis=2) < minor.sum(axis=2))[:, :, None], major, minor)
    distance = np.sum((lower - np.maximum(np.rint(lower), 0)) ** 2 * weights, axis=2)
    inside = _minima(distance)
    boundary_distance = distance.copy()
    boundary_distance[:, purities > 1] = 1e20
    with_boundary = _minima(boundary_distance)

    def eligible(row: int, col: int, phase: int) -> bool:
        density = purities[col]
        goodness = (1 - distance[row, col] / worst) * 100
        if density < 0.2 or goodness <= 80:
            return False
        major_copy, minor_copy = major[row, col], minor[row, col]
        fitted_ploidy = (major_copy + minor_copy) @ length / probes
        rounded_a, rounded_b = np.rint(major_copy), np.rint(minor_copy)
        zeros = (rounded_a == 0).astype(int) + (rounded_b == 0)
        zero_fraction = zeros @ length / probes
        aberrant_zero = zeros[aberrant] @ length[aberrant] / aberrant_probes if aberrant_probes else 0.0
        if phase == 1:
            return not nonaberrant and 1.5 < fitted_ploidy < 5.5 and zero_fraction > 0.02
        if phase == 2:
            return 1.7 < fitted_ploidy < 2.3 and aberrant_zero > 0.1
        if phase == 3:
            odd = ((rounded_a % 2 != rounded_b % 2) @ length) / probes
            return (not nonaberrant and 1.5 < fitted_ploidy < 5.5
                    and (aberrant_zero > 0.1 or zero_fraction > 0.02 or odd > 0.05))
        return 1.7 < fitted_ploidy < 2.3

    for phase, candidates in enumerate((inside, inside, with_boundary, with_boundary), 1):
        best_score = np.inf
        best = None
        for row, col in candidates:
            score = distance[row, col]
            if score <= best_score and eligible(row, col, phase):
                best_score = score
                best = Fit(float(min(purities[col], 1)), float(ploidies[row]), float((1 - score / worst) * 100),
                           bool(nonaberrant))
        if best is not None:
            return best, distance
    return None, distance


def _check_reference_state(chrom: str, start: int, end: int, sex: str, genome: str) -> tuple[bool, bool]:
    if chrom not in {"X", "Y"}:
        return True, False
    if sex == "XX":
        return chrom == "X", chrom == "Y"
    if chrom == "Y":
        return False, False
    lower, upper = NON_PSEUDOAUTOSOMAL_X[genome]
    bases_inside = max(0, min(end, upper) - max(start, lower) + 1)
    return 2 * bases_inside <= end - start + 1, False


def _segments(chromosomes: np.ndarray, positions: np.ndarray, segmented_logr: np.ndarray,
              segmented_baf: np.ndarray, fit: Fit, sex: str, genome: str, gamma: float) -> pd.DataFrame:
    starts = _starts(chromosomes, segmented_logr)
    stops = np.r_[starts[1:], len(segmented_logr)]
    baf_index = np.flatnonzero(np.isfinite(segmented_baf))
    first_baf = np.searchsorted(baf_index, starts)
    aligns = first_baf < np.searchsorted(baf_index, stops)
    baf = np.zeros(len(starts))
    baf[aligns] = segmented_baf[baf_index[first_baf[aligns]]]

    r = segmented_logr[starts]
    major, minor = _copy_numbers(r, baf, np.asarray(fit.purity), np.asarray(fit.grid_ploidy), gamma)
    for index, (start, stop) in enumerate(zip(starts, stops, strict=True)):
        diploid, null = _check_reference_state(chromosomes[start], positions[start], positions[stop - 1], sex, genome)
        if not diploid:
            normal_fraction = 1 - fit.purity
            amount = np.exp2(r[index] / gamma) * (normal_fraction * 2 + fit.purity * fit.grid_ploidy)
            major[index], minor[index] = (0.0 if null else (amount - normal_fraction) / fit.purity), 0.0

    total = np.maximum(major + minor, 0.0)
    major = np.clip(major, 0.0, total)
    minor = np.clip(minor, 0.0, total)
    rounded_a, rounded_b = np.rint(major), np.rint(minor)
    rounding_error = total - rounded_a - rounded_b
    balanced = baf == 0.5
    rounded_a += balanced & (rounding_error > 0.5)
    rounded_b -= balanced & (rounding_error < -0.5)
    return pd.DataFrame({"chr": chromosomes[starts], "startpos": positions[starts], "endpos": positions[stops - 1],
                         "nMajor": rounded_a.astype(int), "nMinor": rounded_b.astype(int), "nAraw": major,
                         "nBraw": minor, "start": starts, "stop": stops})


def write_copy_numbers(tumor_logr: Path, segmented_logr: Path, segmented_baf: Path, output: Path, sample: str,
                       *, sex: str, genome: str = "hg38", gamma: float = 1.0,
                       qc_inputs: tuple[Path, Path, Path] | None = None) -> None:
    raw = pd.read_csv(tumor_logr, sep="\t", index_col=0, dtype={"Chromosome": "str"})
    lr = pd.read_csv(segmented_logr, sep="\t", names=("id", "value"), index_col=0)["value"]
    baf = pd.read_csv(segmented_baf, sep="\t", names=("id", "value"), index_col=0)["value"]
    raw = raw.loc[lr.index]
    # The ASPCF text file records the upper BAF; the fitted representation mirrors it.
    b = 1 - baf.reindex(raw.index).to_numpy(dtype=np.float64)
    r = lr.to_numpy(dtype=np.float64)
    chrom = raw["Chromosome"].to_numpy()
    autosomes = ~np.isin(chrom, ("X", "Y"))
    fit, loss = fit_grid(r[autosomes], b[autosomes], gamma)

    output.mkdir(parents=True, exist_ok=True)
    columns = ["chr", "startpos", "endpos", "nMajor", "nMinor"]
    cnv, raw_segments = pd.DataFrame(columns=columns), pd.DataFrame(columns=[*columns, "nAraw", "nBraw"])
    purity, ploidy = 0, 0
    details = {"found": bool(fit)}
    if fit is not None:
        purity = fit.purity
        segments = _segments(chrom, raw["Position"].to_numpy(), r, b, fit, sex, genome, gamma)
        raw_segments = segments[[*columns, "nAraw", "nBraw"]].copy()
        selected = segments.loc[segments[["chr", "nMajor", "nMinor"]].ne(
            segments[["chr", "nMajor", "nMinor"]].shift()).any(axis=1)].index.to_numpy()
        cnv = segments.loc[selected, columns].copy()
        cnv["endpos"] = segments.loc[np.r_[selected[1:] - 1, len(segments) - 1], "endpos"].to_numpy()
        valid = np.isfinite(raw[sample].to_numpy(dtype=np.float64))
        count = np.diff(np.r_[0, np.cumsum(valid)][np.r_[segments["start"].to_numpy(), len(raw)]])
        ploidy = ((segments["nMajor"] + segments["nMinor"]) @ count) / count.sum()
        details.update(grid_ploidy=fit.grid_ploidy, goodness=fit.goodness, nonaberrant=fit.nonaberrant)

    cnv.to_csv(output / f"{sample}.cnvs.txt", sep="\t", index=False)
    for name, table in (("segments", cnv), ("segments_raw", raw_segments)):
        table.assign(sample=sample).to_csv(output / f"{sample}.{name}.txt", columns=["sample", *table.columns],
                                          sep="\t", index=False, float_format="%.15g")
    (output / f"{sample}.purityploidy.txt").write_text(
        f"AberrantCellFraction\tPloidy\n{purity:.15g}\t{ploidy:.15g}\n", encoding="utf-8")
    if qc_inputs is not None:
        normal_logr, tumor_baf, correction_metrics = qc_inputs
        write_ascat_qc(output / "ASCAT_results_QC_metrics.txt", sex=sex, corrected_logr=raw, normal_logr=normal_logr,
                       tumor_baf=tumor_baf, segmented_logr=lr, segmented_baf=baf, correction_metrics=correction_metrics,
                       cnv=cnv, raw_segments=raw_segments, sample=sample, purity=purity, ploidy=ploidy,
                       goodness=fit.goodness if fit is not None else None)
        write_fit_plots(output, sample, raw, cnv, raw_segments,
                        (fit.purity, fit.grid_ploidy) if fit is not None else None, loss)
    write_status(output / f"{sample}.copy-number-fit.json", details)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tumor_logr", type=Path)
    parser.add_argument("segmented_logr", type=Path)
    parser.add_argument("segmented_baf", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("sample")
    parser.add_argument("sex", choices=("XX", "XY"))
    args = parser.parse_args()
    write_copy_numbers(args.tumor_logr, args.segmented_logr, args.segmented_baf, args.output, args.sample, sex=args.sex)


if __name__ == "__main__":
    main()
