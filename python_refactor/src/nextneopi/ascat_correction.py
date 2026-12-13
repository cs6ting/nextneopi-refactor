"""Correct tumor log ratios for GC composition and replication timing."""

import argparse
from io import BytesIO
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.linalg import lstsq


def _reference_values(path: Path, index: pd.Index) -> pd.DataFrame:
    wanted = {locus.removeprefix("chr").encode("ascii") for locus in index}
    with path.open("rb") as stream:
        selected = bytearray(stream.readline())
        for line in stream:
            locus, _, _ = line.partition(b"\t")
            if locus.removeprefix(b"chr") in wanted:
                selected.extend(line)
    table = pd.read_csv(BytesIO(selected), sep="\t", index_col=0, dtype={"Chr": str})
    table.index = table.index.str.removeprefix("chr")
    return table


def _correlations(table: pd.DataFrame, target: np.ndarray) -> pd.Series:
    values = table.to_numpy(dtype=np.float64)
    complete = np.isfinite(values).all(axis=1) & np.isfinite(target)
    values, target = values[complete], target[complete]
    if len(target) < 2:
        raise ValueError("ASCAT correction requires two or more complete reference loci")
    values -= values.mean(axis=0)
    target -= target.mean()
    products = np.sqrt(np.einsum("ij,ij->j", values, values) * (target @ target))
    numerator = np.abs(target @ values)
    result = np.divide(numerator, products, out=np.full_like(numerator, np.nan), where=products > 0)
    return pd.Series(result, index=table.columns)


def natural_cubic_basis(values: np.ndarray) -> np.ndarray:
    """Return an intercept-including natural cubic spline basis with five columns."""
    boundary = np.array([values.min(), values.max()])
    if boundary[0] == boundary[-1]:
        raise ValueError("ASCAT spline correction requires a nonconstant reference signal")
    interior = np.quantile(values, (0.25, 0.5, 0.75))
    # Repeated boundary observations can put a quantile exactly on a boundary.
    for location, side in ((boundary[0], 1), (boundary[1], -1)):
        tied = interior == location
        if np.any(tied):
            available = interior[~tied]
            if not len(available):
                raise ValueError("All ASCAT spline knots coincide with a reference boundary")
            gap = abs(available[0 if side > 0 else -1] - location)
            interior[tied] = location + side * gap / 8
    knots = np.concatenate((np.repeat(boundary[0], 4), interior, np.repeat(boundary[1], 4)))
    basis = BSpline.design_matrix(values, knots, 3).toarray()
    second_derivative = BSpline(knots, np.eye(basis.shape[1]), 3)(boundary, nu=2)
    orthogonal, _ = np.linalg.qr(second_derivative.T, mode="complete")
    return basis @ orthogonal[:, 2:]


def _window_bounds(columns: pd.Index) -> tuple[int, int]:
    short = [i for i, label in enumerate(columns) if re.fullmatch(r"X?1(?:[06]00bp|kb)", label)]
    long = [i for i, label in enumerate(columns) if re.fullmatch(r"X?10(?:(?:00|24)00bp|0kb)", label)]
    if len(short) != 1 or len(long) != 1 or long[0] < short[0] + 2:
        raise ValueError("ASCAT GC reference must provide 1 kb and 100 kb window boundaries")
    return short[0], long[0]


def correct_log_ratios(tumor_logr: Path, gc_reference: Path, replication_reference: Path, output: Path,
                       metrics: Path) -> None:
    source = pd.read_csv(tumor_logr, sep="\t", index_col=0, dtype={"Chromosome": "str"})
    key = source.index.str.removeprefix("chr")
    gc = _reference_values(gc_reference, key)
    use = key.isin(gc.index)
    if np.count_nonzero(use) <= len(source) / 10:
        raise ValueError("ASCAT GC reference overlaps at most one tenth of the input loci")
    source = source.loc[use].copy()
    key = key[use]
    gc = gc.loc[key]
    reference_rt = _reference_values(replication_reference, key)
    if not key.isin(reference_rt.index).all():
        raise ValueError("ASCAT replication-timing reference is missing loci from the GC reference")
    reference_rt = reference_rt.loc[key]
    autosomes = ~gc.iloc[:, 0].astype(str).str.removeprefix("chr").isin(("X", "Y")).to_numpy()
    gc, rt = gc.iloc[:, 2:], reference_rt.iloc[:, 2:]
    short_bound, long_bound = _window_bounds(gc.columns)
    metric_rows = []
    for sample in source.columns[2:]:
        before = source[sample].to_numpy(dtype=np.float64)
        corr_gc = _correlations(gc.iloc[autosomes], before[autosomes])
        short = corr_gc.iloc[:short_bound + 1].idxmax()
        long = corr_gc.iloc[short_bound + 2:long_bound + 1].idxmax()
        corr_rt = _correlations(rt.iloc[autosomes], before[autosomes])
        replication = corr_rt.idxmax()
        predictors = (gc[short].to_numpy(), gc[long].to_numpy(), rt[replication].to_numpy())
        usable = np.logical_and.reduce([np.isfinite(values) for values in (before, *predictors)])
        terms = []
        for values in predictors:
            available = np.isfinite(values)
            terms.append(natural_cubic_basis(values[available])[usable[available]])
        design = np.column_stack((np.ones(int(usable.sum())), *terms))
        coefficients, *_ = lstsq(design, before[usable], cond=1e-7)
        corrected = np.full_like(before, np.nan)
        corrected[usable] = before[usable] - design @ coefficients
        source[sample] = corrected
        final_gc = _correlations(gc[[short, long]], corrected)
        final_rt = _correlations(rt[[replication]], corrected)
        metric_rows.append({
            "sample": sample,
            "GC_correction_before": f"{short}={round(corr_gc[short], 4):g} / {long}={round(corr_gc[long], 4):g}",
            "GC_correction_after": f"{short}={round(final_gc[short], 4):g} / {long}={round(final_gc[long], 4):g}",
            "RT_correction_before": f"{replication}={round(corr_rt[replication], 4):g}",
            "RT_correction_after": f"{replication}={round(final_rt[replication], 4):g}",
        })
    output.parent.mkdir(parents=True, exist_ok=True)
    source.to_csv(output, sep="\t", na_rep="NA", float_format="%.15g")
    pd.DataFrame(metric_rows).to_csv(metrics, sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tumor_logr", type=Path)
    parser.add_argument("gc_reference", type=Path)
    parser.add_argument("replication_reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("metrics", type=Path)
    args = parser.parse_args()
    correct_log_ratios(args.tumor_logr, args.gc_reference, args.replication_reference, args.output, args.metrics)


if __name__ == "__main__":
    main()
