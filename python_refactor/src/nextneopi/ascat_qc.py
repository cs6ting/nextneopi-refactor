"""Summarize ASCAT signal quality and allele-specific copy-number segments."""

from pathlib import Path

import numpy as np
import pandas as pd


FIT_FIELDS = (
    "purity", "ploidy", "goodness_of_fit", "size_intermediate_segments", "size_odd_segments", "n_segs", "segs_size",
    "n_segs_1kSNP", "homdel_segs", "homdel_largest", "homdel_size", "homdel_fraction", "LOH", "mode_minA", "mode_majA",
    "WGD", "GI",
)


def _mapd(values: np.ndarray) -> float:
    changes = np.diff(values[np.isfinite(values)])
    return float(np.median(np.abs(changes))) if len(changes) else np.nan


def _runs(values: pd.Series) -> int:
    joined = values.index.str.split("_", n=1).str[0]
    if not len(values):
        return 0
    return 1 + int(np.count_nonzero((values.to_numpy()[1:] != values.to_numpy()[:-1]) | (joined[1:] != joined[:-1])))


def _allele_mode(profile: pd.DataFrame, column: str) -> int | float:
    span = profile["endpos"] - profile["startpos"]
    return int(span.groupby(profile[column].clip(upper=5)).sum().idxmax()) if len(profile) else np.nan


def _profile_metrics(cnv: pd.DataFrame, raw: pd.DataFrame, count_het: int) -> dict:
    fractional = raw[["nAraw", "nBraw"]] % 1
    intermediate = ((fractional >= 0.45) & (fractional <= 0.55)).any(axis=1)
    odd = ((cnv[["nMajor", "nMinor"]] % 2) == 1).any(axis=1)
    deletion = (cnv["nMajor"] == 0) & (cnv["nMinor"] == 0)
    span = cnv["endpos"] - cnv["startpos"] + 1
    span_deletions = span[deletion]
    segment_size = span.sum()

    profile = cnv.loc[~cnv["chr"].isin(("X", "Y"))]
    autosome_span = span.loc[profile.index]
    mode_minor, mode_major = (_allele_mode(profile, col) for col in ("nMinor", "nMajor"))
    wgd, instability = np.nan, np.nan
    if 1 <= mode_major <= 5:
        wgd = {1: 0, 2: 1}.get(mode_major, "1+")
        baseline = 1 if wgd == 0 else 2
        stable = (profile["nMajor"] == baseline) & (profile["nMinor"] == baseline)
        instability = 1 - autosome_span[stable].sum() / autosome_span.sum()
    return {
        "size_intermediate_segments": (raw.loc[intermediate, "endpos"] - raw.loc[intermediate, "startpos"] + 1).sum(),
        "size_odd_segments": span[odd].sum(), "n_segs": len(cnv), "segs_size": segment_size,
        "n_segs_1kSNP": 1_000 * len(cnv) / count_het if count_het else np.nan,
        "homdel_segs": len(span_deletions), "homdel_largest": span_deletions.max() if len(span_deletions) else 0,
        "homdel_size": span_deletions.sum(), "homdel_fraction": span_deletions.sum() / segment_size,
        "LOH": autosome_span[profile["nMinor"] == 0].sum() / autosome_span.sum() if len(profile) else np.nan,
        "mode_minA": mode_minor, "mode_majA": mode_major, "WGD": wgd, "GI": instability,
    }


def write_ascat_qc(output: Path, *, sex: str, corrected_logr: pd.DataFrame, normal_logr: Path, tumor_baf: Path,
                   segmented_logr: pd.Series, segmented_baf: pd.Series, correction_metrics: Path,
                   cnv: pd.DataFrame, raw_segments: pd.DataFrame, sample: str, purity: float, ploidy: float,
                   goodness: float | None) -> None:
    normal, baf = (pd.read_csv(path, sep="\t", usecols=[0, 3], index_col=0)[sample]
                   for path in (normal_logr, tumor_baf))
    corrected_loci = segmented_logr.index
    b = baf.loc[segmented_baf.index].to_numpy()
    correlations = pd.read_csv(correction_metrics, sep="\t", index_col=0).loc[sample].to_dict()
    log_segments, baf_segments = map(_runs, (segmented_logr, segmented_baf))
    metrics = {
        "sex": sex, "tumour_mapd": _mapd(corrected_logr.loc[corrected_loci, sample].to_numpy()),
        "normal_mapd": _mapd(normal.loc[corrected_loci].to_numpy()), **correlations,
        "n_het_SNP": len(b), "n_segs_logR": log_segments, "n_segs_BAF": baf_segments,
        "n_segs_logRBAF_diff": abs(log_segments - baf_segments),
        "frac_homo": np.count_nonzero((b < 0.1) | (b > 0.9)) / len(b) if len(b) else np.nan,
    }
    if goodness is not None and len(cnv):
        metrics.update(purity=purity, ploidy=ploidy, goodness_of_fit=goodness)
        metrics.update(_profile_metrics(cnv, raw_segments, len(b)))
    else:
        metrics.update(dict.fromkeys(FIT_FIELDS, np.nan))

    def format_value(value) -> str:
        if isinstance(value, (float, np.floating)):
            return f"{round(float(value), 4):g}" if np.isfinite(value) else "NA"
        return str(value)

    output.write_text("".join(f"{name}\t{format_value(value)}\n" for name, value in metrics.items()), encoding="utf-8")
