"""Render ASCAT's genome-wide signal and copy-number quality plots."""

from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


BLUE, RED, GRAY = "#2367b0", "#bc3e42", "#778291"
LEFT, RIGHT, WIDTH = 70, 1630, 1670


def _new_plot(title: str, height: int) -> tuple[Image.Image, ImageDraw.ImageDraw]:
    image = Image.new("RGB", (WIDTH, height), "#ffffff")
    draw = ImageDraw.Draw(image)
    draw.text((LEFT, 20), title, fill="#151f2d", font=ImageFont.load_default(size=24))
    return image, draw


def _chart(draw: ImageDraw.ImageDraw, top: int, height: int, label: str, groups: list,
           tracks: list, limits: tuple[float, float], size: int) -> None:
    low, high = limits
    font = ImageFont.load_default(size=14)
    draw.text((LEFT, top - 24), label, fill="#151f2d", font=font)
    bottom = top + height
    for value in np.linspace(low, high, 5):
        y = bottom - round((value - low) * height / (high - low))
        draw.line((LEFT, y, RIGHT, y), fill="#e9edf1")
        draw.text((8, y - 7), f"{value:g}", fill=GRAY, font=font)

    def horizontal(probes):
        return LEFT + np.rint(probes * (RIGHT - LEFT) / max(1, size - 1)).astype(int)

    def vertical(values):
        return np.rint(bottom - (np.clip(values, low, high) - low) * height / (high - low)).astype(int)

    for chrom, start, stop in groups:
        left, right = horizontal(np.array([start, stop]))
        draw.line((left, top, left, bottom), fill="#d5dce4")
        if right - left > 16:
            draw.text(((left + right) // 2, bottom + 5), chrom, fill=GRAY, font=font, anchor="mt")
    for probes, values, color, connect in tracks:
        valid = np.isfinite(values)
        x, y = horizontal(probes[valid]), vertical(values[valid])
        points = list(zip(map(int, x), map(int, y), strict=True))
        if connect and points:
            draw.line(points, fill=color, width=2)
        else:
            draw.point(points, fill=color)


def _load_signal(path: Path, sample: str) -> pd.Series:
    return pd.read_csv(path, sep="\t", usecols=[0, 3], index_col=0)[sample]


def _sampled(series: pd.Series, index: pd.Index) -> tuple[np.ndarray, np.ndarray]:
    selection = np.linspace(0, len(series) - 1, min(len(series), 25_000)).astype(int)
    probes = index.get_indexer(series.index[selection])
    use = probes >= 0
    return probes[use], series.to_numpy()[selection][use]


def write_signal_plots(output: Path, sample: str, normal: str, corrected_path: Path) -> None:
    corrected = pd.read_csv(corrected_path, sep="\t", index_col=0, dtype={"Chromosome": str})
    index = corrected.index
    groups = [(key, int(pos[0]), int(pos[-1])) for key, pos in corrected.groupby("Chromosome", sort=False).indices.items()]
    segmented_lr, segmented_baf = (pd.read_csv(output / f"{sample}.{track}.PCFed.txt", sep="\t", header=None, index_col=0)[1]
                                    for track in ("LogR", "BAF"))
    all_baf = _load_signal(output / f"{sample}_BAF.txt", sample).loc[index]
    baseline_logr, baseline_baf = (_load_signal(output / f"{normal}_{track}.txt", sample).loc[index]
                                  for track in ("LogR", "BAF"))
    original_logr = _load_signal(output / f"{sample}_LogR.txt", sample).loc[index]
    phases = (
        ("Before_correction", "tumour", "Before correction", original_logr, all_baf),
        ("Before_correction", "germline", "Germline before correction", baseline_logr, baseline_baf),
        ("After_correction", "tumour", "After correction", corrected[sample], all_baf),
        ("After_correction", "germline", "Germline after correction", baseline_logr, baseline_baf),
        ("Segmented", "ASPCF", "Segmented", corrected[sample], all_baf),
    )
    for stage, label, title, logr, baf in phases:
        image, draw = _new_plot(f"{sample}   {title}", 540)
        log_tracks = [(*_sampled(logr, index), GRAY, False)]
        baf_tracks = [(*_sampled(baf, index), GRAY, False)]
        if stage == "Segmented":
            log_tracks.append((*_sampled(segmented_lr, index), RED, True))
            baf_tracks.append((*_sampled(segmented_baf, index), BLUE, True))
            baf_tracks.append((*_sampled(1 - segmented_baf, index), BLUE, True))
        _chart(draw, 77, 186, "LogR", groups, log_tracks, (-2.0, 2.0), len(index))
        _chart(draw, 323, 186, "B allele frequency", groups, baf_tracks, (0.0, 1.0), len(index))
        image.save(output / f"ASCAT_results_{stage}_{sample}.{label}.png")


def write_fit_plots(output: Path, sample: str, source: pd.DataFrame, rounded: pd.DataFrame, raw: pd.DataFrame,
                    fit: tuple[float, float] | None, loss: np.ndarray | None) -> None:
    index = source.index
    groups = [(key, int(pos[0]), int(pos[-1])) for key, pos in source.groupby("Chromosome", sort=False).indices.items()]
    for suffix, profile, fields in (("ASCATprofile", rounded, ("nMajor", "nMinor")),
                                    ("rawprofile", raw, ("nAraw", "nBraw"))):
        image, draw = _new_plot(f"{sample}   {'Allele-specific copy number' if suffix == 'ASCATprofile' else 'Unrounded copy number'}", 380)
        first = index.get_indexer(profile["chr"] + "_" + profile["startpos"].astype(str))
        last = index.get_indexer(profile["chr"] + "_" + profile["endpos"].astype(str))
        axes = (0.0, max(4.0, float(profile[list(fields)].max().max()))) if len(profile) else (0.0, 4.0)
        _chart(draw, 80, 270, "Major allele (blue) / minor allele (red)", groups, [], axes, len(index))
        for color, field in zip((BLUE, RED), fields, strict=True):
            for start, stop, value in zip(first, last, profile[field], strict=True):
                # Draw each interval independently so gaps remain visible.
                x1, x2 = (LEFT + round(int(probe) * (RIGHT - LEFT) / max(1, len(index) - 1)) for probe in (start, stop))
                y = 350 - round(float(value) * 270 / axes[1])
                draw.line((x1, y, max(x1 + 1, x2), y), fill=color, width=2)
        image.save(output / f"{sample}.{suffix}.png")

    image, draw = _new_plot(f"{sample}   Purity and ploidy distance", 670)
    if loss is not None:
        finite = np.isfinite(loss)
        lo, hi = np.quantile(loss[finite], [0.0, 0.99])
        grades = np.clip((loss - lo) / max(float(hi - lo), 1e-12), 0, 1)
        palette = np.array([[255, 245, 190], [23, 54, 108]])
        rgb = (palette[0] + grades[:, :, None] * (palette[1] - palette[0])).astype(np.uint8)
        field = Image.fromarray(rgb[::-1]).resize((570, 530))
        image.paste(field, (LEFT, 72))
        if fit is not None:
            purity, ploidy = fit
            x = LEFT + 569 * (purity - 0.1) / 0.95
            y = 72 + 529 * (6 - ploidy) / 5
            draw.ellipse((x - 6, y - 6, x + 6, y + 6), outline="#ffffff", width=2)
        draw.text((LEFT, 616), "Purity 0.10–1.05", fill="#151f2d", font=ImageFont.load_default(size=16))
        draw.text((655, 72), "Ploidy 6", fill="#151f2d", font=ImageFont.load_default(size=16))
        draw.text((655, 585), "Ploidy 1", fill="#151f2d", font=ImageFont.load_default(size=16))
    image.save(output / f"{sample}.sunrise.png")
