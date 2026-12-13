"""Sequenza result figures built from the same extraction and fit as the tables."""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen.canvas import Canvas
from scipy.stats import rankdata


INK = "#25334a"
BAND = "#d6e7f4"
BLUE = "#296f9e"
RED = "#b33848"
GRID = "#e3e9ef"
PALETTE = ("#157aa1", "#d44555", "#45834f", "#805b44", "#7955ba", "#9d7117")
MUTATION_COLORS = {key: color for color, pair in zip(
    PALETTE, ("A>C T>G", "A>G T>C", "A>T T>A", "C>A G>T", "C>G G>C", "C>T G>A"), strict=True)
                   for key in pair.split()}
DEPTH_TRACKS = ("normal_raw", "tumor_raw", "ratio_raw", "normal", "tumor", "ratio")
WINDOW_COLUMNS = ("start", "end", "mean", "q0", "q1", "N")


def window_slices(positions: np.ndarray):
    """Return 1 Mb windows with 500 kb steps and (start, end] membership."""
    last = int(positions[-1])
    edges = np.arange(1, last + 1, 500_000)
    if edges[-1] != last:
        edges = np.append(edges, last)
    if len(edges) < 3:
        return [(1, last, slice(np.searchsorted(positions, 1, side="right"), len(positions)))]
    indexes = np.searchsorted(positions, edges, side="right")
    return [(low, high, slice(i, j)) for low, high, i, j in
            zip(edges[:-2], edges[2:], indexes[:-2], indexes[2:], strict=True)]


def _depth_windows(windows, values, weights=None):
    rows = []
    for low, high, selection in windows:
        sample = values[selection]
        finite = sample[~np.isnan(sample)]
        if not len(finite):
            rows.append((low, high, np.nan, np.nan, np.nan, len(sample)))
            continue
        q0, q1 = np.quantile(finite, (0.25, 0.75))
        w = weights[selection] if weights is not None else None
        avg = np.average(sample, weights=w) if w is None or w.sum() else np.nan
        rows.append((low, high, avg, q0, q1, len(sample)))
    return np.asarray(rows)


@dataclass
class PlotData:
    chromosomes: dict = field(default_factory=dict)
    gc: dict = field(default_factory=dict)

    def add_gc(self, group, gc, depths):
        for sample, values in zip(("normal", "tumor"), depths, strict=True):
            valid = np.isfinite(values)
            depth = values[valid].astype(int)
            if not len(depth):
                continue
            size = int(depth.max()) + 1
            key = group, sample
            previous = self.gc.get(key)
            if previous is not None:
                size = max(size, previous.shape[1])
            matrix = np.bincount(gc[valid] * size + depth, minlength=101 * size).reshape(101, size)
            if previous is not None:
                matrix[:, :previous.shape[1]] += previous
            self.gc[key] = matrix

    def add_chromosome(self, chrom, frame, raw, normalized, mean_depths, ratio, baf_interval):
        pos = frame["position"].to_numpy()
        windows = window_slices(pos)
        weights = np.sqrt(raw[0])
        values = (*list(raw / mean_depths[:, None]),
                  frame["depth.ratio"].to_numpy() / (mean_depths[1] / mean_depths[0]),
                  *list(normalized), ratio)
        tracks = {name: _depth_windows(windows, value, weights if name.startswith("ratio") else None)
                  for name, value in zip(DEPTH_TRACKS, values, strict=True)}
        het = (frame["zygosity.normal"].to_numpy() != "hom") & (frame["good.reads"].to_numpy() >= 1)
        if het.any():
            af, bf, depth = (frame[name].to_numpy()[het] for name in ("Af", "Bf", "good.reads"))
            tracks["baf"] = np.array([(low, high, *baf_interval(af[s], bf[s], depth[s]), s.stop - s.start)
                                      for low, high, s in window_slices(pos[het])])
        else:
            tracks["baf"] = np.array([(pos[0], pos[-1], 0, 0, 0, 1)])
        self.chromosomes[chrom] = tracks


def _page(width, height, title):
    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)
    draw.text((width // 2, 18), title, fill=INK, font=ImageFont.load_default(size=25), anchor="mt")
    return image, draw


class Axes:
    def __init__(self, draw, box, xlim, ylim, ylabel, *, xlabel="", ticks=None, axis_labels=True):
        self.draw, self.box, self.xlim, self.ylim = draw, box, xlim, ylim
        left, top, right, bottom = box
        font = ImageFont.load_default(size=14)
        draw.text((left, top - 7), ylabel, fill=INK, font=font, anchor="lb")
        for value in np.linspace(*ylim, 5):
            y = self.y(value)
            draw.line((left, y, right, y), fill=GRID)
            draw.text((left - 6, y), f"{value:.3g}", fill=INK, font=font, anchor="rm")
        draw.line((left, top, left, bottom, right, bottom), fill=INK, width=2)
        if axis_labels:
            ticks = ticks if ticks is not None else ((n, f"{n:.3g}") for n in np.linspace(*xlim, 6))
            for n, label in ticks:
                draw.text((self.x(n), bottom + 6), label, fill=INK, font=font, anchor="mt")
        if xlabel:
            draw.text(((left + right) / 2, bottom + 29), xlabel, fill=INK, font=font, anchor="mt")

    @staticmethod
    def _coordinate(value, low, high, start, stop):
        return round(start + (stop - start) * np.clip((value - low) / max(high - low, 1e-12), 0, 1))

    def x(self, value):
        return self._coordinate(value, *self.xlim, self.box[0], self.box[2])

    def y(self, value):
        return self._coordinate(value, *self.ylim, self.box[3], self.box[1])

    def segments(self, starts, ends, values, color=RED, width=3):
        lines = ((self.x(a), self.y(v), self.x(b), self.y(v))
                 for a, b, v in zip(starts, ends, values, strict=True)
                 if np.isfinite(v) and self.ylim[0] <= v <= self.ylim[1])
        for line in lines:
            self.draw.line(line, fill=color, width=width)

    def windows(self, rows, *, mirror=False):
        rows = rows[rows[:, 5] >= 1]
        for start, end, mean, lo, hi, _ in rows:
            if mirror:
                mean, lo, hi = 1 - mean, 1 - hi, 1 - lo
            if np.isfinite([lo, hi]).all():
                y0, y1 = sorted((self.y(lo), self.y(hi)))
                self.draw.rectangle((self.x(start), y0, self.x(end), y1), fill=BAND)
        self.segments(rows[:, 0], rows[:, 1], 1 - rows[:, 2] if mirror else rows[:, 2], INK, 2)

    def point(self, x, y, *, color=INK, radius=3, hollow=False):
        if not np.isfinite([x, y]).all() or not self.ylim[0] <= y <= self.ylim[1]:
            return
        x, y = self.x(x), self.y(y)
        self.draw.ellipse((x-radius, y-radius, x+radius, y+radius),
                          fill=None if hollow else color, outline=color)

    def heat(self, image, values, color_low, color_high, *, logarithmic=False):
        low, high = np.asarray(color_low), np.asarray(color_high)
        if logarithmic:
            values = np.log1p(values)
        ceiling = np.max(values, initial=0)
        scale = values / ceiling if ceiling else values
        rgb = (low + scale[..., None] * (high - low)).astype(np.uint8)
        left, top, right, bottom = self.box
        raster = Image.fromarray(np.flipud(rgb)).resize((right-left-1, bottom-top-1), Image.Resampling.NEAREST)
        image.paste(raster, (left+1, top))

    def copy_number_axis(self, numbers, ratios):
        font = ImageFont.load_default(size=13)
        right, top = self.box[2], self.box[1]
        self.draw.text((right+6, top-7), "CN", fill=INK, font=font, anchor="lb")
        for cn, ratio in zip(numbers, ratios, strict=True):
            if self.ylim[0] <= ratio <= self.ylim[1]:
                y = self.y(ratio)
                self.draw.line((right, y, right+4, y), fill=INK)
                self.draw.text((right+8, y), str(cn), fill=INK, font=font, anchor="lm")


def _positions(end):
    return ((value, f"{value / 1e6:.0f}") for value in np.linspace(0, end, 6))


def _chromosome(title, tracks, segments, mutations, *, size=(1008, 1008), model=None):
    width, height = size
    image, draw = _page(width, height, title)
    end = tracks["ratio"][-1, 1]
    starts = np.array([s.start for s in segments])
    ends = np.array([s.end for s in segments])
    stride = (height - 68) // 3
    for i, (label, ylim) in enumerate((("Mutant allele frequency", (0, 1)),
                                      ("B allele frequency", (0, 0.5)), ("Depth ratio", (0, 2.5)))):
        top = 62 + i * stride
        axis = Axes(draw, (75, top, width - 94, top + stride - 56), (0, end), ylim, label,
                    xlabel="Position (Mb)" if i == 2 else "", ticks=_positions(end), axis_labels=i == 2)
        if i == 0:
            for mutation in mutations:
                axis.point(mutation.position, mutation.frequency, color=MUTATION_COLORS.get(mutation.change, INK))
            if mutations:
                for j, (change, color) in enumerate(zip(("A>C", "A>G", "A>T", "C>A", "C>G", "C>T"), PALETTE, strict=True)):
                    draw.text((width-86, top + 13*j), change, fill=color, font=ImageFont.load_default(size=12))
        else:
            key = "baf" if i == 1 else "ratio"
            axis.windows(tracks[key])
            axis.segments(starts, ends, np.array([getattr(s, key) for s in segments]))
        if model is not None and len(segments):
            _chromosome_model(axis, i, starts, ends, model)
    return image


def _chromosome_model(axis, panel, starts, ends, model):
    from .sequenza_fit import copy_number_states, model_points

    cellularity, ploidy, average_ratio, calls = model
    totals = np.array([call[0] for call in calls])
    model_cn = np.arange(totals.max() + 2)
    if panel == 2:
        ratio, _ = model_points(model_cn, 0, cellularity, ploidy, average_ratio)
        axis.segments(np.full(len(ratio), starts.min()), np.full(len(ratio), ends.max()), ratio, BLUE, 1)
        axis.copy_number_axis(model_cn, ratio)
        return
    if panel == 1:
        cn, minor = copy_number_states(int(model_cn[-1]))
        _, baf = model_points(cn, minor, cellularity, ploidy, average_ratio)
        for start, end, total in zip(starts, ends, totals, strict=True):
            vals = baf[cn == total]
            axis.segments(np.full(len(vals), start), np.full(len(vals), end), vals, BLUE, 1)
    else:
        for start, end, total in zip(starts, ends, totals, strict=True):
            denom = total * cellularity + 2 * (1 - cellularity)
            if denom > 0:
                vals = np.arange(total + 1) * cellularity / denom
                axis.segments(np.full(len(vals), start), np.full(len(vals), end), vals, BLUE, 1)


def _depth_page(chrom, tracks):
    image, draw = _page(1620, 1080, f"Chromosome depths  |  {chrom}")
    labels = ("Raw normal depth", "Raw tumor depth", "Raw depth ratio",
              "Normalized normal depth", "Normalized tumor depth", "Normalized depth ratio")
    end = tracks["ratio"][-1, 1]
    for i, (key, label) in enumerate(zip(DEPTH_TRACKS, labels, strict=True)):
        left, top = 76 + (i // 3) * 790, 90 + (i % 3) * 310
        axis = Axes(draw, (left, top, left+700, top+242), (0, end), (0, 2.5), label,
                    xlabel="Position (Mb)" if i % 3 == 2 else "", ticks=_positions(end),
                    axis_labels=i % 3 == 2)
        axis.windows(tracks[key])
    return image


def _gc_page(data, sample):
    image, draw = _page(1080, 540, f"GC vs depth  |  {sample}")
    for i, group in enumerate(("raw", "normalized")):
        matrix = data.gc[group, sample]
        selected = matrix.sum(axis=1) > 0
        counts = matrix[selected]
        gc = np.flatnonzero(selected)
        depth = np.arange(counts.shape[1])
        means = counts @ depth / counts.sum(axis=1)
        cumulative = counts.cumsum(axis=1)
        half = counts.sum(axis=1) / 2
        median = ((cumulative < half[:, None]).sum(axis=1) +
                  (cumulative <= half[:, None]).sum(axis=1)) / 2
        limit = max(1, round(max(means.max(), median.max()) * 1.5))
        left = 70 + i * 530
        axis = Axes(draw, (left, 92, left+444, 450), (gc.min(), gc.max()), (0, limit),
                    f"{group.title()} depth", xlabel="GC (%)")
        heat = matrix[gc.min():gc.max()+1, :limit+1].T
        if heat.shape[0] < limit + 1:
            heat = np.pad(heat, ((0, limit + 1 - heat.shape[0]), (0, 0)))
        axis.heat(image, heat, (255,255,255), (40,105,145), logarithmic=True)
        for series, color in ((means, RED), (median, "#368858")):
            points = [(axis.x(x), axis.y(y)) for x, y in zip(gc, series, strict=True)]
            if len(points) > 1:
                draw.line(points, fill=color, width=3)
        draw.text((left+8, 101), "Mean (red) / Median (green)", fill=INK, font=ImageFont.load_default(size=13))
    return image


def _grid_page(grid):
    image, draw = _page(1008, 1008, "Cellularity and ploidy")
    x, y = grid.ploidy, grid.cellularity
    p = grid.probability
    axis = Axes(draw, (95, 87, 945, 895), (x[0], x[-1]), (y[0], y[-1]),
                "Cellularity", xlabel="Ploidy")
    rank = rankdata(p.ravel()).reshape(p.shape).T / p.size
    axis.heat(image, rank, (255,255,255), (84,161,203))
    sorted_p = np.sort(p.ravel())[::-1]
    level = sorted_p[min(np.searchsorted(np.cumsum(sorted_p), 0.95), p.size-1)]
    # Interpolate crossings on the fit grid, as for a likelihood contour.
    for i, j in np.argwhere(np.any(np.stack((p[:-1,:-1] >= level, p[1:,:-1] >= level,
                                             p[1:,1:] >= level, p[:-1,1:] >= level)), axis=0)):
        corners = ((i,j), (i+1,j), (i+1,j+1), (i,j+1))
        points = []
        for (a,b), (c,d) in zip(corners, (*corners[1:], corners[0]), strict=True):
            u, v = p[a,b], p[c,d]
            if (u >= level) != (v >= level):
                t = (level-u)/(v-u)
                points.append((axis.x(x[a]+t*(x[c]-x[a])), axis.y(y[b]+t*(y[d]-y[b]))))
        for start, end in zip(points[::2], points[1::2], strict=True):
            draw.line((*start, *end), fill=RED, width=3)
    for i, j in np.argwhere(p == p.max()):
        axis.point(x[i], y[j], radius=7)
    for c, p_alt, _ in grid.alternatives()[1:]:
        axis.point(p_alt, c, radius=6, hollow=True)
    draw.text((95, 951), "Scaled likelihood rank  |  95% credible contour (red)  |  alternative solutions (open)",
              fill=INK, font=ImageFont.load_default(size=15))
    return image


def model_surface(segments, cellularity, ploidy):
    from .sequenza_fit import _posterior, copy_number_states

    baf = 0.001 + np.arange(100) * 0.005
    ratio = 0.01 + np.arange(50) * 0.05
    baf_sd = np.nanmean([s.sd_baf for s in segments])
    ratio_sd = np.nanmean([s.sd_ratio for s in segments])
    total, minor = copy_number_states()
    surface = _posterior(ratio[:, None, None], baf[None, :, None], ratio_sd / np.sqrt(10),
                         baf_sd / np.sqrt(10), total, minor, cellularity, ploidy, 1.0).max(axis=2)
    return baf, ratio, surface


def _model_page(segments, cellularity, ploidy):
    from .sequenza_fit import model_points

    image, draw = _page(864, 864, f"Model fit  |  Cellularity {cellularity:g}  |  Ploidy {ploidy:g}")
    axis = Axes(draw, (86, 86, 805, 750), (0, 0.5), (0, 2.5), "Depth ratio", xlabel="B allele frequency")
    _, _, surface = model_surface(segments, cellularity, ploidy)
    valid = np.isfinite(surface)
    levels = np.zeros_like(surface)
    if valid.any():
        levels[valid] = np.maximum(0, rankdata(surface[valid]) / valid.sum() - 0.25)
    axis.heat(image, levels, (255,255,255), (201,100,40))
    numbers = np.arange(8)
    depths, _ = model_points(numbers, 0, cellularity, ploidy)
    axis.copy_number_axis(numbers, depths)
    for segment in segments:
        axis.point(segment.baf, segment.ratio, radius=4 if segment.length_mb >= 3 else 2,
                   hollow=segment.length_mb >= 3)
    return image


def _genome_pages(data, grouped, calls, cellularity, ploidy):
    from .sequenza_fit import model_points

    has_allele_calls = any(np.isfinite(call[1]) for group in calls.values() for call in group)
    for allele_specific in ((True, False) if has_allele_calls else (False,)):
        title = "Allele-specific copy number" if allele_specific else "Total copy number"
        image, draw = _page(1620, 540, title)
        lengths = [group[-1].end for group in grouped.values()]
        offsets = np.r_[0, np.cumsum(lengths)]
        maximum = max(call[0] for group in calls.values() for call in group)
        axis = Axes(draw, (70, 76, 1550, 455), (0, offsets[-1]),
                    (-0.1 if allele_specific else 0, maximum + 0.25),
                    "Copy number", axis_labels=False)
        for i, (chrom, segments) in enumerate(grouped.items()):
            s, e = ([getattr(j, field)+offsets[i] for j in segments] for field in ("start", "end"))
            columns = np.asarray(calls[chrom])
            axis.segments(s, e, np.where(np.isnan(columns[:, 1]), columns[:, 0], columns[:, 1]) + 0.1
                          if allele_specific else columns[:, 0], RED, 4)
            if allele_specific:
                axis.segments(s, e, columns[:, 2] - 0.1, BLUE, 3)
            _chrom_label(axis, chrom, offsets[i], offsets[i+1])
        yield image
    image, draw = _page(1620, 540, "Genome-wide BAF and depth ratio")
    offsets = np.r_[0, np.cumsum([tracks["ratio"][-1, 1] for tracks in data.chromosomes.values()])]
    for j, (key, ylim, label) in enumerate((("baf", (0, 1), "Allele frequency"), ("ratio", (0, 2.5), "Depth ratio"))):
        axis = Axes(draw, (70, 76+230*j, 1550, 253+230*j), (0, offsets[-1]), ylim, label, axis_labels=False)
        for i, (chrom, tracks) in enumerate(data.chromosomes.items()):
            rows = tracks[key].copy()
            rows[:, :2] += offsets[i]
            axis.windows(rows)
            if key == "baf":
                axis.windows(rows, mirror=True)
            segments = grouped.get(chrom, ())
            s, e = ([getattr(k, field)+offsets[i] for k in segments] for field in ("start", "end"))
            values = np.array([getattr(k, key) for k in segments])
            axis.segments(s, e, values)
            if key == "baf":
                axis.segments(s, e, 1-values)
            if j:
                _chrom_label(axis, chrom, offsets[i], offsets[i+1])
        if key == "ratio":
            numbers = np.arange(8)
            depths, _ = model_points(numbers, 0, cellularity, ploidy)
            axis.segments(np.zeros(len(depths)), np.full(len(depths), offsets[-1]), depths, BLUE, 1)
            axis.copy_number_axis(numbers, depths)
    yield image


def _chrom_label(axis, chrom, start, end):
    left, right, bottom = axis.x(start), axis.x(end), axis.box[3]
    axis.draw.line((left, axis.box[1], left, bottom), fill=GRID)
    axis.draw.text(((left+right)//2, bottom+5), chrom.removeprefix("chr"), fill=INK,
                   font=ImageFont.load_default(size=13), anchor="mt")


def _bars(segments, calls):
    image, draw = _page(1008, 1008, "Genome fraction by copy number")
    totals = np.array([call[0] for call in calls])
    counts = np.unique(totals)
    lengths = np.array([s.end - s.start for s in segments])
    fractions = np.round(np.array([lengths[totals == n].sum() for n in counts]) / lengths.sum() * 100)
    axis = Axes(draw, (90, 95, 945, 887), (-0.5, len(counts)-0.5), (0, max(1, fractions.max()*1.1)),
                "Percentage (%)", xlabel="Copy number", ticks=enumerate(map(str, counts)))
    for i, fraction in enumerate(fractions):
        draw.rectangle((axis.x(i-0.32), axis.y(fraction), axis.x(i+0.32), axis.y(0)), fill=BLUE)
    return image


def _pdf(path, pages, size):
    pdf = Canvas(str(path), pagesize=size, pageCompression=1)
    pdf.setTitle(path.stem)
    for image in pages:
        pdf.drawImage(ImageReader(image), 0, 0, *size)
        pdf.showPage()
    pdf.save()


def write_plots(output: Path, case, data, segments, calls, mutations, grid, average_ratio):
    grouped, chrom_calls = {}, {}
    for segment, call in zip(segments, calls, strict=True):
        grouped.setdefault(segment.chrom, []).append(segment)
        chrom_calls.setdefault(segment.chrom, []).append(call)
    per_chrom_mutations = {}
    for mutation in mutations:
        per_chrom_mutations.setdefault(mutation.chrom, []).append(mutation)
    cellularity, ploidy = (interval[1] for interval in grid.interval())
    for chrom, tracks in data.chromosomes.items():
        _chromosome(chrom, tracks, grouped.get(chrom, ()), per_chrom_mutations.get(chrom, ()),
                    size=(1800, 600)).save(output / f"{case}_MAF_BAF_DPR_{chrom}.png")
    pages = {
        "chromosome_view": ((_chromosome(chrom, data.chromosomes[chrom], group, per_chrom_mutations.get(chrom, ()),
                                         model=(cellularity, ploidy, average_ratio, chrom_calls[chrom]))
                             for chrom, group in grouped.items()), (504, 504)),
        "chromosome_depths": ((_depth_page(chrom, data.chromosomes[chrom]) for chrom in grouped), (1080, 720)),
        "gc_plots": ((_gc_page(data, sample) for sample in ("normal", "tumor")), (720, 360)),
        "CP_contours": ((_grid_page(grid),), (504, 504)),
        "genome_view": (_genome_pages(data, grouped, chrom_calls, cellularity, ploidy), (1080, 360)),
        "CN_bars": ((_bars(segments, calls),), (504, 504)),
        "model_fit": ((_model_page(segments, cellularity, ploidy),), (432, 432)),
        "alternative_fit": ((_model_page(segments, c, p) for c, p, _ in grid.alternatives()), (504, 504)),
    }
    for name, (images, size) in pages.items():
        _pdf(output / f"{case}_{name}.pdf", images, size)
