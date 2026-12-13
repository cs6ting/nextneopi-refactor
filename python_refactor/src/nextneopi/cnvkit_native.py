"""Paired tumor-normal copy-number estimates from CNVkit-style bins."""

from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from gzip import open as gzip_open
from itertools import groupby, pairwise
from pathlib import Path
import re

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
from pysam import AlignmentFile, FastaFile

from .alignment_coverage import _blocks
from .genome_intervals import no_call_runs


_BIN_COLUMNS = ("chromosome", "start", "end", "gene")
_EXCLUDED = 0x4 | 0x100 | 0x200 | 0x400 | 0x800
_GENE_NAME = re.compile(r'(?:^|;\s*)gene_name\s+"([^"]+)"')
_GENE_ID = re.compile(r'(?:^|;\s*)gene_id\s+"([^"]+)"')
_ALT_CONTIG = re.compile(r"^chrEBV$|^NC|_random$|Un_|^HLA-|_alt$|hap\d$|chrM|MT")
_MASKED_BASES = re.compile(r"N+")


@dataclass(frozen=True, slots=True)
class Bin:
    chrom: str
    start: int
    end: int
    gene: str = "-"

    @property
    def width(self):
        return self.end - self.start


def accessible_intervals(reference, min_gap=5000):
    """Yield CNVkit 0.9.12 accessible regions from an indexed reference."""
    for chrom, length in zip(reference.references, reference.lengths, strict=True):
        if _ALT_CONTIG.search(chrom):
            continue
        cursor = 0
        for start, stop in no_call_runs(reference, chrom, length, pattern=_MASKED_BASES):
            if stop - start < min_gap and start and stop < length:
                continue
            if start > cursor:
                yield Bin(chrom, cursor, start)
            cursor = stop
        if cursor < length:
            yield Bin(chrom, cursor, length)


def _capture_bins(path, lengths):
    groups = defaultdict(list)
    opener = gzip_open if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith(("#", "track ", "browser ")) or not line.strip():
                continue
            chrom, first, last, *names = line.split()
            start, stop = int(first), int(last)
            if chrom in lengths and 0 <= start < stop <= lengths[chrom]:
                groups[chrom].append(Bin(chrom, start, stop, names[0] if names and names[0] != "." else "-"))
    for chrom in lengths:
        previous = None
        for current in sorted(groups[chrom], key=lambda row: (row.start, row.end)):
            if previous is not None and current.start < previous.end:
                genes = sorted({a for a in (current.gene, previous.gene) if a != "-"})
                previous = Bin(chrom, previous.start, max(previous.end, current.end), ",".join(genes) or "-")
            else:
                if previous is not None:
                    yield previous
                previous = current
        if previous is not None:
            yield previous


def _subdivide(region, average, minimum):
    if region.width < minimum:
        return
    count = max(1, round(region.width / average))
    for i in range(count):
        yield Bin(region.chrom, region.start + i * region.width // count,
                  region.start + (i + 1) * region.width // count, region.gene)


def _off_target(access, targets, size, padding=500):
    by_chrom = defaultdict(list)
    for region in targets:
        by_chrom[region.chrom].append(region)
    after_target = {chrom: [region.end + padding for region in rows] for chrom, rows in by_chrom.items()}
    for region in access:
        cursor = region.start
        baits = by_chrom[region.chrom]
        first = bisect_right(after_target.get(region.chrom, ()), cursor)
        for index in range(first, len(baits)):
            bait = baits[index]
            if bait.start - padding >= region.end:
                break
            stop = min(region.end, bait.start - padding)
            if stop > cursor:
                yield from _subdivide(Bin(region.chrom, cursor, stop, "Antitarget"), size, max(1, size // 4))
            cursor = max(cursor, bait.end + padding)
        if cursor < region.end:
            yield from _subdivide(Bin(region.chrom, cursor, region.end, "Antitarget"), size, max(1, size // 4))


def _gene_intervals(path):
    by_chrom = defaultdict(list)
    opener = gzip_open if path.suffix in {".bgz", ".gz"} else open
    with opener(path, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, feature, start, stop, _, _, _, attributes = line.split("\t", 8)
            if feature == "gene" and (match := _GENE_NAME.search(attributes) or _GENE_ID.search(attributes)):
                by_chrom[chrom].append((int(start) - 1, int(stop), match[1]))
    return {chrom: sorted(genes) for chrom, genes in by_chrom.items()}


def _annotate(bins, gtf):
    genes = _gene_intervals(gtf)
    for chrom, on_chrom in groupby(bins, key=lambda row: row.chrom):
        available = genes.get(chrom, ())
        active = []
        following = 0
        for row in on_chrom:
            active = [gene for gene in active if gene[1] > row.start]
            while following < len(available) and available[following][0] < row.end:
                gene = available[following]
                if gene[1] > row.start:
                    active.append(gene)
                following += 1
            labels = sorted({gene[2] for gene in active if gene[0] < row.end})
            yield Bin(chrom, row.start, row.end, ",".join(labels) if labels else row.gene)


def _bin_depth(path, bins, min_mapq):
    values = np.zeros(len(bins), dtype=float)
    offset = 0
    with AlignmentFile(str(path), "rb") as source:
        references = set(source.references)
        for chrom, rows in groupby(bins, key=lambda row: row.chrom):
            batch = list(rows)
            starts = [row.start for row in batch]
            ends = [row.end for row in batch]
            if chrom in references:
                for read in source.fetch(chrom, starts[0], ends[-1]):
                    if read.flag & _EXCLUDED or read.mapping_quality < min_mapq:
                        continue
                    for first, last in _blocks(read.reference_start, read.cigartuples or ()):
                        for index in range(bisect_right(ends, first), len(starts)):
                            if starts[index] >= last:
                                break
                            values[offset + index] += min(ends[index], last) - max(starts[index], first)
            offset += len(batch)
    return values / np.asarray([row.width for row in bins])


def _reference_bias(reference, bins):
    gc, masked = [], []
    for row in bins:
        bases = reference.fetch(row.chrom, row.start, row.end)
        upper = bases.upper()
        known = sum(upper.count(base) for base in "ACGT")
        gc.append((upper.count("G") + upper.count("C")) / known if known else 0.0)
        masked.append(sum(bases.count(base) for base in "acgt") / known if known else 0.0)
    return np.array(gc), np.array(masked)


def _edge_bias(bins, margin=250):
    values = []
    for chrom, rows in groupby(bins, key=lambda row: row.chrom):
        rows = list(rows)
        widths = np.asarray([row.width for row in rows], dtype=float)
        edge = -margin / (2 * widths) + np.maximum(margin - widths, 0) ** 2 / (2 * margin * widths)
        gaps = np.array([b.start - a.end for a, b in pairwise(rows)])
        spacing = np.maximum(0, margin - gaps)
        for selected in (slice(0, -1), slice(1, None)):
            size = widths[selected]
            edge[selected] += (spacing ** 2 - np.maximum(spacing - size, 0) ** 2) / (4 * margin * size)
        values.extend(edge)
    return np.asarray(values)


def _correct(log, bias, usable):
    eligible = np.flatnonzero(usable)
    if len(eligible) < 3 or np.ptp(bias[eligible]) == 0:
        return log
    ordered = eligible[np.argsort(bias[eligible], kind="stable")]
    width = max(3, 2 * round(len(ordered) * max(0.01, len(ordered) ** -0.5) / 2) + 1)
    smoothed = pd.Series(log[ordered]).rolling(width, center=True, min_periods=1).median().to_numpy()
    result = log.copy()
    result[ordered] -= smoothed - np.median(smoothed)
    return result


def _log(depth):
    result = np.full(len(depth), -20.0)
    np.log2(depth, out=result, where=depth > 0)
    return result


def _normalized(depth, biases, usable, autosomes):
    log = _log(depth)
    if not usable.any():
        return log
    center = usable & autosomes
    log -= np.median(log[center] if center.any() else log[usable])
    for bias in biases:
        log = _correct(log, bias, usable)
    return log


def _circular_intervals(size):
    """Use dense focal intervals and progressively coarser long intervals."""
    points = np.unique(np.linspace(0, size, min(size + 1, 193), dtype=int))
    left, right = np.triu_indices(len(points), 1)
    first, last = points[left], points[right]
    if size > 192:
        coord = np.arange(size + 1)
        # Narrow events can lie wholly inside one of the coarse intervals.
        # Scan them at base resolution in probe space and use a denser
        # set of lengths than powers of two alone.
        widths = [2, 3, 4, 5, 6, 8, 10, 12]
        while widths[-1] < size // 4:
            widths.append(round(widths[-1] * 1.4))
        begins, ends = [first], [last]
        for width in widths:
            if width > size - 2:
                break
            step = max(1, width // 5)
            start = coord[:size - width + 1:step]
            begins.append(start)
            ends.append(start + width)
        first, last = np.concatenate(begins), np.concatenate(ends)
    lengths = last - first
    keep = (lengths >= 2) & (lengths <= size - 2)
    first, last, lengths = first[keep], last[keep], lengths[keep]
    return first, last, np.sqrt(size / (lengths * (size - lengths)))


def _best_interval(signal, intervals, *, refine=False):
    size = len(signal)
    first, last, scales = intervals
    if not len(first):
        return 0.0, 0, size
    centered = np.r_[0.0, np.cumsum(signal - signal.mean())]
    scores = np.abs(centered[last] - centered[first]) * scales
    selected = int(np.argmax(scores))
    lo, hi = int(first[selected]), int(last[selected])
    if not refine or size <= 192:
        return float(scores[selected]), lo, hi
    radius = max(1, min(int(np.ceil(size / 192)), (hi - lo) // 3))
    starts = np.arange(max(lo - radius, 0), min(lo + radius, size - 2) + 1)
    stops = np.arange(max(hi - radius, 2), min(hi + radius, size) + 1)
    widths = stops[None, :] - starts[:, None]
    valid = (widths >= 2) & (widths <= size - 2)
    a, b = np.nonzero(valid)
    lengths = widths[a, b]
    refined = np.abs(centered[stops[b]] - centered[starts[a]]) * np.sqrt(size / (lengths * (size - lengths)))
    best = int(np.argmax(refined))
    return float(refined[best]), int(starts[a[best]]), int(stops[b[best]])


def _smooth_outliers(signal, radius=10):
    if len(signal) < 2 * radius + 1:
        return signal
    differences = np.abs(np.diff(signal))
    noise = np.median(differences) * 1.0484
    if noise == 0:
        return signal
    windows = np.lib.stride_tricks.sliding_window_view(signal, 2 * radius + 1)
    neighbors = np.concatenate((windows[:, :radius], windows[:, radius + 1:]), axis=1)
    center = np.median(neighbors, axis=1)
    values = signal[radius:-radius]
    isolated = ((np.abs(values - windows[:, radius - 1]) > 2 * noise)
                & (np.abs(values - windows[:, radius + 1]) > 2 * noise))
    outside = (np.abs(values - center) > 4 * noise) & isolated
    result = signal.copy()
    result[radius:-radius] = np.where(outside, np.clip(values, center - 2 * noise, center + 2 * noise), values)
    return result


def _segment_boundaries(signal, seed, permutations=999, significance=0.01):
    pending = [(0, len(signal))]
    boundaries = {0, len(signal)}
    while pending:
        begin, end = pending.pop()
        local = signal[begin:end]
        if len(local) < 6 or not np.ptp(local):
            continue
        intervals = _circular_intervals(len(local))
        observed, first, last = _best_interval(local, intervals)
        if not observed:
            continue
        exceeded = 0
        possible = int(significance * (permutations + 1) - 1)
        for _ in range(permutations):
            if _best_interval(seed.permutation(local), intervals)[0] >= observed:
                exceeded += 1
            if exceeded > possible:
                break
        if exceeded > possible:
            continue
        _, first, last = _best_interval(local, intervals, refine=True)
        breaks = (begin, *(begin + cut for cut in (first, last) if 0 < cut < len(local)), end)
        boundaries.update(breaks)
        pending.extend(pairwise(breaks))
    return sorted(boundaries)


def _segments(probes, permutations=999, bootstrap=1000):
    rng = np.random.default_rng(0)
    metrics_rng = np.random.default_rng(1)
    output = []
    for chrom, block in probes.groupby("chromosome", sort=False):
        signal = block["log2"].to_numpy()
        testing_signal = _smooth_outliers(signal)
        for start, stop in pairwise(_segment_boundaries(testing_signal, rng, permutations=permutations)):
            rows = block.iloc[start:stop]
            weights = rows["weight"].to_numpy()
            log2 = float(np.average(signal[start:stop], weights=weights))
            # Bootstrap segments over their bins, preserving the depth weights.
            draws = np.empty(bootstrap)
            for first in range(0, bootstrap, 64):
                last = min(bootstrap, first + 64)
                indices = metrics_rng.integers(0, stop - start, size=(last - first, stop - start))
                draws[first:last] = np.average(signal[start:stop][indices], axis=1, weights=weights[indices])
            ci_lo, ci_hi = np.quantile(draws, (0.025, 0.975))
            pi_lo, pi_hi = np.quantile(signal[start:stop], (0.025, 0.975))
            genes = sorted({gene for label in rows["gene"] for gene in label.split(",") if gene not in {"-", "Antitarget"}})
            output.append((chrom, rows.iloc[0]["start"], rows.iloc[-1]["end"], ",".join(genes) or "-",
                           log2, float(np.average(rows["depth"], weights=weights)), stop - start, weights.sum(),
                           ci_lo, ci_hi, pi_lo, pi_hi))
    return pd.DataFrame(output, columns=(*_BIN_COLUMNS, "log2", "depth", "probes", "weight", "ci_lo", "ci_hi",
                                    "pi_lo", "pi_hi"))


def _calls(segments, purity, sex):
    rows = []
    def key(row):
        neutral_level = -1.0 if sex == "male" and row.chromosome.removeprefix("chr") == "X" else 0.0
        return row.chromosome, row.Index if row.ci_lo > neutral_level or row.ci_hi < neutral_level else -1

    for _, run in groupby(segments.itertuples(), key=key):
        parts = list(run)
        segment = parts[0]._asdict()
        if len(parts) > 1:
            weights = [part.weight for part in parts]
            segment.update(end=parts[-1].end, probes=sum(part.probes for part in parts), weight=sum(weights))
            for field in ("log2", "depth", "ci_lo", "ci_hi", "pi_lo", "pi_hi"):
                segment[field] = float(np.average([getattr(part, field) for part in parts], weights=weights))
            segment["gene"] = ",".join(sorted({name for part in parts for name in part.gene.split(",") if name != "-"})) or "-"
        rows.append(segment)
    output = pd.DataFrame(rows, columns=segments.columns)
    # The CNVkit default reference has two X copies and one Y copy.
    names = output["chromosome"].str.removeprefix("chr")
    reference = np.where(names == "Y", 1.0, 2.0)
    normal = np.where(names == "X", 2.0 if sex == "female" else 1.0,
                      np.where(names == "Y", 0.0 if sex == "female" else 1.0, 2.0))
    with np.errstate(divide="ignore"):
        absolute = np.maximum(0, (reference * np.exp2(output["log2"]) - normal * (1 - purity)) / purity)
        output["log2"] = np.log2(np.maximum(absolute, 2 ** -20) / reference)
    output["cn"] = np.rint(absolute).astype(int)
    return output


def _write_table(frame, path):
    frame.to_csv(path, sep="\t", index=False, float_format="%.8g", lineterminator="\n")


def _gene_reports(probes, segments, sex, *, threshold=0.2, minimum_probes=5):
    gains, breaks = [], []
    source = {chrom: group for chrom, group in probes.groupby("chromosome", sort=False)}
    for chrom, rows in segments.groupby("chromosome", sort=False):
        offset = 0
        previous, previous_genes = None, {}
        absolute_reference = -1.0 if sex == "male" and chrom.removeprefix("chr") == "X" else 0.0
        for segment in rows.itertuples(index=False):
            represented = defaultdict(list)
            batch = source[chrom].iloc[offset:offset + segment.probes]
            for probe in batch.itertuples(index=False):
                for gene in probe.gene.split(","):
                    if gene not in {"-", "Antitarget"}:
                        represented[gene].append(probe)
            offset += segment.probes
            if previous is not None:
                for gene in sorted(previous_genes.keys() & represented.keys()):
                    breaks.append((gene, chrom, previous_genes[gene][-1].end,
                                   segment.log2 - previous.log2, len(previous_genes[gene]), len(represented[gene])))
            previous, previous_genes = segment, represented
            if abs(segment.log2 - absolute_reference) < threshold:
                continue
            for gene, gene_probes in sorted(represented.items()):
                if len(gene_probes) < minimum_probes:
                    continue
                weight = [probe.weight for probe in gene_probes]
                depth = float(np.average([probe.depth for probe in gene_probes], weights=weight))
                gains.append((gene, chrom, gene_probes[0].start, gene_probes[-1].end,
                              segment.log2, depth, len(gene_probes), segment.probes, sum(weight)))
    return (pd.DataFrame(gains, columns=("gene", "chromosome", "start", "end", "log2", "depth", "probes",
                                         "segment_probes", "weight")),
            pd.DataFrame(breaks, columns=("gene", "chromosome", "location", "change", "probes_left", "probes_right")))


def _scatter(output, name, probes, segments):
    image = Image.new("RGB", (1400, 420), "white")
    draw = ImageDraw.Draw(image)
    draw.text((50, 14), name, fill="#172944")
    draw.line((50, 205, 1370, 205), fill="#aebbc7")
    offsets = {chrom: int(group.index[0]) for chrom, group in probes.groupby("chromosome", sort=False)}
    def point(index, value):
        return 50 + round(1320 * index / max(1, len(probes) - 1)), 205 - round(150 * np.clip(value, -3, 3) / 3)
    for index in np.linspace(0, len(probes) - 1, min(len(probes), 25_000)).astype(int):
        draw.point(point(index, probes.iloc[index]["log2"]), fill="#51718e")
    for chrom, group in segments.groupby("chromosome", sort=False):
        left = offsets[chrom]
        for segment in group.itertuples():
            right = left + segment.probes - 1
            draw.line((*point(left, segment.log2), *point(right, segment.log2)), fill="#bb4147", width=2)
            left = right + 1
    image.save(output / f"{name}_scatter.png")


def _diagram(output, name, segments, lengths):
    groups = list(segments.groupby("chromosome", sort=False))
    rows = (len(groups) + 5) // 6
    image = Image.new("RGB", (1060, max(320, rows * 258 + 50)), "white")
    drawing = ImageDraw.Draw(image)
    drawing.text((34, 20), name, fill="#172944")
    max_length = max(lengths[name] for name, _ in groups)
    for index, (chrom, block) in enumerate(groups):
        x, y = 52 + index % 6 * 168, 75 + index // 6 * 258

        def offset(position):
            return round(position * 185 / max_length)

        height = max(2, offset(lengths[chrom]))
        drawing.text((x, y - 19), chrom, fill="#172944")
        drawing.rounded_rectangle((x, y, x + 22, y + height), radius=min(7, height // 2),
                                  outline="#aebbc7", fill="#f1f4f7")
        for segment in block.itertuples():
            strength = min(1.0, abs(segment.log2) / 2)
            if strength < 0.035:
                continue
            color = (191, 66, 70) if segment.log2 > 0 else (58, 106, 158)
            shade = tuple(round(255 + (value - 255) * (0.3 + 0.7 * strength)) for value in color)
            top, bottom = y + offset(segment.start), y + offset(segment.end)
            drawing.rectangle((x + 2, top, x + 20, max(top, bottom - 1)), fill=shade)
    image.save(output / f"{name}_diagram.pdf", "PDF")


def write_cnvkit(tumor: Path, normal: Path, fasta: Path, gtf: Path, output: Path, *, targets: Path | None,
                 purity: float, sex: str, target_size=270, antitarget_size=150_000, wgs_size=5000, min_mapq=0,
                 permutations=999, bootstrap=1000):
    """Write coverage, paired reference, log ratios, segments, calls, and reports."""
    if not 0 < purity <= 1 or min(target_size, antitarget_size, wgs_size) <= 0:
        raise ValueError("CNVkit needs positive bin sizes and a tumor purity in (0, 1]")
    if permutations < 99 or bootstrap < 2:
        raise ValueError("CNVkit requires at least 99 CBS permutations and two bootstrap draws")
    output.mkdir(parents=True, exist_ok=True)
    with FastaFile(str(fasta)) as reference:
        lengths = dict(zip(reference.references, reference.lengths, strict=True))
        access = list(accessible_intervals(reference))
        (output / "access.bed").write_text("".join(f"{row.chrom}\t{row.start}\t{row.end}\n" for row in access))
        if targets is None:
            target_bins = list(_annotate((tile for region in access for tile in _subdivide(region, wgs_size, 1)), gtf))
            background = []
        else:
            capture = list(_capture_bins(targets, lengths))
            if not capture:
                raise ValueError(f"No CNVkit bait intervals from {targets} match the reference")
            target_bins = list(_annotate((tile for bait in capture for tile in _subdivide(bait, target_size, 1)), gtf))
            background = list(_off_target(access, capture, antitarget_size))
        tables = []
        for label, bins in (("target", target_bins), ("antitarget", background)):
            if not bins:
                continue
            coordinates = pd.DataFrame([(b.chrom, b.start, b.end, b.gene) for b in bins], columns=_BIN_COLUMNS)
            gc, mask = _reference_bias(reference, bins)
            control_depth, tumor_depth = (_bin_depth(path, bins, min_mapq) for path in (normal, tumor))
            for path, depth in ((normal, control_depth), (tumor, tumor_depth)):
                _write_table(coordinates.assign(depth=depth, log2=_log(depth)), output / f"{path.stem}.{label}coverage.cnn")
            bias = (gc, _edge_bias(bins)) if label == "target" and targets else (gc, mask)
            chrom_names = coordinates["chromosome"].str.removeprefix("chr")
            autosomes = ~chrom_names.isin(("X", "Y", "M", "MT")).to_numpy()
            if sex not in {"male", "female"}:
                x_depth = control_depth[(chrom_names == "X") & (control_depth > 0)]
                autosomal_depth = control_depth[autosomes & (control_depth > 0)]
                if len(x_depth) and len(autosomal_depth):
                    sex = "male" if np.median(x_depth) < 0.75 * np.median(autosomal_depth) else "female"
            valid = control_depth > 0
            if sex == "female":
                valid &= (chrom_names != "Y").to_numpy()
            baseline = _normalized(control_depth, bias, valid, autosomes)
            usable = valid & (baseline >= -5) & (mask <= 0.99)
            observed = _normalized(tumor_depth, bias, usable & (tumor_depth > 0), autosomes)
            control = coordinates.assign(log2=baseline, depth=control_depth, gc=gc, rmask=mask, spread=0.0)
            paired = coordinates.assign(log2=observed - baseline, depth=tumor_depth,
                                        weight=np.clip(np.sqrt(control_depth / max(1, np.median(control_depth))), 0.01, 1.0))
            tables.append((control, paired.loc[usable]))
    if not tables or not any(len(probes) for _, probes in tables):
        raise ValueError("No CNVkit bins have sufficient matched-normal coverage")
    control, probes = (pd.concat(frames, ignore_index=True) for frames in zip(*tables, strict=True))
    contig_order = {name: i for i, name in enumerate(lengths)}
    control = control.sort_values(["chromosome", "start"], key=lambda col: col.map(contig_order) if col.name == "chromosome" else col)
    probes = probes.sort_values(["chromosome", "start"], key=lambda col: col.map(contig_order) if col.name == "chromosome" else col)
    probes.reset_index(drop=True, inplace=True)
    if sex not in {"male", "female"}:
        sex = "female"
    autosomes = ~probes["chromosome"].str.removeprefix("chr").isin(("X", "Y", "M", "MT"))
    probes["log2"] -= probes.loc[autosomes, "log2"].median() if autosomes.any() else probes["log2"].median()
    if sex == "male":
        # The matched normal has one X copy. Put ratios on the default
        # two-X reference scale before applying the purity correction.
        probes.loc[probes["chromosome"].str.removeprefix("chr") == "X", "log2"] -= 1
    name = tumor.stem
    segments = _segments(probes, permutations=permutations, bootstrap=bootstrap)
    called = _calls(segments, purity, sex)
    _write_table(control, output / "reference.cnn")
    _write_table(probes, output / f"{name}.cnr")
    _write_table(segments, output / f"{name}.cns")
    _write_table(called, output / f"{name}.call.cns")
    gains, breaks = _gene_reports(probes, segments, sex)
    _write_table(gains, output / f"{name}_gainloss.tsv")
    _write_table(breaks, output / f"{name}_breaks.tsv")
    _scatter(output, name, probes, segments)
    _diagram(output, name, called, lengths)
