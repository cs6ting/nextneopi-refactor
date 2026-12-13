"""Calculate the default FastQC 0.12.1 short-read statistics in Python."""

from bisect import bisect_left
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from html import escape
from itertools import accumulate
from math import ceil, exp, expm1, floor, log1p, nan, pi, sqrt
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np

try:
    from numba import njit
except ImportError:
    njit = None

FASTQC_VERSION = "0.12.1"
ADAPTERS = (
    ("Illumina Universal Adapter", b"AGATCGGAAGAG"),
    ("Illumina Small RNA 3' Adapter", b"TGGAATTCTCGG"),
    ("Illumina Small RNA 5' Adapter", b"GATCGTCGGACT"),
    ("Nextera Transposase Sequence", b"CTGTCTCTTATA"),
    ("PolyA", b"AAAAAAAAAAAA"),
    ("PolyG", b"GGGGGGGGGGGG"),
)
DUPLICATION_LABELS = (*map(str, range(1, 10)), ">10", ">50", ">100", ">500", ">1k", ">5k", ">10k+")
DUPLICATION_LIMITS = (*range(1, 10), 50, 100, 500, 1000, 5000, 10000)
OBSERVATION_LIMIT = 100_000
CHUNK_SIZE = 32_768
BASE_SYMBOLS = b"GATCN"


def _adapter_transitions() -> tuple[np.ndarray, np.ndarray]:
    children: list[dict[int, int]] = [{}]
    terminal = [0]
    for adapter_index, (_, adapter) in enumerate(ADAPTERS):
        state = 0
        for base in adapter:
            symbol = BASE_SYMBOLS.index(base)
            if symbol not in children[state]:
                children[state][symbol] = len(children)
                children.append({})
                terminal.append(0)
            state = children[state][symbol]
        terminal[state] |= 1 << adapter_index
    table = np.zeros((len(children), len(BASE_SYMBOLS) + 1), dtype=np.int16)
    fallback = [0] * len(children)
    queue = deque([0])
    while queue:
        state = queue.popleft()
        for symbol in range(table.shape[1]):
            if child := children[state].get(symbol):
                table[state, symbol] = child
                if state:
                    fallback[child] = int(table[fallback[state], symbol])
                    terminal[child] |= terminal[fallback[child]]
                queue.append(child)
            elif state:
                table[state, symbol] = table[fallback[state], symbol]
    return table, np.asarray(terminal, dtype=np.uint8)


def _chunk_counts(qualities, raw_bases, base_codes, adapter_ends, transitions, adapter_matches, adapter_count, gc_width):
    rows, width = raw_bases.shape
    quality = np.zeros((width, 128), dtype=np.int64)
    sequence = np.zeros((width, 6), dtype=np.int64)
    mean_quality = np.zeros(128, dtype=np.int64)
    gc_counts = np.zeros(gc_width + 1, dtype=np.int64)
    adapters = np.zeros((adapter_count, max(width, np.max(adapter_ends)) + 1), dtype=np.int64)
    for read in range(rows):
        sum_quality, gc, state, seen = 0, 0, 0, 0
        stop = adapter_ends[read]
        for cycle in range(width):
            q = int(qualities[read, cycle])
            base = base_codes[raw_bases[read, cycle]]
            quality[cycle, q] += 1
            sequence[cycle, base] += 1
            sum_quality += q
            if cycle < gc_width and (base == 0 or base == 3):
                gc += 1
            if stop >= 0:
                state = transitions[state, base]
                unseen = int(adapter_matches[state]) & ~seen
                if unseen:
                    seen |= unseen
                    for adapter in range(adapter_count):
                        if unseen & (1 << adapter):
                            adapters[adapter, cycle - 11] += 1
                            adapters[adapter, stop] -= 1
        mean_quality[sum_quality // width] += 1
        gc_counts[gc] += 1
    return quality, sequence, mean_quality, gc_counts, adapters


_compiled_counts = njit(cache=True, nogil=True)(_chunk_counts) if njit is not None else None


def fastqc_stem(path: Path) -> str:
    return path.name.removesuffix(".gz").rsplit(".", 1)[0]


def _range_label(start: int, end: int) -> str:
    return str(start) if start == end else f"{start}-{end}"


def _groups(length: int):
    interval = 1
    if length > 75:
        scale = 1
        while interval == 1:
            interval = next((scale * step for step in (2, 5, 10) if 9 + ceil((length - 9) / (scale * step)) < 75), 1)
            scale *= 10
    first = 1
    while first <= length:
        stop = min(first + interval - 1, length)
        if first < 10:
            stop = first
        elif first == 10 and interval > 10:
            stop = interval - 1
        yield _range_label(first, stop), slice(first - 1, stop)
        first = stop + 1


def _phred(min_char: int) -> tuple[str, int]:
    if 33 <= min_char < 64:
        return "Sanger / Illumina 1.9", 33
    if min_char == 65:
        return "Illumina 1.3", 64
    if 64 <= min_char <= 126:
        return "Illumina 1.5", 64
    raise ValueError(f"Unsupported FASTQ quality character {min_char}")


def _format_length(length: int) -> str:
    for factor, unit in ((10**9, "Gbp"), (10**6, "Mbp"), (10**3, "kbp"), (1, "bp")):
        if length >= factor or factor == 1:
            value, fraction = divmod(length * 10 // factor, 10)
            return (f"{value}.{fraction}" if fraction else str(value)) + f" {unit}"


def _threshold(value, warn, fail):
    return "fail" if value > fail else "warn" if value > warn else "pass"


@dataclass(frozen=True)
class Metric:
    name: str
    status: str
    columns: tuple[str, ...]
    rows: list[tuple]
    summary: tuple[str, object] | None = None


def _gc_distribution(counts: Counter) -> tuple[list[float], float]:
    observed = [0.0] * 101
    by_length = defaultdict(Counter)
    for (length, gc), number in counts.items():
        by_length[length][gc] = number
    for length, reads in by_length.items():
        claims = Counter()
        spans = []
        for gc in range(length + 1):
            low = floor(100 * max(gc - 0.5, 0) / length + 0.5) if length else 0
            high = floor(100 * min(gc + 0.5, length) / length + 0.5) if length else 0
            span = range(low, high + 1)
            spans.append(span)
            claims.update(span)
        for gc, number in reads.items():
            for slot in spans[gc]:
                observed[slot] += number / claims[slot]
    maximum = max(observed)
    mode = observed.index(maximum)
    lower = upper = mode
    threshold = maximum - maximum / 10
    while lower > 0 and observed[lower - 1] > threshold:
        lower -= 1
    while upper < 100 and observed[upper + 1] > threshold:
        upper += 1
    midpoint = mode if lower == 0 or upper == 100 else (lower + upper) / 2
    total = sum(observed)
    variance = sum((index - midpoint) ** 2 * value for index, value in enumerate(observed))
    if total <= 1 or variance == 0:
        return observed, 0.0
    variance /= total - 1
    scale = total / sqrt(2 * pi * variance)
    distance = sum(abs(scale * exp(-(index - midpoint) ** 2 / (2 * variance)) - value)
                   for index, value in enumerate(observed))
    return observed, 100 * distance / total


def _duplication(counts: Counter, total: int, observed_at_limit: int):
    counts_by_frequency = Counter(counts.values())
    bins = [0.0] * len(DUPLICATION_LABELS)
    distinct = raw = 0.0
    for frequency, observed in sorted(counts_by_frequency.items()):
        corrected = observed
        if observed_at_limit < total and total - observed >= observed_at_limit and frequency <= total - observed_at_limit:
            # Use the equivalent probability of drawing all copies outside the first sample.
            log_miss = 0.0
            negligible = log1p(-observed / (observed + 0.01))
            for i in range(frequency):
                log_miss += log1p(-observed_at_limit / (total - i))
                if log_miss < negligible:
                    break
            else:
                corrected /= -expm1(log_miss)
        distinct += corrected
        raw += corrected * frequency
        bins[bisect_left(DUPLICATION_LIMITS, frequency)] += corrected * frequency
    return (100 * (distinct / raw) if raw else 100.0,
            [100 * (value / raw) if raw else nan for value in bins])


def _length_rows(lengths):
    if not lengths:
        return []
    low, high = max(0, min(lengths) - 1), max(lengths) + 1
    difference = high - low
    interval = 1
    scale = 1
    while difference // interval > 50:
        interval = next((scale * step for step in (1, 2, 5) if difference // (scale * step) <= 50), interval)
        scale *= 10
    start = low // interval * interval
    rows = [(str(i) if interval == 1 else f"{i}-{min(i + interval - 1, high)}",
             float(sum(lengths[j] for j in range(i, i + interval)))) for i in range(start, high + 1, interval)]
    if rows and not rows[-1][1]:
        rows.pop()
    if rows and not rows[0][1]:
        rows.pop(0)
    return rows


def _tile_report(tiles, width: int):
    if not tiles or not width:
        return None
    means = {}
    nonempty = [int(tile[2]) for tile in tiles.values()]
    _, offset = _phred(min(nonempty))
    groups = list(_groups(width))
    for tile in sorted(tiles):
        sums, count, _ = tiles[tile]
        per_cycle = [float(value) / int(n) - offset if n else nan for value, n in zip(sums, count, strict=True)]
        means[tile] = []
        for _, region in groups:
            present = [v for v in per_cycle[region] if v == v]
            means[tile].append(sum(present) / len(present) if present else 0.0)
    center = [sum(values) / len(means) for values in zip(*means.values(), strict=True)]
    rows = [(tile, label, mean - center[i])
            for tile, values in means.items() for i, ((label, _), mean) in enumerate(zip(groups, values, strict=True))]
    deviation = max((abs(row[2]) for row in rows), default=0.0)
    return Metric("Per tile sequence quality", _threshold(deviation, 5, 10), ("Tile", "Base", "Mean"), rows)


def _quality_rows(histogram, offset: int):
    totals = histogram.sum(axis=1)
    weighted = histogram @ (np.arange(128) - offset)
    means = weighted / totals
    cumulative = histogram.cumsum(axis=1)
    columns = [means]
    for quantile in (50, 25, 75, 10, 90):
        ranks = totals * quantile // 100
        columns.append((cumulative >= ranks[:, None]).argmax(axis=1) - offset)
    rows = []
    for label, region in _groups(len(histogram)):
        assessable = totals[region] > 100
        row = [label, float(np.mean(means[region]))]
        for values in columns[1:]:
            row.append(float(np.mean(values[region][assessable])) if assessable.any() else nan)
        rows.append(tuple(row))
    fail = any(row[2] < 20 or row[3] < 5 for row in rows)
    warn = any(row[2] < 25 or row[3] < 10 for row in rows)
    return Metric("Per base sequence quality", "fail" if fail else "warn" if warn else "pass",
                  ("Base", "Mean", "Median", "Lower Quartile", "Upper Quartile", "10th Percentile", "90th Percentile"), rows)


def _collect(path: Path):
    from pysam import FastxFile

    lengths, gc_counts, per_read_quality, seen = Counter(), Counter(), Counter(), Counter()
    adapters = [Counter() for _ in ADAPTERS]
    quality = np.zeros((0, 128), dtype=np.int64)
    sequence = np.zeros((0, 6), dtype=np.int64)
    tile_count, longest_adapter_read, total, sampled = 0, 0, 0, 0
    tiles, tile_field = {}, None
    tile_enabled = True
    chunks = defaultdict(list)
    chunk_size = 0
    base_codes = np.full(256, 5, dtype=np.uint8)
    base_codes[list(BASE_SYMBOLS)] = range(len(BASE_SYMBOLS))
    if _compiled_counts is not None:
        transitions, adapter_matches = _adapter_transitions()
    minimum = 126

    def flush():
        nonlocal sequence, quality, minimum
        width = max(chunks, default=0)
        if width > len(quality):
            quality = np.pad(quality, ((0, width - len(quality)), (0, 0)))
            sequence = np.pad(sequence, ((0, width - len(sequence)), (0, 0)))
        quality_positions = 128 * np.arange(width)
        sequence_positions = 6 * np.arange(width)
        for length, items in chunks.items():
            if not length:
                continue
            bases, quals, ends = zip(*items, strict=True)
            q = np.frombuffer(b"".join(quals), dtype=np.uint8).reshape(-1, length)
            if q.min() < 33 or q.max() > 126:
                raise ValueError(f"{path} contains a quality character outside the printable Phred range")
            minimum = min(minimum, int(q.min()))
            gc_length = length // 1000 * 1000 if length > 1000 else length // 100 * 100 if length > 100 else length
            raw = np.frombuffer(b"".join(bases), dtype=np.uint8).reshape(-1, length)
            if _compiled_counts is not None:
                quality_hist, sequence_hist, quality_counts, gc_histogram, adapter_deltas = _compiled_counts(
                    q, raw, base_codes, np.asarray(ends, dtype=np.int64), transitions, adapter_matches,
                    len(ADAPTERS), gc_length,
                )
                for positions, counts in zip(adapters, adapter_deltas, strict=True):
                    positions.update({int(i): int(counts[i]) for i in np.flatnonzero(counts)})
            else:
                quality_hist = np.bincount((q + quality_positions[:length]).ravel(), minlength=length * 128)
                quality_hist = quality_hist.reshape(length, -1)
                quality_counts = np.bincount(q.sum(axis=1, dtype=np.int64) // length)
                b = base_codes[raw]
                sequence_hist = np.bincount((b + sequence_positions[:length]).ravel(), minlength=length * 6)
                sequence_hist = sequence_hist.reshape(length, -1)
                base_counts = b[:, :gc_length]
                gc_values = ((base_counts == 0) | (base_counts == 3)).sum(axis=1)
                gc_histogram = np.bincount(gc_values)
            quality[:length] += quality_hist
            sequence[:length] += sequence_hist
            per_read_quality.update({int(value): int(quality_counts[value]) for value in np.flatnonzero(quality_counts)})
            gc_counts.update({(gc_length, int(value)): int(gc_histogram[value]) for value in np.flatnonzero(gc_histogram)})
        chunks.clear()

    with FastxFile(str(path), persist=False) as records:
        for read in records:
            if read.quality is None:
                raise ValueError(f"{path} is missing FASTQ qualities at {read.name}")
            bases, quals = read.sequence.upper().encode("ascii"), read.quality.encode("ascii")
            length = len(bases)
            if len(quals) != length:
                raise ValueError(f"{path} has an unequal sequence and quality length at {read.name}")
            total += 1
            lengths[length] += 1
            if length > 12:
                longest_adapter_read = max(longest_adapter_read, length)
            adapter_end = longest_adapter_read - 11 if longest_adapter_read and length >= 12 else -1
            chunks[length].append((bases, quals, adapter_end))
            chunk_size += 1
            if chunk_size >= CHUNK_SIZE:
                flush()
                chunk_size = 0
            prefix = bases[:50]
            if len(seen) < OBSERVATION_LIMIT:
                sampled = total
                seen[prefix] += 1
            elif prefix in seen:
                seen[prefix] += 1
            if _compiled_counts is None and adapter_end >= 0:
                for positions, (_, adapter) in zip(adapters, ADAPTERS, strict=True):
                    offset = bases.find(adapter)
                    if offset >= 0:
                        positions[offset] += 1
                        positions[adapter_end] -= 1
            if tile_enabled and quals and (total <= 10_000 or total % 10 == 0):
                fields = read.name.split(":")
                if tile_field is None:
                    tile_field = 4 if len(fields) >= 7 else 2 if len(fields) >= 5 else -1
                try:
                    tile = int(fields[tile_field]) if tile_field >= 0 else None
                except (IndexError, ValueError):
                    tile = None
                if tile is None or (len(tiles) > 2500 and tile not in tiles):
                    tiles.clear()
                    tile_enabled = False
                    continue
                tile_count = max(tile_count, length)
                if tile in tiles:
                    sums, count, tile_min = tiles[tile]
                else:
                    sums, count, tile_min = np.zeros(length, dtype=np.int64), np.zeros(length, dtype=np.int64), 126
                if length > len(sums):
                    sums = np.pad(sums, (0, length - len(sums)))
                    count = np.pad(count, (0, length - len(count)))
                raw_quality = np.frombuffer(quals, dtype=np.uint8)
                sums[:length] += raw_quality
                count[:length] += 1
                tiles[tile] = sums, count, min(tile_min, int(raw_quality.min()))
    flush()
    return lengths, gc_counts, per_read_quality, seen, adapters, quality, sequence, tiles, tile_count, longest_adapter_read, total, sampled, minimum


def _contaminants(path: Path | None):
    rows = []
    if path is not None:
        complement = bytes.maketrans(b"ACGT", b"TGCA")
        with path.open(encoding="utf-8") as source:
            for line in source:
                if line.startswith("#") or not line.strip():
                    continue
                name, sequence = re.split(r"\t+", line.rstrip("\n"), maxsplit=1)
                bases = sequence.strip().upper().encode("ascii")
                if set(bases) - set(b"ACGT"):
                    raise ValueError(f"{path} contains an invalid contaminant sequence for {name}")
                rows.append((name, bases, bases.translate(complement)[::-1]))
    return rows


def _contaminant_hit(query: bytes, contaminants) -> str:
    best_length = best_identity = 0
    best_name = ""
    for name, forward, reverse in contaminants:
        best_local = (0, 0)
        if 8 <= len(query) < 20 and (query in forward or query in reverse):
            best_local = len(query), 100
        else:
            for bases in (forward, reverse):
                for offset in range(20 - len(bases), len(query) - 20):
                    start, end, errors = max(0, -offset), 0, 0
                    candidates = []
                    for i in range(start, min(len(bases), len(query) - offset)):
                        if bases[i] == query[i + offset]:
                            end = i
                        else:
                            errors += 1
                            if errors == 2:
                                candidates.append((end - start + 1, 1))
                                start, end, errors = i + 1, i + 1, 0
                    candidates.append((end - start + 1, errors))
                    match = max(((n, (n - e) * 100 // n) for n, e in candidates if n > 20), default=(0, 0))
                    if match[0] > best_local[0]:
                        best_local = match
        if best_local > (best_length, best_identity):
            best_length, best_identity = best_local
            best_name = name
    return f"{best_name} ({best_identity}% over {best_length}bp)" if best_length else "No Hit"


def summarize_fastq(path: Path, *, contaminant_file: Path | None = None) -> list[Metric]:
    lengths, gc_counts, per_read_quality, seen, adapters, quality, sequence, tiles, tile_width, adapter_width, total, sampled, minimum = _collect(path)
    low, high = min(lengths, default=0), max(lengths, default=0)
    encoding, offset = _phred(minimum)
    canonical = int(sequence[:, :4].sum())
    gc_bases = int(sequence[:, [0, 3]].sum())
    basic = [
        ("Filename", path.name), ("File type", "Conventional base calls"), ("Encoding", encoding),
        ("Total Sequences", total), ("Total Bases", _format_length(sum(length * count for length, count in lengths.items()))),
        ("Sequences flagged as poor quality", 0), ("Sequence length", _range_label(low, high)),
        ("%GC", 100 * gc_bases // canonical if canonical else 0),
    ]
    modules = [Metric("Basic Statistics", "pass", ("Measure", "Value"), basic)]
    if high:
        modules.append(_quality_rows(quality, offset))
    if tile := _tile_report(tiles, tile_width):
        modules.append(tile)
    if per_read_quality:
        qs = per_read_quality
        mode = max(sorted(qs), key=qs.__getitem__) - offset
        status = "fail" if mode <= 20 else "warn" if mode <= 27 else "pass"
        modules.append(Metric("Per sequence quality scores", status, ("Quality", "Count"),
                              [(q - offset, float(qs[q])) for q in range(min(qs), max(qs) + 1)]))
    composition, ambiguous = [], []
    for label, region in _groups(high):
        g, a, t, c, n, other = map(int, sequence[region].sum(axis=0))
        denominator = g + a + t + c
        p = [100 * (count / denominator) if denominator else nan for count in (g, a, t, c)]
        composition.append((label, *p))
        ambiguous.append((label, 100 * (n / (denominator + n + other))))
    highest_imbalance = max((value for _, g, a, t, c in composition
                             for value in (abs(g - c), abs(a - t)) if value == value), default=0)
    modules.append(Metric("Per base sequence content", _threshold(highest_imbalance, 10, 20),
                          ("Base", "G", "A", "T", "C"), composition))
    gc_distribution, gc_deviation = _gc_distribution(gc_counts)
    modules.append(Metric("Per sequence GC content", _threshold(gc_deviation, 15, 30), ("GC Content", "Count"),
                          list(enumerate(gc_distribution))))
    modules.append(Metric("Per base N content", _threshold(max((p for _, p in ambiguous), default=0), 5, 20),
                          ("Base", "N-Count"), ambiguous))
    length_status = "fail" if lengths[0] else "warn" if len(lengths) > 1 else "pass"
    modules.append(Metric("Sequence Length Distribution", length_status, ("Length", "Count"), _length_rows(lengths)))
    dedup, bins = _duplication(seen, total, sampled)
    dup_status = "fail" if dedup < 50 else "warn" if dedup < 70 else "pass"
    modules.append(Metric("Sequence Duplication Levels", dup_status, ("Duplication Level", "Percentage of total"),
                          list(zip(DUPLICATION_LABELS, bins, strict=True)), ("Total Deduplicated Percentage", dedup)))
    contaminants = _contaminants(contaminant_file)
    over = [(read.decode("ascii"), count, 100 * (count / total), _contaminant_hit(read, contaminants))
            for read, count in sorted(seen.items(), key=lambda pair: (-pair[1], pair[0]))
            if count / total > 0.001]
    modules.append(Metric("Overrepresented sequences", _threshold(over[0][2] if over else 0.0, 0.1, 1),
                          ("Sequence", "Count", "Percentage", "Possible Source") if over else (), over))
    adapter_rows = []
    if adapter_width:
        positions = adapter_width - 11
        cumulative = [list(accumulate(counter[p] for p in range(positions))) for counter in adapters]
        for label, region in _groups(positions):
            adapter_rows.append((label, *(sum(count * 100.0 / total for count in values[region])
                                         / (region.stop - region.start) for values in cumulative)))
    max_adapter = max((max(row[1:]) for row in adapter_rows), default=0.0)
    modules.append(Metric("Adapter Content", _threshold(max_adapter, 5, 10) if adapter_width else "warn",
                          ("Position", *(name for name, _ in ADAPTERS)) if adapter_width else (), adapter_rows))
    return modules


def _number(value) -> str:
    if isinstance(value, float) and value != value:
        return "NaN"
    return str(value)


def format_fastqc(metrics: list[Metric], filename: str) -> tuple[str, str]:
    data = [f"##FastQC\t{FASTQC_VERSION}\n"]
    summary = []
    for metric in metrics:
        summary.append(f"{metric.status.upper()}\t{metric.name}\t{filename}\n")
        data.append(f">>{metric.name}\t{metric.status}\n")
        if metric.summary:
            key, value = metric.summary
            data.append(f"#{key}\t{_number(value)}\n")
        if metric.columns:
            data.append("#" + "\t".join(metric.columns) + "\n")
        data.extend("\t".join(map(_number, row)) + "\n" for row in metric.rows)
        data.append(">>END_MODULE\n")
    return "".join(data), "".join(summary)


def html_table(headers, rows) -> str:
    columns = "".join(f"<th>{escape(str(item))}</th>" for item in headers)
    values = "".join("<tr>" + "".join(f"<td>{escape(_number(item))}</td>" for item in row) + "</tr>" for row in rows)
    return f"<table><thead><tr>{columns}</tr></thead><tbody>{values}</tbody></table>"


def write_fastqc(reads: Path, archive: Path, html: Path, *, contaminant_file: Path | None = None) -> None:
    metrics = summarize_fastq(reads, contaminant_file=contaminant_file)
    data, summary = format_fastqc(metrics, reads.name)
    tables = "".join(f"<details><summary>{escape(metric.name)} · {metric.status.upper()}</summary>"
                     f"{html_table(metric.columns, metric.rows)}</details>" for metric in metrics)
    report = ("<!doctype html><html lang='en'><meta charset='utf-8'><title>Read quality</title>"
              f"<h1>{escape(reads.name)}</h1>{tables}</html>")
    html.parent.mkdir(parents=True, exist_ok=True)
    archive.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="read-qc-", dir=archive.parent) as work:
        root = Path(work)
        with ZipFile(root / archive.name, "w", compression=ZIP_DEFLATED) as bundle:
            prefix = archive.stem
            bundle.writestr(f"{prefix}/fastqc_data.txt", data)
            bundle.writestr(f"{prefix}/summary.txt", summary)
            bundle.writestr(f"{prefix}/fastqc_report.html", report)
        (root / archive.name).replace(archive)
    html.write_text(report, encoding="utf-8")
