"""Aggregate the QC formats used by the BC009 workflow."""

from collections import Counter, defaultdict
import csv
from html import escape
import json
from math import isfinite
from pathlib import Path
import re
from shlex import split
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from .fastq_quality import fastqc_stem, html_table


FASTQC_COLUMNS = ("total_sequences", "percent_gc", "avg_sequence_length", "median_sequence_length", "percent_duplicates", "percent_fails")
FASTP_COLUMNS = ("pct_duplication", "after_filtering_q30_rate", "after_filtering_q30_bases",
                 "filtering_result_passed_filter_reads", "after_filtering_gc_content", "pct_surviving", "pct_adapter")
FLAGSTAT_COLUMNS = ("flagstat_total", "mapped_passed", "mapped_passed_pct")
FLAGSTAT_LABELS = {"total", "secondary", "supplementary", "duplicates", "mapped", "paired in sequencing", "read1",
                   "read2", "properly paired", "with itself and mate mapped", "singletons",
                   "with mate mapped to a different chr", "with mate mapped to a different chr (mapQ >= 5)"}
ALIGNMENT_COLUMNS = ("PCT_PF_READS_ALIGNED",)
HS_COLUMNS = ("FOLD_ENRICHMENT", "MEDIAN_TARGET_COVERAGE", "PCT_TARGET_BASES_30X")
MOSDEPTH_THRESHOLDS = (1, 5, 10, 30, 50)
MOSDEPTH_COLUMNS = (*(f"{depth}_x_pc" for depth in MOSDEPTH_THRESHOLDS), "median_coverage", "mean_coverage",
                    "min_coverage", "max_coverage", "coverage_bases", "length")
GENERAL_STATS = {
    "Mosdepth": MOSDEPTH_COLUMNS, "FastQC": FASTQC_COLUMNS, "fastp": FASTP_COLUMNS, "flagstat": FLAGSTAT_COLUMNS,
    "AlignmentSummaryMetrics": ALIGNMENT_COLUMNS, "HsMetrics": HS_COLUMNS,
}
FASTQC_CURVES = (
    ("Per base sequence quality", "fastqc_per_base_sequence_quality_plot"),
    ("Per sequence quality scores", "fastqc_per_sequence_quality_scores_plot"),
    ("Per sequence GC content", "fastqc_per_sequence_gc_content_plot Counts"),
    ("Per base N content", "fastqc_per_base_n_content_plot"),
    ("Sequence Length Distribution", "fastqc_sequence_length_distribution_plot"),
    ("Sequence Duplication Levels", "fastqc_sequence_duplication_levels_plot"),
)
FASTP_PHASES = ("read1_before_filtering", "read2_before_filtering",
                "read1_after_filtering", "read2_after_filtering", "merged_and_filtered")
FLAGSTAT_PLOT_LABELS = {
    "flagstat_total": "Total Reads", "total_passed": "Total Passed QC", "mapped_passed": "Mapped",
    "secondary_passed": "Secondary Alignments", "duplicates_passed": "Duplicates",
    "paired in sequencing_passed": "Paired in Sequencing", "properly paired_passed": "Properly Paired",
    "with itself and mate mapped_passed": "Self and mate mapped", "singletons_passed": "Singletons",
    "with mate mapped to a different chr_passed": "Mate mapped to diff chr",
    "with mate mapped to a different chr (mapQ >= 5)_passed": "Diff chr (mapQ >= 5)",
}
HS_TABLE_METRICS = (
    "AT_DROPOUT", "BAIT_DESIGN_EFFICIENCY", "BAIT_TERRITORY", "FOLD_80_BASE_PENALTY", "FOLD_ENRICHMENT",
    "GC_DROPOUT", "HET_SNP_Q", "HET_SNP_SENSITIVITY", "NEAR_BAIT_BASES", "OFF_BAIT_BASES", "ON_BAIT_BASES",
    "ON_TARGET_BASES", "PCT_USABLE_BASES_ON_BAIT", "PCT_USABLE_BASES_ON_TARGET", "PF_BASES", "PF_BASES_ALIGNED",
    "PF_READS", "PCT_SELECTED_BASES", "PF_UNIQUE_READS", "PF_UQ_BASES_ALIGNED", "PF_UQ_READS_ALIGNED",
    "TOTAL_READS", "MAX_TARGET_COVERAGE", "MEAN_BAIT_COVERAGE", "MEAN_TARGET_COVERAGE", "MEDIAN_TARGET_COVERAGE",
    "ON_BAIT_VS_SELECTED", "TARGET_TERRITORY", "ZERO_CVG_TARGETS_PCT",
)
HS_TABLE_COUNT_FIELDS = {
    "NEAR_BAIT_BASES", "OFF_BAIT_BASES", "ON_BAIT_BASES", "ON_TARGET_BASES", "PF_BASES", "PF_BASES_ALIGNED",
    "PF_READS", "PF_UNIQUE_READS", "PF_UQ_BASES_ALIGNED", "PF_UQ_READS_ALIGNED", "TOTAL_READS",
}
HS_TABLE_PERCENT_FIELDS = {"PCT_USABLE_BASES_ON_BAIT", "PCT_USABLE_BASES_ON_TARGET",
                           "PCT_SELECTED_BASES", "ZERO_CVG_TARGETS_PCT"}
SUMMARY_PREFIXES = {"Mosdepth": "mosdepth", "HsMetrics": "picard_hsmetrics", "flagstat": "samtools_flagstat",
                    "fastp": "fastp", "FastQC": "fastqc"}
SUMMARY_COUNTS = {"coverage_bases", "flagstat_total", "mapped_passed", "after_filtering_q30_bases",
                  "filtering_result_passed_filter_reads", "total_sequences"}
SUMMARY_PERCENTAGES = {"PCT_TARGET_BASES_30X", "after_filtering_q30_rate", "after_filtering_gc_content"}


def _numeric(value):
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return value


def _fastqc_report(data: str):
    modules = {}
    statuses = {}
    module = ""
    for line in data.splitlines():
        if line == ">>END_MODULE":
            module = ""
        elif line.startswith(">>"):
            module, status = line[2:].split("\t", 1)
            modules[module] = []
            statuses[module] = status
        elif module:
            modules[module].append(line.split("\t"))
    basic = {row[0]: _numeric(row[1]) for row in modules.get("Basic Statistics", ()) if len(row) >= 2 and not row[0].startswith("#")}
    if "Filename" not in basic:
        raise ValueError("FastQC report is missing the Filename field")
    dedup = next((float(row[1]) for row in modules.get("Sequence Duplication Levels", ())
                  if row[0] == "#Total Deduplicated Percentage"), None)
    distribution = []
    for label, count, *_ in modules.get("Sequence Length Distribution", ()):
        if label.startswith("#"):
            continue
        bounds = [int(value) for value in label.split("-")]
        distribution.append((sum(bounds) / len(bounds), float(count)))
    distribution.sort()
    length_reads = sum(count for _, count in distribution)
    mean = sum(length * count for length, count in distribution) / length_reads if length_reads else 0
    median = 0
    remaining = length_reads / 2
    for length, count in distribution:
        remaining -= count
        if remaining <= 0:
            median = int(length)
            break
    stats = {
        "total_sequences": basic.get("Total Sequences", 0),
        "percent_gc": basic.get("%GC", 0),
        "avg_sequence_length": mean,
        "median_sequence_length": median,
        "percent_duplicates": 100 - dedup if dedup is not None else 0,
        "percent_fails": sum(status == "fail" for status in statuses.values()) / len(statuses) * 100 if statuses else 0,
    }
    return fastqc_stem(Path(str(basic["Filename"]))), stats, {"statuses": statuses, "modules": modules}


def _fastp_report(data: dict, path: Path):
    summary = data["summary"]
    result = {f"after_filtering_{key}": float(value) for key, value in summary["after_filtering"].items()}
    before = summary["before_filtering"]["total_reads"]
    result["before_filtering_total_reads"] = float(before)
    result.update((f"filtering_result_{key}", float(value)) for key, value in data.get("filtering_result", {}).items())
    if "rate" in data.get("duplication", {}):
        result["pct_duplication"] = data["duplication"]["rate"] * 100
    if before and "filtering_result_passed_filter_reads" in result:
        result["pct_surviving"] = result["filtering_result_passed_filter_reads"] / before * 100
    for key, value in data.get("adapter_cutting", {}).items():
        if isinstance(value, (float, int)):
            result[f"adapter_cutting_{key}"] = float(value)
    if before and "adapter_cutting_adapter_trimmed_reads" in result:
        result["pct_adapter"] = result["adapter_cutting_adapter_trimmed_reads"] / before * 100
    sample = path.stem
    try:
        args = split(data.get("command", ""))
    except ValueError:
        args = []
    inputs = {arg: args[i + 1] for i, arg in enumerate(args[:-1]) if arg in ("-i", "--in1", "--in2", "read-trimming")}
    if first := inputs.get("--in1", inputs.get("-i")):
        sample = fastqc_stem(Path(first))
        if second := inputs.get("--in2"):
            mate = fastqc_stem(Path(second))
            left = re.fullmatch(r"(.+?)[._-](?:R)?1(?:_001)?", sample)
            right = re.fullmatch(r"(.+?)[._-](?:R)?2(?:_001)?", mate)
            if left and right and left[1] == right[1]:
                sample = left[1]
    elif args[:2] == ["nextneopi", "native-run"] and (first := inputs.get("read-trimming")):
        sample = fastqc_stem(Path(first))
    return sample, result


def _mosdepth_report(summary: Path | None, dist: Path | None) -> tuple[dict, dict]:
    stats = {}
    details = {}
    if summary is not None:
        with summary.open(encoding="utf-8") as source:
            for line in source:
                if not line.startswith(("total\t", "total_region\t")):
                    continue
                _, length, bases, mean, minimum, maximum = line.split("\t")
                stats.update(length=int(length), coverage_bases=int(bases), mean_coverage=float(mean),
                             min_coverage=float(minimum), max_coverage=float(maximum))
                if line.startswith("total_region\t"):
                    break
    if dist is None:
        return stats, details
    cumul = {}
    contig_fractions = defaultdict(float)
    with dist.open(encoding="utf-8") as source:
        for line in source:
            contig, depth, value = line.split("\t")
            fraction = float(value)
            if not fraction:
                continue
            if contig == "total":
                cumul[int(depth)] = fraction
            else:
                contig_fractions[contig] += fraction
    stats.update((f"{depth}_x_pc", 100 * cumul.get(depth, 0.0)) for depth in MOSDEPTH_THRESHOLDS)
    stats["median_coverage"] = max((depth for depth, fraction in cumul.items() if fraction >= 0.5), default=None)
    points = list(cumul.items())
    if len(points) > 500:
        stride = (len(points) - 1) / 499
        points = [points[round(stride * i)] for i in range(500)]
    details["cumulative_coverage"] = {depth: 100 * fraction for depth, fraction in points}
    details["coverage_per_contig"] = {contig: fraction - 1 for contig, fraction in contig_fractions.items()}
    sex_chromosomes = {contig.lower().removeprefix("chr"): fraction for contig, fraction in contig_fractions.items()
                       if contig.lower() in {"x", "y", "chrx", "chry"}}
    if "x" in sex_chromosomes and "y" in sex_chromosomes:
        details["xy_coverage"] = sex_chromosomes
    return stats, details


def _flagstat_report(path: Path) -> dict:
    data = {}
    for raw in path.read_text().splitlines():
        match = re.fullmatch(r"(\d+) \+ (\d+) (.+)", raw)
        if match is None:
            continue
        passed, failed, label = match.groups()
        percentages = ()
        if label.startswith("in total"):
            label = "total"
        elif label.endswith("(mapQ>=5)"):
            label = "with mate mapped to a different chr (mapQ >= 5)"
        elif part := re.fullmatch(r"(.+) \(([^:]+):([^:]+)\)", label):
            label, *percentages = part.groups()
        if label not in FLAGSTAT_LABELS:
            continue
        data[f"{label}_passed"] = int(passed)
        data[f"{label}_failed"] = int(failed)
        for suffix, value in zip(("passed_pct", "failed_pct"), percentages):
            value = value.strip().removesuffix("%")
            data[f"{label}_{suffix}"] = None if value == "N/A" else float(value)
    if "total_passed" not in data:
        raise ValueError(f"Missing flagstat total in {path}")
    data["flagstat_total"] = data["total_passed"] + data["total_failed"]
    return data


def _picard_report(path: Path, marker: str):
    sample = path.name.split(".AS.metrics.txt")[0].split(".HS.metrics.txt")[0]
    keys = None
    rows = []
    with path.open(encoding="utf-8") as source:
        for line in source:
            if line.startswith("#") and (name := re.search(
                r"(?:^|\s)(?:--?)?(?:INPUT|I)(?:=|\s+)\[?([^\s\]]+\.bam)\b", line, re.IGNORECASE
            )):
                sample = Path(name[1]).stem
            if line.startswith("## METRICS CLASS") and marker in line:
                keys = next(source, "").rstrip("\n").split("\t")
            elif keys:
                values = line.rstrip("\n").split("\t")
                if not line.strip() or len(values) != len(keys):
                    keys = None
                    continue
                row = dict(zip(keys, map(_numeric, values), strict=True))
                if marker != "AlignmentSummaryMetrics" or row.get("CATEGORY") in {"PAIR", "UNPAIRED"}:
                    rows.append(row)
    if not rows:
        raise ValueError(f"No {marker} data in {path}")
    if marker == "HsMetrics" and len(rows) > 1:
        rows_by_bait = {row.get("BAIT_SET", "NA"): row for row in rows}
        if len(rows_by_bait) > 1:
            return {f"{sample}: {bait}": row for bait, row in rows_by_bait.items()}
    return {sample: rows[-1]}


def _store(records, module, sample, stats, details, path):
    if sample in records[module]:
        previous = records[module][sample]["path"]
        raise ValueError(f"Duplicate {module} sample {sample}: {previous} and {path}")
    records[module][sample] = {"metrics": stats, "details": details, "path": str(path)}


def collect_reports(roots: tuple[Path, ...]) -> dict:
    records = {module: {} for module in GENERAL_STATS}
    paths = sorted({path for root in roots for path in (root.rglob("*") if root.is_dir() else (root,)) if path.is_file()})
    depth_reports = defaultdict(dict)
    for path in paths:
        name = path.name
        if ".mosdepth." in name:
            sample, kind = name.rsplit(".mosdepth.", 1)
            if kind in {"summary.txt", "region.dist.txt", "global.dist.txt"}:
                depth_reports[sample][kind] = path
        elif name.endswith("_fastqc.zip") or name == "fastqc_data.txt":
            if name.endswith(".zip"):
                with ZipFile(path) as bundle:
                    entry, = (item for item in bundle.namelist() if item.rsplit("/", 1)[-1] == "fastqc_data.txt")
                    data = bundle.read(entry).decode("utf-8")
            else:
                data = path.read_text(encoding="utf-8")
            sample, stats, details = _fastqc_report(data)
            _store(records, "FastQC", sample, stats, details, path)
        elif name.endswith(".flagstat.txt"):
            values = _flagstat_report(path)
            _store(records, "flagstat", name.removesuffix(".flagstat.txt"), values, {}, path)
        elif name.endswith((".AS.metrics.txt", ".HS.metrics.txt")):
            module = "AlignmentSummaryMetrics" if name.endswith(".AS.metrics.txt") else "HsMetrics"
            for sample, values in _picard_report(path, module).items():
                _store(records, module, sample, values, {}, path)
        elif path.suffix == ".json" and ("fastp" in name.lower() or path.parent.name == "fastp"):
            with path.open() as stream:
                data = json.load(stream)
            if "summary" in data and "fastp_version" in data["summary"]:
                sample, values = _fastp_report(data, path)
                # MultiQC keeps the last report for paired inputs with the same cleaned sample name.
                records["fastp"][sample] = {"metrics": values, "details": data, "path": str(path)}
    for sample, files in depth_reports.items():
        summary = files.get("summary.txt")
        dist = files.get("region.dist.txt", files.get("global.dist.txt"))
        metrics, details = _mosdepth_report(summary, dist)
        _store(records, "Mosdepth", sample, metrics, details, summary or dist)
    return records


def _plot_series(active: dict) -> dict:
    plots = defaultdict(dict)
    overrepresented_counts, overrepresented_reports = Counter(), Counter()
    fastqc_reads = 0
    plot_max_depth = max(
        (depth for record in active.get("Mosdepth", {}).values()
         for depth, value in record["details"].get("cumulative_coverage", {}).items() if value > 1),
        default=0,
    )
    for sample, record in active.get("Mosdepth", {}).items():
        details = record["details"]
        for key, plot in (("coverage_per_contig", "mosdepth-coverage-per-contig-multi"),
                          ("cumulative_coverage", "mosdepth-cumcoverage-dist-id"),
                          ("xy_coverage", "mosdepth-xy-coverage-plot")):
            if key in details:
                points = list(details[key].items())
                if key == "cumulative_coverage":
                    points = [(depth, value) for depth, value in points if depth <= plot_max_depth]
                plots[plot][sample] = points
    for sample, record in active.get("HsMetrics", {}).items():
        metrics = record["metrics"]
        table = []
        for key in HS_TABLE_METRICS:
            if not isinstance(value := metrics.get(key), (int, float)):
                continue
            if key in HS_TABLE_COUNT_FIELDS:
                value *= 1e-6
            elif key in HS_TABLE_PERCENT_FIELDS:
                value *= 100
            table.append((f"hsmetrics-{key}", value))
        plots["picard_hsmetrics_table"][sample] = table
        for title, pattern, scale, limit in (
            ("picard_percentage_target_bases", r"PCT_TARGET_BASES_(\d+)X", 100, 1_000),
            ("picard_hybrid_selection_penalty", r"HS_PENALTY_(\d+)X", 1, 100),
        ):
            depths = [(int(match[1]), metrics[key] * scale) for key in metrics
                      if (match := re.fullmatch(pattern, key)) and int(match[1]) <= limit]
            if depths:
                plots[title][sample] = sorted(depths)
    for sample, record in active.get("AlignmentSummaryMetrics", {}).items():
        metrics = record["metrics"]
        if "MEAN_READ_LENGTH" in metrics:
            plots["picard_alignment_readlength_plot"][sample] = [("Mean Read Length", metrics["MEAN_READ_LENGTH"])]
        if "PF_ALIGNED_BASES" in metrics:
            plots["picard_alignment_summary Aligned Bases"][sample] = [("Aligned Bases", metrics["PF_ALIGNED_BASES"])]
        if "TOTAL_READS" in metrics and "PF_READS_ALIGNED" in metrics:
            units = 2 if metrics["CATEGORY"] == "PAIR" else 1
            aligned, total = metrics["PF_READS_ALIGNED"], metrics["TOTAL_READS"]
            plots["picard_alignment_summary Aligned Reads"][sample] = [
                ("Aligned Reads", aligned / units), ("Unaligned Reads", (total - aligned) / units),
            ]
    for sample, record in active.get("flagstat", {}).items():
        metrics = record["metrics"]
        chosen = [(label, metrics[key]) for key, label in FLAGSTAT_PLOT_LABELS.items() if key in metrics]
        plots["samtools-flagstat-dp Read counts"][sample] = [(name, count / 1_000_000) for name, count in chosen]
        if total := metrics.get("flagstat_total"):
            plots["samtools-flagstat-dp Percentage of total"][sample] = [
                (name, 100 * (count / total)) for name, count in chosen
            ]
    for sample, record in active.get("fastp", {}).items():
        data = record["details"]
        histogram = data.get("insert_size", {}).get("histogram", ())
        if total := sum(histogram):
            end = max(i for i, count in enumerate(histogram) if count)
            plots["fastp-insert-size-plot"][sample] = [
                (i, 100 * count / total) for i, count in enumerate(histogram[:end + 1], 1)
            ]
        for phase in FASTP_PHASES:
            curves = data.get(phase, {})
            for source, key, title, multiplier in (
                ("quality_curves", "mean", "fastp-seq-quality-plot", 1),
                ("content_curves", "GC", "fastp-seq-content-gc-plot", 100),
                ("content_curves", "N", "fastp-seq-content-n-plot", 100),
            ):
                if values := curves.get(source, {}).get(key):
                    plots[f"{title} {phase}"][sample] = [
                        (i, multiplier * value) for i, value in enumerate(values, 1)
                    ]
        filters = data.get("filtering_result", {})
        if filters:
            labels = {"passed_filter_reads": "Passed Filter", "low_quality_reads": "Low Quality",
                      "too_many_N_reads": "Too Many N", "too_short_reads": "Too Short", "too_long_reads": "Too Long"}
            plots["fastp_filtered_reads_plot"][sample] = [(label, filters[key]) for key, label in labels.items()
                                                         if key in filters]
    fastqc = active.get("FastQC", {})
    status_names = dict.fromkeys(key for record in fastqc.values() for key in record["details"]["statuses"])
    status_scores = {"pass": 1, "warn": 0.5, "fail": 0.25}
    for sample, record in fastqc.items():
        details, metrics = record["details"], record["metrics"]
        modules = details["modules"]
        for module, title in FASTQC_CURVES:
            rows = [row for row in modules.get(module, ()) if row and not row[0].startswith("#")]
            if not rows:
                continue
            points = [(_numeric(label.split("-", 1)[0]), float(count)) for label, count, *rest in rows]
            plots[title][sample] = points
            if module == "Per sequence GC content" and (total := sum(count for _, count in points)):
                plots["fastqc_per_sequence_gc_content_plot Percentages"][sample] = [
                    (position, (count / total) * 100) for position, count in points
                ]
        plots["fastqc-status-check-heatmap"][sample] = [
            (key, status_scores.get(details["statuses"].get(key), 0)) for key in status_names
        ]
        total = metrics["total_sequences"]
        fastqc_reads += total
        if isfinite(metrics["percent_duplicates"]):
            duplicate = int((metrics["percent_duplicates"] / 100) * total)
            plots["fastqc_sequence_counts_plot"][sample] = [("Unique Reads", total - duplicate),
                                                              ("Duplicate Reads", duplicate)]
        else:
            plots["fastqc_sequence_counts_plot"][sample] = [("Total Sequences", total)]
        adapters = modules.get("Adapter Content", ())
        if adapters and adapters[0][0] == "#Position":
            for column, name in enumerate(adapters[0][1:], 1):
                label = f"{sample} - {name.lower().replace(' ', '_')}"
                points = [
                    (_numeric(row[0].split("-", 1)[0]), float(row[column])) for row in adapters[1:]
                ]
                if max((value for _, value in points), default=0) >= 0.1:
                    plots["fastqc_adapter_content_plot"][label] = points
        for sequence, count, *_ in modules.get("Overrepresented sequences", ()):
            if sequence.startswith("#"):
                continue
            overrepresented_counts[sequence] += int(count)
            overrepresented_reports[sequence] += 1
    if fastqc_reads:
        for sequence, reports in overrepresented_reports.most_common(20):
            count = overrepresented_counts[sequence]
            plots["fastqc_top_overrepresented_sequences_table"][sequence] = [
                ("Reports", reports), ("Occurrences", count), ("% of all reads", 100 * (count / fastqc_reads)),
            ]
    table = defaultdict(list)
    for module, prefix in SUMMARY_PREFIXES.items():
        for sample, record in active.get(module, {}).items():
            metrics = record["metrics"]
            for key in GENERAL_STATS[module]:
                if not isinstance(value := metrics.get(key), (int, float)):
                    continue
                if key in SUMMARY_COUNTS:
                    value *= 1e-6
                elif key in SUMMARY_PERCENTAGES:
                    value *= 100
                name = "picard_target_bases_30X" if key == "PCT_TARGET_BASES_30X" else key
                table[sample].append((f"{prefix}-{name}", value))
    if table:
        plots["general_stats_table"] = table
    return plots


def _chart_section(plots: dict) -> str:
    if not plots:
        return ""
    options = "".join(f"<option value='{escape(name)}'>{escape(name.replace('_', ' ').replace('-', ' '))}</option>"
                      for name in plots)
    finite_plots = {
        name: {sample: [[None if isinstance(value, float) and not isfinite(value) else value for value in point]
                        for point in points]
               for sample, points in samples.items()}
        for name, samples in plots.items()
    }
    payload = json.dumps(finite_plots, ensure_ascii=True, allow_nan=False).replace("<", "\\u003c")
    return (
        "<details><summary>Chart data</summary>"
        f"<label>Chart <select id='qc-chart'>{options}</select></label> "
        "<label>Sample <select id='qc-sample'></select></label>"
        "<div><canvas id='qc-plot' width='800' height='300' style='max-width:100%;height:auto' "
        "aria-label='Selected quality control chart'></canvas></div>"
        "<table><thead><tr><th scope='col'>Position or metric</th><th scope='col'>Value</th></tr></thead>"
        "<tbody id='qc-points'></tbody></table>"
        f"<script type='application/json' id='qc-data'>{payload}</script>"
        """<script>
const qc = JSON.parse(document.getElementById('qc-data').textContent);
const chart = document.getElementById('qc-chart'), sample = document.getElementById('qc-sample');
const canvas = document.getElementById('qc-plot'), context = canvas.getContext('2d');
const rows = document.getElementById('qc-points');
function showSample() {
    const points = qc[chart.value][sample.value];
    rows.replaceChildren(...points.map(point => {
        const row = document.createElement('tr');
        point.forEach(value => { row.insertCell().textContent = value; });
        return row;
    }));
    context.clearRect(0, 0, canvas.width, canvas.height);
    const values = points.filter(point => typeof point[1] === 'number');
    const isCurve = values.length > 1 && values.every(point => typeof point[0] === 'number');
    canvas.hidden = !isCurve;
    if (!isCurve) return;
    const left = 55, top = 12, width = 710, height = 242;
    const x = values.map(point => point[0]), y = values.map(point => point[1]);
    const x0 = Math.min(...x), x1 = Math.max(...x), y0 = Math.min(0, ...y), y1 = Math.max(...y);
    context.strokeStyle = '#566778';
    context.strokeRect(left, top, width, height);
    context.font = '13px sans-serif';
    context.fillText(y1.toPrecision(4), 4, top + 10);
    context.fillText(y0.toPrecision(4), 4, top + height);
    context.fillText(x0, left, top + height + 20);
    context.fillText(x1, left + width - 24, top + height + 20);
    context.beginPath();
    context.strokeStyle = '#086b82';
    values.sort((a, b) => a[0] - b[0]).forEach(([i, j], n) => {
        const screenX = left + width * (i - x0) / (x1 - x0 || 1);
        const screenY = top + height * (1 - (j - y0) / (y1 - y0 || 1));
        if (n === 0) context.moveTo(screenX, screenY);
        else context.lineTo(screenX, screenY);
    });
    context.stroke();
}
function selectChart() {
    sample.replaceChildren(...Object.keys(qc[chart.value]).map(name => new Option(name, name)));
    showSample();
}
chart.addEventListener('change', selectChart);
sample.addEventListener('change', showSample);
selectChart();
</script></details>"""
    )


def write_quality_summary(roots: tuple[Path, ...], output: Path) -> None:
    records = collect_reports(roots)
    active = {module: samples for module, samples in records.items() if samples}
    columns = [(module, key) for module in active for key in GENERAL_STATS[module]]
    names = sorted({name for samples in active.values() for name in samples})
    header = ["Sample", *(f"{module}.{key}" for module, key in columns)]
    rows = []
    for name in names:
        values = [name]
        for module, key in columns:
            value = active[module].get(name, {}).get("metrics", {}).get(key)
            values.append("" if value is None else value)
        rows.append(values)
    sections = []
    for module, samples in active.items():
        keys = sorted({key for item in samples.values() for key in item["metrics"]})
        table = html_table(("Sample", *keys), [(sample, *(record["metrics"].get(key, "") for key in keys))
                                                for sample, record in sorted(samples.items())])
        sections.append(f"<details><summary>{escape(module)}</summary>{table}</details>")
    plots = _plot_series(active)
    report = ("<!doctype html><html lang='en'><meta charset='utf-8'><title>Quality control summary</title>"
              f"<h1>Quality control summary</h1>{html_table(header, rows)}{''.join(sections)}{_chart_section(plots)}</html>")
    output.mkdir(parents=True, exist_ok=True)
    data = output / "multiqc_data"
    data.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="quality-summary-", dir=output) as temporary:
        bundle = Path(temporary)
        with (bundle / "multiqc_general_stats.txt").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        payload = {**active, "report_plot_data": plots}
        (bundle / "multiqc_data.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        (bundle / "multiqc_report.html").write_text(report, encoding="utf-8")
        for name in ("multiqc_general_stats.txt", "multiqc_data.json"):
            (bundle / name).replace(data / name)
        (bundle / "multiqc_report.html").replace(output / "multiqc_report.html")
