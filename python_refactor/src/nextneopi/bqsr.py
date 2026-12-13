"""Apply a GATK base-quality recalibration report to a DNA BAM shard."""

from array import array
from bisect import bisect_right
from collections import defaultdict
from collections.abc import Iterator
from contextlib import ExitStack
from dataclasses import dataclass, field
from gzip import open as gzip_open
from math import log, log1p
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np
import pysam

try:
    from numba import njit
except ImportError:
    njit = None


_MAX_OBSERVATIONS = 2**31 - 2
_MIN_RECALIBRATED_QUALITY = 6
_BASE_CODES = bytes({65: 0, 67: 1, 71: 2, 84: 3}.get(base, 4) for base in range(256))
_LOG_ERROR_PROBABILITY = tuple((-quality * log(10) / 10) for quality in range(61))
_LOG_CORRECT_PROBABILITY = (0.0,) + tuple(
    log1p(-10 ** (-quality / 10)) for quality in range(1, 61)
)


def empirical_quality(observations: int, errors: float, prior: float) -> int:
    """Find the most likely Phred score with one error and one success added."""
    observations += 2
    mismatches = int(errors + 0.5) + 1
    if observations > _MAX_OBSERVATIONS:
        mismatches = int(mismatches * (_MAX_OBSERVATIONS / observations) + 0.5)
        observations = _MAX_OBSERVATIONS
    matches = observations - mismatches

    def log_posterior(quality: int) -> float:
        # Terms independent of quality cancel out when taking the maximum.
        difference = min(abs(int(quality - prior)), 40)
        return (mismatches * _LOG_ERROR_PROBABILITY[quality]
                + matches * _LOG_CORRECT_PROBABILITY[quality] - 2 * difference**2)

    # Q0 has zero likelihood if there is at least one successful observation.
    return max(range(1 if matches else 0, 61), key=log_posterior)


@dataclass
class ReadGroupModel:
    baseline: int
    reported: dict[int, int] = field(default_factory=dict)
    cycles: dict[tuple[int, int], int] = field(default_factory=dict)
    contexts: dict[tuple[int, str], int] = field(default_factory=dict)


@dataclass
class Recalibration:
    models: dict[str, ReadGroupModel]
    groups: set[str]
    context_size: int
    low_quality_tail: int
    max_cycle: int
    capped_quality: int


def read_report_tables(path: Path) -> dict[str, list[dict[str, str]]]:
    open_report = gzip_open if path.suffix == ".gz" else open
    tables: dict[str, list[dict[str, str]]] = {}
    columns: list[str] = []
    rows: list[dict[str, str]] | None = None
    with open_report(path, "rt", encoding="utf-8") as report:
        for raw_line in report:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("#:GATKTable:"):
                name = line.split(":", 3)[2]
                rows = None
                if name in ("Arguments", "Quantized", "RecalTable0", "RecalTable1", "RecalTable2"):
                    rows = tables[name] = []
                    columns = []
            elif rows is not None:
                # Arguments can include values such as paths with spaces.
                fields = line.split(maxsplit=1) if rows is tables.get("Arguments") else line.split()
                if columns:
                    rows.append(dict(zip(columns, fields, strict=True)))
                else:
                    columns = fields

    if tables.keys() != {"Arguments", "Quantized", "RecalTable0", "RecalTable1", "RecalTable2"}:
        raise ValueError(f"{path}: missing tables in recalibration report")
    return tables


def read_report(path: Path) -> Recalibration:
    tables = read_report_tables(path)
    arguments = {row["Argument"]: row["Value"] for row in tables["Arguments"]}
    models: dict[str, ReadGroupModel] = {}
    groups = {row["ReadGroup"] for row in tables["RecalTable0"]}
    for row in tables["RecalTable0"]:
        if row["EventType"] == "M":
            models[row["ReadGroup"]] = ReadGroupModel(
                empirical_quality(int(float(row["Observations"])), float(row["Errors"]),
                                  float(row["EstimatedQReported"]))
            )
    for row in tables["RecalTable1"]:
        model = models.get(row["ReadGroup"])
        if model is not None and row["EventType"] == "M":
            model.reported[int(row["QualityScore"])] = empirical_quality(
                int(float(row["Observations"])), float(row["Errors"]), model.baseline
            )
    for row in tables["RecalTable2"]:
        model = models.get(row["ReadGroup"])
        if model is None or row["EventType"] != "M":
            continue
        quality = int(row["QualityScore"])
        prior = model.reported.get(quality, model.baseline)
        delta = empirical_quality(int(float(row["Observations"])), float(row["Errors"]), prior) - prior
        if row["CovariateName"] == "Cycle":
            model.cycles[quality, int(row["CovariateValue"])] = delta
        elif row["CovariateName"] == "Context":
            model.contexts[quality, row["CovariateValue"]] = delta
    # GATK's default identity mapping stops before the final entry, Q93.
    capped_quality = next(int(row["QuantizedScore"]) for row in tables["Quantized"] if row["QualityScore"] == "93")
    return Recalibration(models, groups, int(arguments.get("mismatches_context_size", 2)),
                         int(arguments.get("low_quality_tail", 2)),
                         int(arguments.get("maximum_cycle_value", 500)), capped_quality)


def overlapping_reads(source: pysam.AlignmentFile, intervals: Path) -> Iterator[pysam.AlignedSegment]:
    regions: dict[str, list[tuple[int, int]]] = defaultdict(list)
    lengths = dict(zip(source.references, source.lengths))
    with intervals.open(encoding="utf-8") as interval_list:
        for number, line in enumerate(interval_list, start=1):
            if not line.strip() or line.startswith("@"):
                continue
            contig, start, end, *_ = line.split()
            left, right = int(start) - 1, int(end)
            if not 0 <= left < right <= lengths.get(contig, 0):
                raise ValueError(f"{intervals}:{number}: interval is outside the BAM reference")
            regions[contig].append((left, right))

    # Fetch once per contig to emit each intersecting read only once, in BAM order.
    for contig in source.references:
        starts: list[int] = []
        ends: list[int] = []
        for start, end in sorted(regions.get(contig, ())):
            if ends and start <= ends[-1]:
                ends[-1] = max(end, ends[-1])
            else:
                starts.append(start)
                ends.append(end)
        if starts:
            for read in source.fetch(contig, starts[0], ends[-1]):
                end = read.reference_end or read.reference_start + 1
                candidate = bisect_right(ends, read.reference_start)
                if candidate < len(starts) and starts[candidate] < end:
                    yield read


def recalibrate_read(
    read: pysam.AlignedSegment, model: ReadGroupModel, report: Recalibration
) -> None:
    # Covariates use sequencing orientation and the original qualities.
    sequence = read.get_forward_sequence()
    qualities = read.get_forward_qualities()
    left, right = 0, len(qualities)
    while left < right and qualities[left] <= report.low_quality_tail:
        left += 1
    while left < right and qualities[right - 1] <= report.low_quality_tail:
        right -= 1
    mate_sign = -1 if read.is_paired and read.is_read2 else 1
    adjusted = array("B", qualities)
    for offset, quality in enumerate(qualities):
        if quality < _MIN_RECALIBRATED_QUALITY:
            continue
        value = model.reported.get(quality, model.baseline)
        value += model.cycles.get((quality, (offset + 1) * mate_sign), 0)
        start = offset + 1 - report.context_size
        if start >= left and offset < right:
            value += model.contexts.get((quality, sequence[start:offset + 1]), 0)
        adjusted[offset] = report.capped_quality if value >= 93 else max(1, value)
    read.query_qualities = adjusted[::-1] if read.is_reverse else adjusted


def _dense_covariates(model: ReadGroupModel, report: Recalibration):
    if njit is None or not 1 <= report.context_size <= 5 or not 1 <= report.max_cycle <= 2048:
        return None
    reported = np.full(256, model.baseline, dtype=np.int16)
    cycles = np.zeros((2, 256, report.max_cycle), dtype=np.int16)
    contexts = np.zeros((256, 1 << (2 * report.context_size)), dtype=np.int16)
    for quality, value in model.reported.items():
        if 0 <= quality < 256:
            reported[quality] = value
    for (quality, cycle), value in model.cycles.items():
        if 0 <= quality < 256 and 1 <= abs(cycle) <= report.max_cycle:
            cycles[int(cycle < 0), quality, abs(cycle) - 1] = value
    for (quality, context), value in model.contexts.items():
        if not 0 <= quality < 256 or len(context) != report.context_size:
            continue
        if any(base not in "ACGT" for base in context):
            return None
        code = 0
        for base in context:
            code = (code << 2) | _BASE_CODES[ord(base)]
        contexts[quality, code] = value
    return reported, cycles, contexts


def _adjust_qualities(sequence, qualities, reported, cycles, contexts, size, low_tail, capped):
    left, right = 0, len(qualities)
    while left < right and qualities[left] <= low_tail:
        left += 1
    while left < right and qualities[right - 1] <= low_tail:
        right -= 1
    adjusted = np.empty(len(qualities), dtype=np.uint8)
    mask = (1 << (2 * size)) - 1
    code = valid = 0
    for offset, quality in enumerate(qualities):
        base = _BASE_CODES[sequence[offset]]
        if base < 4:
            code = ((code << 2) | base) & mask
            valid += 1
        else:
            code = valid = 0
        if quality < _MIN_RECALIBRATED_QUALITY:
            adjusted[offset] = quality
            continue
        value = int(reported[quality]) + int(cycles[quality, offset])
        if valid >= size and offset + 1 - size >= left and offset < right:
            value += int(contexts[quality, code])
        adjusted[offset] = capped if value >= 93 else max(1, value)
    return adjusted


if njit is not None:
    _adjust_qualities = njit(cache=True, nogil=True)(_adjust_qualities)


def apply_bqsr(input_bam: Path, output_bam: Path, table: Path, intervals: Path | None = None,
               *, scratch: Path | None = None) -> None:
    """Apply the default substitution-quality algorithm and publish an indexed BAM."""
    report = read_report(table)
    dense = {group: _dense_covariates(model, report) for group, model in report.models.items()}
    output_index = output_bam.with_suffix(".bai")
    with ExitStack() as stack:
        working = Path(stack.enter_context(TemporaryDirectory(prefix=".bqsr-", dir=scratch or output_bam.parent)))
        staged_bam = working / output_bam.name
        staged_index = staged_bam.with_suffix(".bai")
        with pysam.AlignmentFile(input_bam, "rb") as source:
            groups = {row["ID"]: row.get("PU", row["ID"]) for row in source.header.to_dict().get("RG", ())}
            lengths = source.lengths
            reads = source.fetch(until_eof=True) if intervals is None else overlapping_reads(source, intervals)
            with pysam.AlignmentFile(staged_bam, "wb", template=source) as destination:
                for read in reads:
                    if not read.has_tag("RG") or not read.query_length or read.query_qualities is None:
                        continue
                    if any(operator == 3 for operator, _ in read.cigartuples or ()):
                        continue
                    if not read.is_unmapped and (
                        read.reference_id < 0 or not 0 <= read.reference_start < lengths[read.reference_id]
                        or read.infer_query_length() != read.query_length
                    ):
                        continue

                    group = groups[read.get_tag("RG")]
                    if group not in report.groups:
                        raise ValueError(f"{table}: no calibration entry for read group {group}")
                    if read.query_length > report.max_cycle:
                        raise ValueError(f"{read.query_name}: exceeds calibration cycle limit {report.max_cycle}")
                    for tag in ("BI", "BD"):
                        if read.has_tag(tag):
                            read.set_tag(tag, None)
                    model = report.models.get(group)
                    covariates = dense.get(group)
                    if covariates is not None:
                        reported, cycles, contexts = covariates
                        adjusted = _adjust_qualities(
                            read.get_forward_sequence().encode("ascii"), bytes(read.get_forward_qualities()),
                            reported, cycles[int(read.is_paired and read.is_read2)], contexts, report.context_size,
                            report.low_quality_tail, report.capped_quality,
                        )
                        qualities = array("B", adjusted.tobytes())
                        read.query_qualities = qualities[::-1] if read.is_reverse else qualities
                    elif model is not None:
                        recalibrate_read(read, model, report)
                    destination.write(read)
        pysam.index("-o", str(staged_index), str(staged_bam))
        if working.stat().st_dev != output_bam.parent.stat().st_dev:
            local = Path(stack.enter_context(TemporaryDirectory(prefix=".bqsr-publish-", dir=output_bam.parent)))
            copied_bam, copied_index = local / staged_bam.name, local / staged_index.name
            copyfile(staged_bam, copied_bam)
            copyfile(staged_index, copied_index)
            staged_bam, staged_index = copied_bam, copied_index
        staged_bam.replace(output_bam)
        staged_index.replace(output_index)
