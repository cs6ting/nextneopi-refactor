"""Combine DNA calibration counts and regenerate the GATK report."""

from dataclasses import dataclass
from functools import lru_cache
from math import copysign, floor, frexp, ldexp, log, log10
from pathlib import Path
from struct import pack, unpack
from tempfile import TemporaryDirectory
from typing import TextIO

from .bqsr import empirical_quality, read_report_tables


_MISMATCH_SCALE = 100_000
_SCORE_COUNT = 94
_MAX_QUALITY_WITHOUT_MERGE_PENALTY = 6
_TABLE_KEYS = {
    "RecalTable0": ("ReadGroup", "EventType"),
    "RecalTable1": ("ReadGroup", "QualityScore", "EventType"),
    "RecalTable2": ("ReadGroup", "QualityScore", "CovariateValue", "CovariateName", "EventType"),
}
_COLUMN_FORMATS = {"QualityScore": "%d", "QuantizedScore": "%d", "Count": "%d", "Observations": "%d",
                   "Errors": "%.2f", "EmpiricalQuality": "%.4f", "EstimatedQReported": "%.4f"}

# Split constants and exponential coefficients from fdlibm's base-2 reduction.
# Copyright (C) 2004 by Sun Microsystems, Inc. All rights reserved.
# Developed at SunSoft, a Sun Microsystems, Inc. business.
# Permission to use, copy, modify, and distribute this software is freely
# granted, provided that this notice is preserved.
_LOG2_10_HIGH = float.fromhex("0x1.a934f00000000p+1")
_LOG2_10_LOW = float.fromhex("0x1.2f346e2bf924bp-24")
_LN2 = float.fromhex("0x1.62e42fefa39efp-1")
_LN2_HIGH = float.fromhex("0x1.62e43p-1")
_LN2_LOW = float.fromhex("-0x1.05c610ca86c39p-29")
_EXP_COEFFICIENTS = tuple(map(float.fromhex, ("0x1.555555555553ep-3", "-0x1.6c16c16bebd93p-9",
                                           "0x1.1566aaf25de2cp-14", "-0x1.bbd41c5d26bf1p-20", "0x1.6376972bea4d0p-25")))


def high_word(value: float) -> float:
    return unpack(">d", pack(">d", value)[:4] + b"\x00" * 4)[0]


@lru_cache(maxsize=4096)
def report_error_probability(quality: float) -> float:
    """Evaluate 10**(-Q/10) using the reduction used by the report producer."""
    exponent = quality / -10.0
    truncated = high_word(exponent)
    high = truncated * _LOG2_10_HIGH
    low = (exponent - truncated) * _LOG2_10_HIGH + exponent * _LOG2_10_LOW
    base_two = high + low
    integral = int(copysign(floor(abs(base_two) + 0.5), base_two))
    high -= integral
    truncated = high_word(high + low)
    leading = truncated * _LN2_HIGH
    trailing = (low - (truncated - high)) * _LN2 + truncated * _LN2_LOW
    reduced = leading + trailing
    roundoff = trailing - (reduced - leading)
    square = reduced * reduced
    polynomial = 0.0
    for coefficient in reversed(_EXP_COEFFICIENTS):
        polynomial = coefficient + square * polynomial
    denominator = reduced - square * polynomial
    correction = reduced * denominator / (denominator - 2.0) - (roundoff + reduced * roundoff)
    return ldexp(1.0 - (correction - reduced), integral)


def report_quality(probability: float) -> float:
    if probability == 1.0:
        return -0.0
    significand, exponent = frexp(probability)
    # Reduce log10 in two terms so a near-integer prior lands on the same side
    # of the empirical-quality calculation's integer truncation.
    fractional = exponent * 3.6942390771589308e-13 + 0.4342944819032518 * log(significand)
    return -10 * (exponent * 0.30102999566361177 + fractional)


@dataclass
class CalibrationCount:
    observations: int
    scaled_errors: float
    prior: float

    def combine(self, other: "CalibrationCount") -> None:
        expected_errors = (
            self.observations * report_error_probability(self.prior)
            + other.observations * report_error_probability(other.prior)
        )
        self.observations += other.observations
        self.scaled_errors += other.errors * _MISMATCH_SCALE
        self.prior = report_quality(expected_errors / self.observations)

    @property
    def errors(self) -> float:
        return self.scaled_errors / _MISMATCH_SCALE


def quantize_qualities(histogram: list[int], levels: int) -> list[int]:
    """Greedily merge adjacent quality bins by their weighted log-error penalty."""
    if levels < 1:
        raise ValueError("The report must request at least one quality level")
    probabilities = [10 ** (-quality / 10) for quality in range(len(histogram))]
    errors = [min(floor(count * probability), 2**31 - 1)
              for count, probability in zip(histogram, probabilities, strict=True)]

    def error_rate(left: int, end: int) -> float:
        observations = sum(histogram[left:end])
        return (sum(errors[left:end]) + 1) / (observations + 1) if observations else 0.0

    def merge_penalty(left: int, end: int) -> float:
        rate = error_rate(left, end)
        if rate == 0:
            return 0.0
        log_rate = log10(rate)
        return sum(histogram[quality] * abs(log10(probabilities[quality]) - log_rate)
                   for quality in range(max(left, _MAX_QUALITY_WITHOUT_MERGE_PENALTY + 1), end))

    endpoints = list(range(len(histogram) + 1))
    while len(endpoints) - 1 > levels:
        # Keep the leftmost merge when costs are equal.
        middle = min(range(1, len(endpoints) - 1),
                     key=lambda i: merge_penalty(endpoints[i - 1], endpoints[i + 1]))
        endpoints.pop(middle)

    quantized = []
    for left, end in zip(endpoints, endpoints[1:]):
        if end - left == 1:
            quantized.append(left)
        else:
            rate = error_rate(left, end)
            quality = min(93, max(1, floor(-10 * log10(rate) + 0.5))) if rate else 93
            quantized.extend([quality] * (end - left))
    return quantized


def write_table(
    stream: TextIO, name: str, description: str, columns: tuple[str, ...], rows: list[tuple],
) -> None:
    formats = tuple(_COLUMN_FORMATS.get(column, "%s") for column in columns)
    values = [tuple(fmt % value for fmt, value in zip(formats, row, strict=True)) for row in rows]
    widths = [len(column) for column in columns]
    right_aligned = [True] * len(columns)
    for row in values:
        for index, cell in enumerate(row):
            widths[index] = max(widths[index], len(cell))
            if right_aligned[index] and cell not in ("null", "NA"):
                try:
                    float(cell)
                except ValueError:
                    right_aligned[index] = False

    def write_row(row: tuple[str, ...], align: list[bool]) -> None:
        stream.write("  ".join(cell.rjust(width) if right else cell.ljust(width)
                               for cell, width, right in zip(row, widths, align, strict=True)) + "\n")

    stream.write(f"#:GATKTable:{len(columns)}:{len(rows)}:{':'.join(formats)}:;\n")
    stream.write(f"#:GATKTable:{name}:{description}\n")
    write_row(columns, [False] * len(columns))
    for row in values:
        write_row(row, right_aligned)
    stream.write("\n")


def gather_reports(inputs: list[Path], output: Path) -> None:
    """Sum observations and mismatch counts by read group, score, covariate and event."""
    arguments: list[tuple[str, str]] = []
    counts: dict[str, dict[tuple, CalibrationCount]] = {name: {} for name in _TABLE_KEYS}
    for index, path in enumerate(inputs):
        tables = read_report_tables(path)
        if index == 0:
            arguments = [(row["Argument"], row["Value"]) for row in tables["Arguments"]]
        for name, columns in _TABLE_KEYS.items():
            table = counts[name]
            for row in tables[name]:
                key = tuple(int(row[column]) if column == "QualityScore" else row[column] for column in columns)
                observations = int(float(row["Observations"]))
                errors = float(row["Errors"]) * _MISMATCH_SCALE
                prior = float(row.get("EstimatedQReported", row.get("QualityScore")))
                current = CalibrationCount(observations, errors, prior)
                if key in table:
                    table[key].combine(current)
                else:
                    table[key] = current
    if not any(counts.values()):
        raise ValueError("No observations found in the calibration reports")

    histogram = [0] * _SCORE_COUNT
    report = {}
    for name, table in counts.items():
        rows = []
        for key, count in sorted(table.items()):
            quality = empirical_quality(count.observations, count.errors, count.prior)
            if name == "RecalTable1":
                histogram[quality] += count.observations
            reported = (count.prior,) if name == "RecalTable0" else ()
            rows.append((*key, quality, *reported, count.observations, count.errors))
        report[name] = rows
    write_report(output, arguments, histogram, report)


def write_report(
    output: Path, arguments: list[tuple[str, str]], histogram: list[int], report: dict[str, list[tuple]],
) -> None:
    levels = int(dict(arguments).get("quantizing_levels", 16))
    quantized = quantize_qualities(histogram, levels)

    with TemporaryDirectory(prefix=".bqsr-report-", dir=output.parent) as temporary:
        staged = Path(temporary) / output.name
        with staged.open("w", encoding="utf-8") as stream:
            stream.write("#:GATKReport.v1.1:5\n")
            write_table(stream, "Arguments", "Recalibration argument collection values used in this run",
                        ("Argument", "Value"), arguments)
            write_table(stream, "Quantized", "Quality quantization map", ("QualityScore", "Count", "QuantizedScore"),
                        list(zip(range(_SCORE_COUNT), histogram, quantized, strict=True)))
            for name, keys in _TABLE_KEYS.items():
                estimated = ("EstimatedQReported",) if name == "RecalTable0" else ()
                columns = (*keys, "EmpiricalQuality", *estimated, "Observations", "Errors")
                write_table(stream, name, "", columns, report[name])
        staged.replace(output)
