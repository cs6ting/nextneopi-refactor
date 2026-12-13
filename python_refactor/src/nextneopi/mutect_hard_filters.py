"""Evaluate the deterministic FilterMutectCalls quality rules from raw VCF annotations."""

import argparse
from dataclasses import dataclass
from math import log
from pathlib import Path

import pysam

from .mutect_evidence import staged_text


_STRONG_TUMOR_LOG10_ODDS = 5 / log(10)


@dataclass(frozen=True)
class QualityThresholds:
    base_quality: int = 20
    mapping_quality: int = 30
    read_position: int = 1
    fragment_length_difference: int = 10_000
    long_insertion_length: int = 5
    region_events: int = 3
    haplotype_events: int = 2
    strong_alternates: int = 1


@dataclass(frozen=True)
class QualityDecisions:
    site: tuple[str, ...]
    alleles: tuple[tuple[str, ...], ...]


def _values(record: pysam.VariantRecord, key: str) -> tuple:
    value = record.info[key] if key in record.info else None
    return value if isinstance(value, tuple) else () if value is None else (value,)


def quality_decisions(record: pysam.VariantRecord,
                      limits: QualityThresholds = QualityThresholds()) -> QualityDecisions:
    """Return hard-filter decisions before the learned probability model is applied."""
    alternates = record.alts or ()
    base = _values(record, "MBQ")
    mapping = _values(record, "MMQ")
    position = _values(record, "MPOS")
    fragments = _values(record, "MFRL")
    lod = _values(record, "TLOD")
    region_events = _values(record, "ECNT")
    haplotype_events = _values(record, "ECNTH")

    site = []
    if "PON" in record.info:
        site.append("panel_of_normals")
    if len(fragments) >= 2 and abs((fragments[1] or 0) - (fragments[0] or 0)) > limits.fragment_length_difference:
        site.append("fragment")
    if sum(value is not None and value > _STRONG_TUMOR_LOG10_ODDS for value in lod) > limits.strong_alternates:
        site.append("multiallelic")
    if region_events and haplotype_events and (
        (region_events[0] or 0) > limits.region_events or max(value or 0 for value in haplotype_events) > limits.haplotype_events
    ):
        site.append("clustered_events")

    alleles = []
    for i, alt in enumerate(alternates):
        reasons = []
        if i + 1 < len(base) and (base[i + 1] or 0) < limits.base_quality:
            reasons.append("base_qual")
        if i + 1 < len(mapping):
            sequence = not (alt == "*" or alt.startswith("<") or "[" in alt or "]" in alt)
            long_insertion = sequence and len(alt) - len(record.ref) >= limits.long_insertion_length
            quality = mapping[0] if long_insertion else mapping[i + 1]
            if (quality or 0) < limits.mapping_quality:
                reasons.append("map_qual")
        if i < len(position) and 0 <= (position[i] or 0) < limits.read_position:
            reasons.append("position")
        alleles.append(tuple(reasons))
    return QualityDecisions(tuple(site), tuple(alleles))


def write_quality_audit(source: Path, output: Path) -> None:
    """Write one row per alternate for comparison with an original filtered VCF."""
    with pysam.VariantFile(source) as records, staged_text(output) as destination:
        destination.write("contig\tposition\tref\talt\tsite_filters\tallele_filters\n")
        for record in records:
            decisions = quality_decisions(record)
            site = ",".join(decisions.site) or "."
            for alt, decisions_for_alt in zip(record.alts or (), decisions.alleles, strict=True):
                allele = ",".join(decisions_for_alt) or "."
                destination.write(f"{record.contig}\t{record.pos}\t{record.ref}\t{alt}\t{site}\t{allele}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.source.resolve() == args.output.resolve():
        parser.error("The source VCF and output TSV need distinct paths")
    write_quality_audit(args.source, args.output)


if __name__ == "__main__":
    main()
