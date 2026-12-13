"""Read published Ensembl regulatory intervals and locate overlaps."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from csv import DictReader
from itertools import accumulate
from pathlib import Path

from .transcript_consequences import _core_chrom, _structural_span, _structural_type, _vcf_anchor_length, _vcf_display_alts


class RegulatoryIndex:
    def __init__(self, intervals):
        groups = defaultdict(list)
        if isinstance(intervals, (str, Path)):
            with Path(intervals).open(encoding="utf-8", newline="") as source:
                intervals = tuple(DictReader(source, delimiter="\t"))
        for row in intervals:
            groups[_core_chrom(row["chromosome"])].append(
                (int(row["start"]), int(row["end"]), row["feature"], row["biotype"],
                 row.get("feature_type", "RegulatoryFeature"), row.get("motif_name", ""), row.get("strand", ""))
            )
        self.index = {}
        for chrom, rows in groups.items():
            rows.sort()
            starts = [row[0] for row in rows]
            stops = list(accumulate((row[1] for row in rows), max))
            self.index[chrom] = rows, starts, stops

    def annotate(self, chrom: str, position: int, reference: str, alternatives: list[str], *, info="."):
        source = self.index.get(_core_chrom(chrom))
        if not source:
            return []
        rows, starts, stops = source
        kinds = [_structural_type(allele) for allele in alternatives]
        sequence_alts = [allele for allele, kind in zip(alternatives, kinds, strict=True) if kind is None]
        display = iter(_vcf_display_alts(reference, sequence_alts))
        info_fields = dict(value.split("=", 1) for value in info.split(";") if "=" in value) if any(kinds) else {}
        annotations = []
        for offset, (allele, kind) in enumerate(zip(alternatives, kinds, strict=True)):
            if kind in {"NON_REF", "*"}:
                continue
            if kind is None:
                alt = next(display)
                if alt in {"*", "."}:
                    continue
                start = position + _vcf_anchor_length(reference, sequence_alts)
                end = position + len(reference) - 1
            else:
                alt = allele
                first, end = _structural_span(kind, position, info_fields, offset)
                start = first + 1
            matches = [row for row in rows[bisect_left(stops, start):bisect_right(starts, end)] if row[1] >= start]
            for left, stop, name, biotype, feature_type, motif, strand in sorted(matches, key=lambda row: row[2]):
                enclosed = start <= left and end >= stop
                category = "TF_binding_site" if feature_type == "MotifFeature" else "regulatory_region"
                term = category + "_variant"
                if enclosed and (alt == "-" or kind == "DEL"):
                    term = category + "_ablation&" + term
                elif enclosed and kind == "DUP":
                    term = category + "_amplification&" + term
                annotation = {"Allele": alt, "Feature": name, "Feature_type": feature_type,
                              "Consequence": term, "IMPACT": "MODIFIER", "BIOTYPE": biotype}
                if feature_type == "MotifFeature":
                    first, last = max(left, start), min(stop, end)
                    pos = (stop - last + 1, stop - first + 1) if strand == "-1" else (first - left + 1, last - left + 1)
                    annotation.update(MOTIF_NAME=motif, MOTIF_POS=str(pos[0]) if pos[0] == pos[1]
                                      else f"{pos[0]}-{pos[1]}")
                annotations.append(annotation)
        return annotations
