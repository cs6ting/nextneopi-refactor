"""Render Ensembl-style tables from transcript annotations and release cache data."""

import argparse
from contextlib import nullcontext
from csv import DictWriter
from pathlib import Path
import re
from urllib.parse import unquote

from .transcript_consequences import _structural_span, _structural_type, _vcf_anchor_length
from .vep_protein_features import PROTEIN_COLUMNS, PROTEIN_DATA, protein_fields
from .vep_proteins import _annotation_entries, _layout, _read_vcf
from .vep_regulatory import RegulatoryIndex
from .vep_variants import ExistingVariantCache, KNOWN_VARIANT_COLUMNS


TRANSCRIPT_COLUMNS = (
    "Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type", "Consequence",
    "cDNA_position", "CDS_position", "Protein_position", "Amino_acids", "Codons", "IMPACT",
    "DISTANCE", "STRAND", "FLAGS", "VARIANT_CLASS", "SYMBOL", "SYMBOL_SOURCE", "HGNC_ID",
    "BIOTYPE", "CANONICAL", "MANE", "TSL", "APPRIS", "EXON", "INTRON", "HGVSc", "HGVSp", "HGVS_OFFSET",
)
METADATA_COLUMNS = (
    "MANE_SELECT", "MANE_PLUS_CLINICAL", "CCDS", "ENSP", "SWISSPROT", "TREMBL",
    "UNIPARC", "UNIPROT_ISOFORM", "GENE_PHENO",
)
MOTIF_COLUMNS = ("MOTIF_NAME", "MOTIF_POS", "HIGH_INF_POS", "MOTIF_SCORE_CHANGE", "TRANSCRIPTION_FACTORS")


def _variant_class(ref: str, alternatives: list[str]) -> str:
    sequences = [alt for alt in alternatives if alt != "*"]
    if not ref:
        return "insertion"
    if not any(sequences):
        return "deletion"
    if len(ref) == 1 and all(len(alt) == 1 for alt in sequences):
        return "SNV"
    if all(len(alt) == len(ref) for alt in sequences):
        return "substitution"
    return "indel"


def _site_fields(chrom: str, position: str, name: str, ref: str, alt: str, info=".", annotation_allele=None):
    alternatives = alt.split(",")
    begin = int(position)
    end = begin + len(ref) - 1
    kinds = [_structural_type(allele) for allele in alternatives]
    if any(kinds):
        info_fields = dict(value.split("=", 1) for value in info.split(";") if "=" in value)
        candidates = [(index, kind) for index, kind in enumerate(kinds) if kind and kind not in {"NON_REF", "*"}]
        match = next(((index, kind) for index, kind in candidates if alternatives[index] == annotation_allele), None)
        if match is None and annotation_allele is None and candidates:
            match = candidates[0]
        if match is not None:
            number, kind = match
            first, last = _structural_span(kind, begin, info_fields, number)
            span = str(last) if first + 1 == last else f"{first + 1}-{last}"
            classes = {"DEL": "deletion", "DUP": "duplication", "INS": "insertion", "INV": "inversion",
                       "BND": "translocation", "TRA": "translocation", "CNV": "copy_number_variation"}
            return {"Uploaded_variation": name.split(";", 1)[0] if name != "." else f"{chrom}_{begin}_{alt}",
                    "Location": f"{chrom}:{span}", "VARIANT_CLASS": classes.get(kind, "structural_variant")}
        alternatives = [allele for allele, kind in zip(alternatives, kinds, strict=True) if kind is None] or ["*"]
    anchor = _vcf_anchor_length(ref, alternatives)
    if anchor:
        begin += anchor
        ref = ref[anchor:]
        alternatives = [allele[anchor:] if allele != "*" else allele for allele in alternatives]
    if name == ".":
        alleles = "/".join(allele or "-" for allele in (ref, *alternatives))
        name = f"{chrom}_{begin}_{alleles}"
    else:
        name = name.split(";", 1)[0]
    span = str(begin) if begin == end else f"{min(begin, end)}-{max(begin, end)}"
    return {"Uploaded_variation": name, "Location": f"{chrom}:{span}",
            "VARIANT_CLASS": _variant_class(ref, alternatives)}


def write_transcript_table(annotated: Path, output: Path, cache: Path | None = None, *,
                           known_variants: Path | None = None, regulatory=None, release_metadata=None) -> None:
    """Write transcript fields and optional co-located and regulatory annotations."""
    transcript_metadata = {}
    protein_metadata = False
    extra_columns = ()
    columns = TRANSCRIPT_COLUMNS
    if cache is not None and release_metadata is not None:
        raise ValueError("Use one source of VEP table transcript metadata")
    if release_metadata is not None:
        transcript_metadata = release_metadata
        extra_columns = METADATA_COLUMNS
        protein_metadata = True
    elif cache is not None:
        with cache.open(encoding="utf-8", newline="") as source:
            header = source.readline().rstrip("\r\n").split("\t")
            extra_columns = tuple(field for field in METADATA_COLUMNS if field in header)
            protein_metadata = set(PROTEIN_DATA).issubset(header)
            for line in source:
                attributes = dict(zip(header, line.rstrip("\r\n").split("\t"), strict=True))
                transcript_metadata[attributes["transcript"]] = attributes
    if extra_columns:
        after_mane = columns.index("MANE") + 1
        after_appris = columns.index("APPRIS") + 1
        mane_fields = tuple(field for field in extra_columns if field.startswith("MANE_"))
        cross_references = tuple(field for field in extra_columns if not field.startswith("MANE_"))
        columns = (*columns[:after_mane], *mane_fields, *columns[after_mane:after_appris],
                   *cross_references, *columns[after_appris:])
    if protein_metadata:
        at_exon = columns.index("EXON")
        at_hgvs = columns.index("HGVSc")
        columns = (*columns[:at_exon], *PROTEIN_COLUMNS[:2], *columns[at_exon:at_hgvs],
                   *PROTEIN_COLUMNS[2:], *columns[at_hgvs:])
    known_context = nullcontext()
    if known_variants is not None:
        at_impact = columns.index("IMPACT")
        existing, *frequencies = KNOWN_VARIANT_COLUMNS
        columns = (*columns[:at_impact], existing, *columns[at_impact:], *frequencies)
        known_context = ExistingVariantCache(known_variants)
    regulators = RegulatoryIndex(regulatory) if regulatory is not None else None
    if regulators is not None:
        columns = (*columns, *MOTIF_COLUMNS)
    output.parent.mkdir(parents=True, exist_ok=True)
    with (known_context as known, _read_vcf(annotated) as source,
          output.open("w", encoding="utf-8", newline="") as dest):
        dest.write("#" + "\t".join(columns) + "\n")
        writer = DictWriter(dest, columns, delimiter="\t", lineterminator="\n")
        fields = None
        for line in source:
            if line.startswith("##INFO=<ID=CSQ,"):
                fields = _layout(line)
            if line.startswith("#") or not line.strip():
                continue
            if fields is None:
                raise ValueError(f"{annotated} has no CSQ layout")
            row = line.rstrip("\n").split("\t", 8)
            symbolic = any(_structural_type(allele) for allele in row[4].split(","))
            site = _site_fields(*row[:5], info=row[7])
            args = row[0], int(row[1]), row[3], row[4].split(",")
            population = known.annotate(*args) if known else {}
            calls = [dict(zip(fields, map(unquote, annotation.split("|"))))
                     for _, annotations in _annotation_entries(row[7]) for annotation in annotations]
            if regulators is not None:
                regulatory_calls = regulators.annotate(*args, info=row[7])
                intergenic = [call for call in calls if not call["Feature_type"]]
                calls = [call for call in calls if call["Feature_type"]] + (regulatory_calls or intergenic)
            else:
                calls = [call for call in calls if call["Feature_type"] == "Transcript"]
            for call in calls:
                metadata = transcript_metadata.get(call["Feature"], {})
                row_fields = {column: call.get(column, "").replace("&", ",") or "-"
                              for column in TRANSCRIPT_COLUMNS}
                row_fields.update(_site_fields(*row[:5], info=row[7], annotation_allele=call["Allele"])
                                  if symbolic else site)
                row_fields["Gene"] = row_fields["Gene"].partition(".")[0]
                row_fields["Feature"] = row_fields["Feature"].partition(".")[0]
                row_fields["HGVSp"] = row_fields["HGVSp"].replace("=", "%3D")
                if flags := metadata.get("cds_flags"):
                    row_fields["FLAGS"] = flags
                if metadata.get("canonical") == "1":
                    row_fields["CANONICAL"] = "YES"
                mane = [tag for key, tag in (("mane_select", "MANE_Select"),
                                             ("mane_plus_clinical", "MANE_Plus_Clinical"))
                        if metadata.get(key) == "1"]
                row_fields["MANE"] = ",".join(mane) or "-"
                rank = re.fullmatch(r"(principal|alternative)_?(\d+)", metadata.get("appris", ""))
                if rank:
                    row_fields["APPRIS"] = rank[1][0].upper() + rank[2]
                row_fields.update({field: metadata.get(field) or "-" for field in extra_columns})
                if protein_metadata:
                    row_fields.update(protein_fields(call, metadata))
                if known:
                    annotations_for_allele = population.get(call["Allele"], {})
                    row_fields.update({field: annotations_for_allele.get(field, "-")
                                       for field in KNOWN_VARIANT_COLUMNS})
                if regulators is not None:
                    row_fields.update({column: call.get(column) or "-" for column in MOTIF_COLUMNS})
                writer.writerow(row_fields)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("annotated", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--known-variants", type=Path)
    parser.add_argument("--regulatory", type=Path)
    args = parser.parse_args()
    write_transcript_table(args.annotated, args.output, args.cache, known_variants=args.known_variants,
                           regulatory=args.regulatory)
