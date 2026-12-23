"""Attach variant evidence to MixMHC2pred scores and publish rank-filtered rows."""

import csv
from pathlib import Path

from pysam import FastxFile

from .hla_ties import MIX_FIELDS, add_mix_group, tie_report
from .task_graph import write_status
from .pvac_inputs import _header, _open_vcf, _record, _typed


_VARIANT_COLUMNS = (
    "Chromosome", "Positions", "Ref", "Alt", "AF", "DP", "RAF", "RDP", "GX", "Normal_AF",
    "Normal_DP", "Symbol", "Transcript", "Variant_Type", "Variant",
)


def _sample_value(call, field, formats, default="NA"):
    if field not in call:
        return default
    if call[field] in {"", "."}:
        return "None"
    value = _typed(call, field, formats)
    # Number=A is a list in the parser. Publish the scalar for biallelic
    # evidence without discarding additional alleles in unsplit records.
    if field in {"AF", "RAF"} and isinstance(value, list) and len(value) == 1:
        value, = value
    return str(value)


def _variant_evidence(annotated: Path, tumor: str, normal: str):
    evidence = {}
    with _open_vcf(annotated) as source:
        header = _header(source)
        tumor_index, normal_index = header.samples.index(tumor), header.samples.index(normal)
        for line in source:
            if not line.strip() or line.startswith("#"):
                continue
            site = _record(line, header)
            if not site.annotations:
                continue
            annotation = site.annotations[0]
            tumor_call, normal_call = site.calls[tumor_index], site.calls[normal_index]
            expression = _sample_value(tumor_call, "GX", header.formats, default="None")
            if "|" in expression:
                expression = expression.split("|")[1]
            gene = annotation["SYMBOL"] or annotation["Gene"]
            transcript = annotation["Feature"]
            consequence = annotation["Consequence"]
            position, amino_acids = annotation["Protein_position"], annotation["Amino_acids"]
            alt = "".join(site.alleles)
            change = position + amino_acids
            key_change = (position + site.reference + "/" + alt
                          if "frameshift_variant" in consequence.split("&") else change)
            evidence[(gene, transcript, key_change)] = (
                site.chromosome, str(site.position), site.reference, alt,
                *(_sample_value(tumor_call, field, header.formats) for field in ("AF", "DP", "RAF", "RDP")),
                expression, *(_sample_value(normal_call, field, header.formats) for field in ("AF", "DP")),
                gene, transcript, consequence, change,
            )
    return _VARIANT_COLUMNS, evidence


def _junction_evidence(junctions: Path):
    with junctions.open(newline="", encoding="utf-8") as source:
        rows = csv.reader(source, delimiter="\t")
        columns = next(rows)
        return columns, {(row[3], row[17]): row for row in rows if len(row) >= 18}


def _peptide_key(name: str, splicing: bool):
    if splicing:
        _, _, junction, location, *_ = name.split(".")
        return junction, location
    _, fields = name.split(".", 1)
    gene, transcript, version, _, change = fields.rsplit(".", 4)
    return gene, f"{transcript}.{version}", change.split(":", 1)[0]


def write_mixmhc_reports(scores: Path, peptides: Path, all_scores: Path, filtered: Path, *,
                         annotated: Path, tumor: str, normal: str, junctions: Path | None = None,
                         ties: dict | None = None, ties_output: Path | None = None) -> None:
    """Join scored rows to the ordered FASTA and retain rows with rank at most 2."""
    if junctions is None:
        columns, evidence = _variant_evidence(annotated, tumor, normal)
    else:
        columns, evidence = _junction_evidence(junctions)
    splicing = junctions is not None
    rank_column = 21 if splicing else 18
    if (ties is None) != (ties_output is None):
        raise ValueError("Supply both scored ties and the HLA tie output")
    key_fields = (columns[3], columns[17], "Peptide", "Context") if splicing else MIX_FIELDS
    pending = dict(ties or {})
    groups = {}
    index = 0

    with (scores.open(encoding="utf-8") as source, FastxFile(str(peptides)) as fasta,
          all_scores.open("w", encoding="utf-8") as output, filtered.open("w", encoding="utf-8") as passing):
        names = iter(fasta)
        has_header = False
        for line in source:
            if line.startswith("#"):
                continue
            if line.startswith("Peptide"):
                header = "\t".join(columns) + "\t" + line
                labels = header.rstrip("\r\n").split("\t")
                output.write(header)
                passing.write(header)
                has_header = True
                continue
            record = next(names, None)
            if record is None or line.split("\t", 1)[0] != record.sequence:
                raise ValueError(f"MixMHC2pred scores and peptide FASTA are out of sync: {scores}")
            fields = evidence[_peptide_key(record.name, splicing)]
            row = "\t".join(fields) + "\t" + line
            output.write(row)
            rank = row.split("\t")[rank_column]
            retained = rank != "NA" and float(rank) <= 2
            if retained:
                passing.write(row)
            index += 1
            if str(index) in pending:
                scored = dict(zip(labels, row.rstrip("\r\n").split("\t"), strict=True))
                add_mix_group(groups, scored, key_fields, pending.pop(str(index)), record.name, retained)
        if not has_header or next(names, None) is not None:
            raise ValueError(f"MixMHC2pred score table is incomplete: {scores}")
    if pending:
        raise ValueError("HLA tie refers to a missing MixMHC2pred query")
    if ties_output is not None:
        write_status(ties_output, tie_report(key_fields, groups))
