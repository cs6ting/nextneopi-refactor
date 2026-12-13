"""Calculate peptide composition and manufacturing flags for candidate tables."""

import csv
from collections.abc import Iterable
from pathlib import Path
import re

from pysam import FastxFile


HYDROPATHY = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    (1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8, 1.9,
     -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3), strict=True,
))
MANUFACTURING_FIELDS = (
    "cterm_7mer_gravy_score", "max_7mer_gravy_score", "difficult_n_terminal_residue",
    "c_terminal_cysteine", "c_terminal_proline", "cysteine_count", "n_terminal_asparagine",
    "asparagine_proline_bond_count",
)
PROBLEMATIC = "Problematic Positions"


def peptide_properties(sequence: str) -> dict:
    if len(sequence) < 7:
        return {}
    hydropathy = [HYDROPATHY[base] for base in sequence]
    means = [sum(hydropathy[i:i + 7]) / 7 for i in range(len(sequence) - 6)]
    values = (
        means[-1], max(means), sequence[0] in "QEC", sequence.endswith("C"), sequence.endswith("P"),
        sequence.count("C"), sequence.startswith("N"), sequence.count("NP"),
    )
    return dict(zip(MANUFACTURING_FIELDS, values, strict=True))


def _write_properties(rows, fields, column, stream):
    columns = [*fields, *(field for field in MANUFACTURING_FIELDS if field not in fields)]
    writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", restval="NA")
    writer.writeheader()
    for row in rows:
        writer.writerow({**row, **peptide_properties(row[column])})


def write_peptide_properties(source: Path, output: Path, file_type: str = "pVACseq") -> None:
    with output.open("w", newline="") as destination:
        if file_type == "fasta":
            with FastxFile(str(source)) as fasta:
                entries = ({"id": record.name, "peptide_sequence": record.sequence} for record in fasta)
                _write_properties(entries, ("id", "peptide_sequence"), "peptide_sequence", destination)
        else:
            with source.open(newline="") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                column = "MT Epitope Seq" if file_type == "pVACseq" else "Epitope Seq"
                _write_properties(reader, reader.fieldnames, column, destination)


def _problematic_motifs(entries: Iterable[str]) -> tuple[tuple[str, int | None], ...]:
    motifs = []
    for entry in entries:
        motif, colon, position = entry.partition(":")
        if not set(motif) <= HYDROPATHY.keys():
            raise ValueError(f"Unknown amino acid in problematic motif {entry!r}")
        offset = int(position) if colon else None
        if offset == 0:
            raise ValueError(f"Invalid position in problematic motif {entry!r}")
        motifs.append((motif, offset))
    return tuple(motifs)


def write_problematic_positions(source: Path, output: Path, entries: Iterable[str], *,
                                file_type: str = "pVACseq", hard: bool = False) -> None:
    motifs = _problematic_motifs(entries)
    column = "MT Epitope Seq" if file_type == "pVACseq" else "Epitope Seq"
    with source.open(newline="") as incoming, output.open("w", newline="") as destination:
        reader = csv.DictReader(incoming, delimiter="\t")
        fields = list(reader.fieldnames)
        if not hard and PROBLEMATIC not in fields:
            fields.append(PROBLEMATIC)
        writer = csv.DictWriter(destination, fieldnames=fields, delimiter="\t", restval="NA")
        writer.writeheader()
        for row in reader:
            peptide = row[column]
            positions = []
            for motif, offset in motifs:
                if offset is None:
                    positions.extend(str(match.start() + 1) for match in re.finditer(re.escape(motif), peptide))
                elif peptide.find(motif) + 1 == offset:
                    positions.append(str(offset))
            if not hard:
                row[PROBLEMATIC] = ",".join(positions) if positions else "None"
                writer.writerow(row)
            elif not positions:
                writer.writerow(row)
