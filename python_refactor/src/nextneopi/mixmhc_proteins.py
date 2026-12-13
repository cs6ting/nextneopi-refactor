"""Generate the long-protein FASTA consumed by the standalone class-II branch."""

import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from textwrap import wrap

from pysam import FastaFile, FastxFile, VariantFile
import yaml

from .peptide_fasta import PeptideFastaGenerator
from .peptide_properties import write_peptide_properties
from .pvac_inputs import write_variant_inputs
from .splice_inputs import annotated_keys, junction_candidates
from .splice_peptides import _personal_cds, coding_intervals
from .transcript_consequences import transcript_models


def _write_fasta_record(stream, identifier: str, sequence: str) -> None:
    stream.write(f">{identifier}\n")
    stream.writelines(f"{line}\n" for line in wrap(sequence, width=60, break_on_hyphens=False))


def _canonical_proteins(annotated: Path, phased: Path | None, sample: str, output: Path, flank: int) -> None:
    with TemporaryDirectory(prefix="mixmhc-proteins-", dir=output.parent) as directory:
        scratch = Path(directory)
        variants, nearby = scratch / "variants.tsv", scratch / "proximal.tsv"
        fasta, keys = scratch / "proteins.fa", scratch / "fasta-key.yml"
        write_variant_inputs(annotated, variants, sample=sample, phased=phased,
                             proximal_output=nearby if phased is not None else None,
                             flanking_bases=(flank + 1) * 4 if phased is not None else None)
        PeptideFastaGenerator(
            input_file=variants, flanking_sequence_length=flank, epitope_length=0,
            output_file=fasta, output_key_file=keys, downstream_sequence_length=None,
            proximal_variants_file=nearby if phased is not None else None,
        ).execute()
        mapping = yaml.safe_load(keys.read_text(encoding="utf-8")) or {}
        with FastxFile(str(fasta)) as proteins, output.open("w", encoding="utf-8") as target:
            for record in proteins:
                for identifier in mapping[int(record.name)]:
                    _write_fasta_record(target, identifier, record.sequence)
        if phased is not None:
            copyfile(nearby, output.with_suffix(output.suffix + ".proximal_variants.tsv"))


def _changed_window(wildtype: str, alternate: str, flank: int) -> str:
    prefix = 0
    for reference, changed in zip(wildtype, alternate):
        if reference != changed:
            break
        prefix += 1
    suffix = 0
    for reference, changed in zip(reversed(wildtype), reversed(alternate)):
        if reference != changed:
            break
        suffix += 1
    start = max(0, prefix - flank)
    stop = len(alternate) - max(0, suffix - flank)
    return alternate[start:stop]


def _splice_proteins(junctions: Path, annotated: Path, reference: Path, gtf: Path, sample: str,
                     output: Path, flank: int, flags: list[str]) -> None:
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False, exit_on_error=False)
    parser.add_argument("-j", "--junction-score", type=int, default=10)
    parser.add_argument("-v", "--variant-distance", type=int, default=100)
    parser.add_argument("--biotypes", default="protein_coding")
    parser.add_argument("--pass-only", action="store_true")
    parser.add_argument("--anchor-types", nargs="*", choices=("A", "D", "NDA", "DA", "N"),
                        default=("A", "D", "NDA"))
    settings, unknown = parser.parse_known_args(flags)
    if unknown:
        raise ValueError(f"Unsupported splice protein options: {' '.join(unknown)}")
    eligible = set(annotated_keys(annotated, sample, pass_only=settings.pass_only))
    candidates = ((row, variant, identity) for row, (variant, identity) in junction_candidates(
        junctions, gtf, score=settings.junction_score, distance=settings.variant_distance,
        biotypes=tuple(settings.biotypes.split(",")),
    ) if (variant, identity) in eligible and row["anchor"] in settings.anchor_types)
    models = None
    sequences = {}
    wildtypes = {}
    with FastaFile(str(reference)) as fasta, VariantFile(str(annotated)) as vcf:
        for row, variant, (gene, transcript, version, _) in candidates:
            if models is None:
                models = transcript_models(gtf)
            model = models.get(f"{transcript}.{version}") or models.get(transcript)
            if model is None or model.chrom != row["chrom"] or model.strand != row["strand"]:
                continue
            chrom, strand = model.chrom, -1 if model.reverse else 1
            cds = tuple(sorted((start + 1, stop) for start, stop, _ in model.cds))
            altered = coding_intervals(cds, (int(row["start"]), int(row["end"])), row["anchor"], strand)
            if not altered:
                continue
            if model.name not in wildtypes:
                wildtypes[model.name], _ = _personal_cds(fasta, vcf, sample, chrom, cds, strand)
            wildtype = wildtypes[model.name]
            alternate, _ = _personal_cds(fasta, vcf, sample, chrom, altered, strand)
            if wildtype and alternate and alternate not in wildtype:
                identifier = ".".join((gene, transcript, row["name"], variant, row["anchor"]))
                window = _changed_window(wildtype, alternate, flank)
                if window:
                    sequences[identifier] = window
    with output.open("w", encoding="utf-8") as target:
        for identifier, sequence in sequences.items():
            _write_fasta_record(target, identifier, sequence)


def write_mixmhc_proteins(annotated: Path, phased: Path | None, sample: str, output: Path, *,
                         junctions: Path | None = None, reference: Path | None = None, gtf: Path | None = None,
                         splice_flags: list[str] | None = None) -> None:
    flank = 31
    if junctions is None:
        _canonical_proteins(annotated, phased, sample, output, flank)
    else:
        if reference is None or gtf is None:
            raise ValueError("Splice protein generation requires reference FASTA and GTF")
        _splice_proteins(junctions, annotated, reference, gtf, sample, output, flank, splice_flags or [])
    write_peptide_properties(output, output.with_suffix(output.suffix + ".manufacturability.tsv"), "fasta")
