"""Prepare the class-II allele list and peptide queries for MixMHC2pred."""

from itertools import product
from pathlib import Path
import re

from pysam import FastxFile


_DR_LOCI = ("DRB1", "DRB3", "DRB4", "DRB5")
_HETERODIMERS = (("DQA1", "DQB1"), ("DPA1", "DPB1"))
_ALLELE = re.compile(r"HLA-([A-Z0-9]+)\*([0-9:]+)")


def mixmhc_alleles(hla: Path, allele_list: Path) -> list[str]:
    """Return supported DR alleles and all supported DQ/DP chain pairs."""
    supported = {}
    with allele_list.open(encoding="utf-8") as source:
        for line in source:
            fields = line.strip().split("\t")
            if len(fields) == 2 and "HLA-" in fields[1]:
                name, official = fields
                supported[official] = name
    if not supported:
        raise ValueError(f"No MixMHC2pred alleles defined in {allele_list}")

    loci = (*_DR_LOCI, "DQA1", "DQB1", "DPA1", "DPB1")
    typed = {locus: [] for locus in loci}
    with hla.open(encoding="utf-8") as source:
        for line in source:
            locus, *calls = line.strip().split("\t")
            if locus not in typed or not calls:
                continue
            alleles = []
            for call in calls:
                match = _ALLELE.match(call)
                if match is not None:
                    gene, fields = match.groups()
                    alleles.append("_".join((gene, *fields.split(":")[:2])))
            typed[locus] = alleles

    candidates = [allele for locus in _DR_LOCI for allele in typed[locus]]
    for alpha, beta in _HETERODIMERS:
        candidates.extend(f"{left}__{right}" for left, right in product(typed[alpha], typed[beta]))
    allowed = set(supported.values())
    return [allele for allele in candidates if allele in allowed]


def _peptide_windows(name: str, sequence: str, lengths: tuple[int, ...]):
    index = 0
    for length in lengths:
        for start in range(len(sequence) - length + 1):
            end = start + length
            peptide = sequence[start:end]
            upstream = sequence[max(0, start - 3):start]
            downstream = sequence[end:end + 3]
            context = upstream.ljust(3, "-") + peptide[:3] + peptide[-3:] + downstream.rjust(3, "-")
            yield f"{name}:{length}_{index}", peptide, context
            index += 1


def write_mixmhc_queries(proteins: Path, peptides: Path, queries: Path, lengths: tuple[int, ...], *,
                         splicing: bool) -> None:
    """Write changed canonical windows or all splice windows in input order."""
    if not lengths or any(length <= 0 for length in lengths):
        raise ValueError("MixMHC2pred peptide lengths must be positive")

    wildtype = {}
    candidates = {}
    with FastxFile(str(proteins)) as records:
        for record in records:
            name = record.name
            if not splicing and name.startswith("WT"):
                for key, peptide, _ in _peptide_windows(name.removeprefix("WT."), record.sequence, lengths):
                    wildtype[key] = peptide
                continue
            name = name if splicing else name.removeprefix("MT.")
            for key, peptide, context in _peptide_windows(name, record.sequence, lengths):
                candidates[key] = peptide, context

    with peptides.open("w", encoding="utf-8") as fasta, queries.open("w", encoding="utf-8") as tsv:
        for key, (peptide, context) in candidates.items():
            if splicing or (key in wildtype and peptide != wildtype[key]):
                fasta.write(f">{key}\n{peptide}\n")
                tsv.write(f"{peptide}\t{context}\n")
