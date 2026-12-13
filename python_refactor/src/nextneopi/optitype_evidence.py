"""Prepare OptiType 1.3.5 allele evidence and write genotypes with the Python solver."""

from collections import Counter
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam
from scipy.sparse import coo_matrix

from .hla_typing import solve_genotype
from .optitype_reference import frequent_alleles, reference_id, reference_rows, text


@dataclass(frozen=True)
class OptiTypeEvidence:
    alleles: tuple[str, ...]
    patterns: tuple[frozenset[str], ...]
    weights: tuple[float, ...]


def _alignment_hits(path: Path) -> tuple[tuple[str, ...], dict[str, frozenset[str]]]:
    hits = {}
    with pysam.AlignmentFile(str(path), "r" if path.suffix == ".sam" else "rb") as alignments:
        names = tuple(map(reference_id, alignments.references))
        programs = alignments.header.to_dict().get("PG", [])
        first = programs[0] if programs else {}
        uses_xa = first.get("ID", "").lower() == "yara" and "-os" not in first.get("CL", "").split()
        for read in alignments.fetch(until_eof=True):
            if read.is_unmapped:
                continue
            initial = read.query_name not in hits
            alleles = hits.setdefault(read.query_name, set())
            alleles.add(names[read.reference_id])
            if initial and uses_xa and read.has_tag("XA"):
                alleles.update(reference_id(item.split(",", 1)[0])
                               for item in read.get_tag("XA").split(";") if item)
    return names, {name: frozenset(values) for name, values in hits.items()}


def _paired_hits(first: dict, second: dict, use_discordant: bool):
    if (len({name[-1:] for name in first}) == 1 and len({name[-1:] for name in second}) == 1):
        first = {name[:-1]: hits for name, hits in first.items()}
        second = {name[:-1]: hits for name, hits in second.items()}
    paired, weak = [], []
    for name, hits in first.items():
        if name not in second:
            weak.append(hits)
        elif joint := hits & second[name]:
            paired.append(joint)
        elif use_discordant:
            weak.append(hits | second[name])
    weak.extend(hits for name, hits in second.items() if name not in first)
    return paired, weak


def compact_evidence(alleles: tuple[str, ...], strong, weak=(), *, weak_weight: float = 0) -> OptiTypeEvidence:
    if not 0 <= weak_weight <= 1:
        raise ValueError("OptiType unpaired read weight must be in [0, 1]")
    eligible = frozenset(alleles)
    observed = Counter(hits & eligible for hits in strong)
    weak_hits = Counter(hits & eligible for hits in weak) if weak_weight else Counter()
    observed.pop(frozenset(), None)
    weak_hits.pop(frozenset(), None)
    signatures = dict.fromkeys(alleles, 0)
    for row, pattern in enumerate(dict.fromkeys((*observed, *weak_hits))):
        bit = 1 << row
        for allele in pattern:
            signatures[allele] |= bit
    representative = {}
    for allele, signature in signatures.items():
        representative.setdefault(signature, allele)
    ordered = sorted(representative, key=int.bit_count, reverse=True)
    retained = []
    for signature in ordered:
        if signature and all(signature & superior != signature for superior in retained):
            retained.append(signature)
    selected = tuple(sorted(representative[signature] for signature in retained))
    wanted = frozenset(selected)
    combined = Counter()
    for patterns, weight in ((observed, 1), (weak_hits, weak_weight)):
        for hits, count in patterns.items():
            remaining = hits & wanted
            if remaining:
                combined[remaining] += count * weight
    return OptiTypeEvidence(selected, tuple(combined), tuple(float(weight) for weight in combined.values()))


def read_optitype_metadata(path: Path, frequency: Path) -> dict[str, str]:
    """Read the original IMGT identifiers, flags and four-digit OptiType calls."""
    frequent = frequent_alleles(frequency)
    eligible = {}
    for row in reference_rows(path, "table", {"id", "4digit", "locus", "flags"}):
        identifier = reference_id(row["id"])
        allele = text(row["4digit"]).removeprefix("HLA-")
        locus = text(row["locus"])
        if locus in {"H", "G", "J"} or (allele in frequent and float(row["flags"]) == 0):
            if eligible.setdefault(identifier, allele) != allele:
                raise ValueError(f"Conflicting OptiType calls for {identifier} in {path}")
    if not eligible:
        raise ValueError(f"OptiType table and population list have no eligible allele IDs: {path}, {frequency}")
    return eligible


def prepare_optitype(alignments: tuple[Path, ...], allele_types: dict[str, str], *,
                     unpaired_weight: float = 0, use_discordant: bool = False) -> OptiTypeEvidence:
    if len(alignments) not in (1, 2):
        raise ValueError("OptiType requires one or two mate alignment files")
    references, first = _alignment_hits(alignments[0])
    hits = (first,)
    if len(alignments) == 2:
        other_references, second = _alignment_hits(alignments[1])
        if references != other_references:
            raise ValueError("OptiType mate alignments have different reference dictionaries")
        hits = (first, second)
    return prepare_optitype_hits(references, hits, allele_types, unpaired_weight=unpaired_weight,
                                use_discordant=use_discordant)


def prepare_optitype_hits(references, hits, allele_types, *, unpaired_weight=0, use_discordant=False):
    eligible = tuple(allele for allele in references if allele.partition("_")[0] in allele_types)
    if len(hits) == 1:
        return compact_evidence(eligible, hits[0].values())
    paired, weak = _paired_hits(*hits, use_discordant)
    return compact_evidence(eligible, paired, weak, weak_weight=unpaired_weight)


def write_optitype(alignments: tuple[Path, ...], metadata: Path, frequency: Path, output: Path, *,
                   unpaired_weight: float = 0, use_discordant: bool = False, beta: float = 0.009,
                   coverage_output: Path | None = None, features: Path | None = None, rna: bool = False) -> None:
    allele_types = read_optitype_metadata(metadata, frequency)
    evidence = prepare_optitype(alignments, allele_types, unpaired_weight=unpaired_weight,
                                use_discordant=use_discordant)
    selected = write_optitype_genotype(evidence, allele_types, output, beta=beta)
    if coverage_output is not None:
        from .optitype_coverage import allele_coverage, plot_allele_coverage

        plot_allele_coverage(allele_coverage(alignments, selected, metadata, features or metadata, rna=rna),
                             coverage_output)


def write_optitype_genotype(evidence: OptiTypeEvidence, allele_types: dict[str, str], output: Path, *,
                            beta: float = 0.009) -> tuple[str, ...]:
    if not evidence.patterns:
        raise ValueError("OptiType has no eligible allele evidence after pairing and filtering")
    columns = {allele: index for index, allele in enumerate(evidence.alleles)}
    pairs = [(row, columns[allele]) for row, pattern in enumerate(evidence.patterns) for allele in pattern]
    reads, alleles = zip(*pairs)
    matrix = coo_matrix((np.ones(len(pairs)), (reads, alleles)), shape=(len(evidence.patterns), len(columns)))
    calls = tuple(allele_types[allele.partition("_")[0]] for allele in evidence.alleles)
    loci = tuple(call.partition("*")[0] for call in calls)
    genotype = solve_genotype(matrix, evidence.weights, loci, ["_" in allele for allele in evidence.alleles], beta)
    selected = {}
    for index in genotype.selected:
        selected.setdefault(loci[index], []).append(calls[index])
    fields = []
    for locus in ("A", "B", "C"):
        alleles = selected.get(locus)
        fields.extend((alleles[0], alleles[-1]) if alleles else ("", ""))
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("", "A1", "A2", "B1", "B2", "C1", "C2", "Reads", "Objective"))
        writer.writerow((0, *fields, genotype.explained_reads, genotype.objective))
    return tuple(evidence.alleles[index] for index in genotype.selected if loci[index] in ("A", "B", "C"))
