"""Type HLA loci from a named allele panel and paired-read evidence."""

from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from gzip import GzipFile, open as open_gzip
from io import TextIOWrapper
from itertools import combinations_with_replacement
from math import isfinite
from pathlib import Path, PurePosixPath
import re
import tarfile

from pysam import FastxFile

from .hla_alignment import HlaPanel
from .hla_hd_dictionary import allele_name


_HLA_NAME = re.compile(r"(?:HLA-)?([A-Z][A-Z0-9]*)\*([0-9]+(?::[0-9]+)+[A-Z]?)")
_UNTYPED = "Not typed"
_FREQUENCY_SUFFIXES = (".txt", ".tsv", ".csv", ".freq", ".txt.gz", ".tsv.gz", ".csv.gz", ".freq.gz")
_COUNT_FILENAME = re.compile(r"([A-Z][A-Z0-9]*)_count\.txt(?:\.gz)?")


def _read_panel(path: Path):
    records = {}
    with FastxFile(str(path)) as fasta:
        for record in fasta:
            matches = (_HLA_NAME.fullmatch(token) for token in (record.name, *(record.comment or "").split()))
            match = next((match for match in matches if match is not None), None)
            if match is None:
                raise ValueError(f"No HLA allele name for {record.name!r} in {path}")
            name = f"HLA-{match[1]}*{match[2]}"
            bases = record.sequence.upper().encode("ascii")
            if records.setdefault(name, bases) != bases:
                raise ValueError(f"Conflicting references for {name} in {path}")
    return records


def _name_key(name: str) -> str:
    return name.removesuffix("/1").removesuffix("/2")


def _locus(allele: str) -> str:
    return allele.removeprefix("HLA-").partition("*")[0]


def _evidence(panel: HlaPanel, reads: tuple[Path, ...], min_length: int):
    evidence = defaultdict(Counter)
    with ExitStack() as stack:
        inputs = [stack.enter_context(FastxFile(str(path))) for path in reads]
        for records in zip(*inputs, strict=True):
            if len(records) == 2 and _name_key(records[0].name) != _name_key(records[1].name):
                raise ValueError("HLA FASTQ mates have different names")
            hits = []
            for record in records:
                if len(record.sequence) >= min_length:
                    _, alleles = panel.best_alleles(record.sequence.encode("ascii"))
                    if alleles:
                        hits.append(alleles)
            if not hits:
                continue
            supported = frozenset.intersection(*hits)
            # Conflicting mapped ends do not supply a consistent locus observation.
            if supported and len(loci := {_locus(allele) for allele in supported}) == 1:
                evidence[loci.pop()][supported] += 1
    return evidence


def _record_frequency(frequencies, allele, value):
    if frequencies.setdefault(allele, value) != value:
        raise ValueError(f"Conflicting HLA frequencies for {allele}; supply one population table")


def _read_population_counts(source, file, locus, frequencies, population_counts):
    counts = {}
    for line in source:
        fields = line.split("#", 1)[0].split()
        if not fields:
            continue
        if len(fields) != 2 or not fields[1].isdecimal():
            raise ValueError(f"Invalid HLA population count in {file}: {line.rstrip()}")
        allele = allele_name(fields[0])
        count = int(fields[1])
        if allele is None or allele.removeprefix("HLA-").partition("*")[0] != locus:
            raise ValueError(f"Invalid HLA population allele in {file}: {line.rstrip()}")
        if counts.setdefault(allele, count) != count:
            raise ValueError(f"Conflicting HLA population counts for {allele} in {file}")
    total = sum(counts.values())
    for allele, count in counts.items():
        _record_frequency(frequencies, allele, count / total if total else 0.0)
    if population_counts is not None:
        locus_counts = population_counts.setdefault(locus, {})
        for allele, count in counts.items():
            if locus_counts.setdefault(allele, count) != count:
                raise ValueError(f"Conflicting HLA population counts for {allele}")


def _read_frequency_rows(source, file, frequencies, population_counts):
    if count_table := _COUNT_FILENAME.fullmatch(PurePosixPath(file).name):
        _read_population_counts(source, file, count_table[1], frequencies, population_counts)
        return
    columns = None
    for line in source:
        raw_line = line.split("#", 1)[0].strip()
        fields = next(csv.reader((raw_line,), skipinitialspace=True)) if "," in raw_line else raw_line.split()
        if not fields:
            continue
        if columns is None:
            keys = [field.lower().strip().replace("-", "_").replace("(%)", "_pct") for field in fields]
            allele_col = next((i for i, field in enumerate(keys) if field in {"allele", "hla_allele"}), None)
            freq_col = next((i for i, field in enumerate(keys) if field in {"frequency", "freq", "frequency_pct"}), None)
            if allele_col is not None and freq_col is not None:
                columns = allele_col, freq_col, keys[freq_col].endswith("_pct")
                continue
            if len(fields) != 2 or allele_name(fields[0]) is None:
                raise ValueError(f"Unrecognized HLA frequency layout in {file}")
            columns = 0, 1, False
        allele_col, freq_col, percent = columns
        if max(allele_col, freq_col) >= len(fields):
            raise ValueError(f"Truncated HLA frequency row in {file}: {raw_line}")
        name = allele_name(fields[allele_col])
        raw = fields[freq_col].strip()
        value = float(raw.removesuffix("%")) / (100 if percent or raw.endswith("%") else 1)
        if name is None or not isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f"Invalid HLA allele frequency in {file}: {raw_line}")
        _record_frequency(frequencies, name, value)


def _frequency_table(path: Path | None, *, from_archive: bool = False, population_counts=None):
    if path is None:
        return {}
    frequencies = {}
    if from_archive:
        with tarfile.open(path, "r:*") as archive:
            for member in archive:
                relative = PurePosixPath(member.name)
                if not member.isfile() or "freq_data" not in relative.parts[:-1] or not relative.name.lower().endswith(
                    _FREQUENCY_SUFFIXES
                ):
                    continue
                with archive.extractfile(member) as raw:
                    if relative.suffix == ".gz":
                        with GzipFile(fileobj=raw) as unpacked, TextIOWrapper(unpacked, encoding="utf-8-sig") as source:
                            _read_frequency_rows(source, member.name, frequencies, population_counts)
                    else:
                        with TextIOWrapper(raw, encoding="utf-8-sig") as source:
                            _read_frequency_rows(source, member.name, frequencies, population_counts)
        return frequencies
    files = sorted(file for file in path.iterdir() if file.is_file() and
                   file.name.lower().endswith(_FREQUENCY_SUFFIXES)) if path.is_dir() else [path]
    for file in files:
        opener = open_gzip if file.suffix == ".gz" else open
        with opener(file, "rt", encoding="utf-8-sig") as source:
            _read_frequency_rows(source, file, frequencies, population_counts)
    if not frequencies:
        raise ValueError(f"No HLA allele frequencies found in {path}")
    return frequencies


def _diploid_call(observations, frequencies, minimum_templates: int) -> tuple[str, str]:
    if sum(observations.values()) < minimum_templates:
        return _UNTYPED, _UNTYPED
    # Alleles that explain exactly the same templates share one evidence mask.
    masks = defaultdict(int)
    weights = tuple(observations.values())
    for index, alleles in enumerate(observations):
        for allele in alleles:
            masks[allele] |= 1 << index
    support_cache = {0: 0}

    def support(mask):
        if mask not in support_cache:
            bits = mask
            count = 0
            while bits:
                bit = bits & -bits
                count += weights[bit.bit_length() - 1]
                bits ^= bit
            support_cache[mask] = count
        return support_cache[mask]

    unique_support = defaultdict(list)
    for allele, mask in masks.items():
        unique_support[mask].append(allele)
    for mask, alleles in unique_support.items():
        top = max(frequencies.get(allele, 0) for allele in alleles)
        unique_support[mask] = [allele for allele in alleles if frequencies.get(allele, 0) == top]

    best = None
    winning_masks = []
    for first, second in combinations_with_replacement(unique_support, 2):
        left, right = unique_support[first][0], unique_support[second][0]
        score = (support(first | second), support(first & second),
                 frequencies.get(left, 0) + frequencies.get(right, 0))
        if best is None or score > best:
            best = score
            winning_masks = [(first, second)]
        elif score == best:
            winning_masks.append((first, second))
    fixed = None
    for first, second in winning_masks:
        left, right = unique_support[first], unique_support[second]
        shared = Counter(group[0] for group in (left, right) if len(group) == 1)
        fixed = shared if fixed is None else fixed & shared
    resolved = sorted(fixed.elements()) if fixed else []
    resolved.extend((_UNTYPED,) * (2 - len(resolved)))
    return resolved[0], resolved[1]


def write_hla_diploid(reads: tuple[Path, ...], reference: Path, output: Path, *,
                     frequencies: Path | None = None, min_length: int = 50, min_templates: int = 2) -> None:
    if len(reads) not in {1, 2} or min_length < 1 or min_templates < 1:
        raise ValueError("HLA typing requires one or two FASTQs and positive evidence thresholds")
    records = _read_panel(reference)
    evidence = _evidence(HlaPanel(records.items()), reads, min_length)
    priors = _frequency_table(frequencies)
    with output.open("w", encoding="utf-8") as stream:
        for locus in dict.fromkeys(map(_locus, records)):
            first, second = _diploid_call(evidence[locus], priors, min_templates)
            stream.write(f"{locus}\t{first}\t{second}\n")
