"""Load exon and intron sequence units from an HLA-HD dictionary or IPD records."""

from collections import defaultdict
import csv
from dataclasses import dataclass
from gzip import GzipFile, open as open_gzip
from io import TextIOWrapper
from itertools import chain
from pathlib import Path, PurePosixPath
import re
import tarfile
from zipfile import ZipFile


_ALLELE = re.compile(r"(?<![A-Z0-9])(?:HLA-)?([A-Z][A-Z0-9]*)\*([0-9]+(?::[0-9]+)+[A-Z]?)(?![0-9:])")
_FEATURE = re.compile(r"(exon|intron)[_. -]*(\d+)", re.IGNORECASE)
_FEATURE_SHORT = re.compile(r"(?:^|[_./-])([ei])(\d+)(?=[_./-]|$)", re.IGNORECASE)
_EMBL_COORDS = re.compile(r"[<>]?(\d+)\.\.[<>]?(\d+)$")
_EMBL_SITE = re.compile(r"[<>]?(\d+)$")
_NUMBER = re.compile(r'/number="?(\d+)')
_ACCESSION = re.compile(r"(?<![A-Z0-9])HLA[0-9]{5,}(?![0-9])")
_VERSIONED_GENE_SPLIT = re.compile(r"HLA_gene\.split\.\d+(?:\.\d+)+\.txt")
_FASTA_SUFFIXES = (".fa", ".fas", ".fasta", ".fna", ".fa.gz", ".fas.gz", ".fasta.gz", ".fna.gz")
_DICTIONARY_SUFFIXES = (*_FASTA_SUFFIXES, ".txt", ".txt.gz")
_ARCHIVE_SUFFIXES = (".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tar.xz")
_AMBIGUOUS_BASES = str.maketrans(dict.fromkeys("RYSWKMBDHVX", "N"))


@dataclass(frozen=True, order=True, slots=True)
class Region:
    gene: str
    kind: str
    number: int


def allele_name(value: str) -> str | None:
    match = _ALLELE.search(value)
    if match is None:
        return None
    return f"HLA-{match[1]}*{match[2]}"


def _gene(allele: str) -> str:
    return allele.removeprefix("HLA-").partition("*")[0]


def _fasta_records(source):
    header = None
    sequence = []
    for line in source:
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(sequence)
            header = line[1:].strip()
            sequence = []
        elif line.strip() and not line.startswith(";"):
            if header is None:
                raise ValueError("HLA dictionary FASTA starts without a header")
            sequence.append("".join(line.split()))
    if header is not None:
        yield header, "".join(sequence)


def _feature_label(text):
    match = _FEATURE.search(text) or _FEATURE_SHORT.search(text)
    if match is not None:
        return "exon" if match[1].lower().startswith("e") else "intron", int(match[2])
    return None


def _accession_map(source):
    lines = (line for line in source if line.strip() and not line.startswith("#"))
    aliases = {}
    for line in lines:
        fields = next(csv.reader((line,))) if "," in line else line.split()
        if len(fields) < 2:
            continue
        accession, label = map(str.strip, fields[:2])
        allele = allele_name(label)
        if _ACCESSION.fullmatch(accession) and allele is not None:
            if aliases.setdefault(accession, allele) != allele:
                raise ValueError(f"Conflicting sequences names for IPD accession {accession}")
    return aliases


def _find_accessions(dictionary: Path):
    root = dictionary.parent if dictionary.name == "dictionary" else dictionary
    for directory in (dictionary, root):
        for name in ("Allelelist.txt", "Allelelist.txt.gz"):
            path = directory / name
            if path.is_file():
                opener = open_gzip if path.suffix == ".gz" else open
                with opener(path, "rt", encoding="utf-8-sig") as source:
                    return _accession_map(source)
    return {}


def _feature_members(source):
    """Map installed HLA-HD feature IDs to their comma-separated allele names."""
    members = {}
    for line in source:
        fields = line.split(maxsplit=1)
        if len(fields) != 2 or fields[0].startswith("#") or _feature_label(fields[0]) is None:
            continue
        label, values = fields
        alleles = tuple(dict.fromkeys(f"HLA-{match[1]}*{match[2]}" for match in _ALLELE.finditer(values)))
        if alleles and members.setdefault(label, alleles) != alleles:
            raise ValueError(f"Conflicting HLA dictionary members for {label}")
    return members


def _region_fasta(source, name, aliases, members=None):
    # Some releases ship feature FASTAs with a text-file extension.
    for first in source:
        if first.strip() and not first.startswith(";"):
            break
    else:
        return
    if not first.startswith(">"):
        return
    filename_feature = _feature_label(name)
    for title, sequence in _fasta_records(chain((first,), source)):
        feature = _feature_label(title) or filename_feature
        if feature is None:
            continue
        alleles = dict.fromkeys(f"HLA-{match[1]}*{match[2]}" for match in _ALLELE.finditer(title))
        if members and title:
            alleles.update(dict.fromkeys(members.get(title.split(maxsplit=1)[0], ())))
        for match in _ACCESSION.finditer(title):
            if match[0] in aliases:
                alleles.setdefault(aliases[match[0]])
        for allele in alleles:
            yield Region(_gene(allele), *feature), allele, sequence


def _from_fasta(path: Path, aliases, members=None):
    opener = open_gzip if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as source:
        yield from _region_fasta(source, str(path), aliases, members)


def _from_archive(path: Path):
    with tarfile.open(path, "r:*") as archive:
        members = archive.getmembers()
        aliases = {}
        feature_members = {}
        loaded_dictionary = False
        for member in members:
            relative = PurePosixPath(member.name)
            if member.isfile() and "dictionary" in relative.parts[:-1] and relative.name == "convert.list":
                with archive.extractfile(member) as raw, TextIOWrapper(raw, encoding="ascii") as text:
                    feature_members.update(_feature_members(text))
            if member.isfile() and PurePosixPath(member.name).name in {"Allelelist.txt", "Allelelist.txt.gz"}:
                with archive.extractfile(member) as raw:
                    if member.name.endswith(".gz"):
                        with GzipFile(fileobj=raw) as uncompressed, TextIOWrapper(uncompressed, encoding="utf-8-sig") as text:
                            aliases.update(_accession_map(text))
                    else:
                        with TextIOWrapper(raw, encoding="utf-8-sig") as text:
                            aliases.update(_accession_map(text))
        for member in members:
            relative = PurePosixPath(member.name)
            if (not member.isfile() or "dictionary" not in relative.parts[:-1]
                    or not relative.name.lower().endswith(_DICTIONARY_SUFFIXES)):
                continue
            with archive.extractfile(member) as source:
                if relative.suffix == ".gz":
                    with GzipFile(fileobj=source) as uncompressed, TextIOWrapper(uncompressed, encoding="ascii") as text:
                        for record in _region_fasta(text, member.name, aliases, feature_members):
                            loaded_dictionary = True
                            yield record
                else:
                    with TextIOWrapper(source, encoding="ascii") as text:
                        for record in _region_fasta(text, member.name, aliases, feature_members):
                            loaded_dictionary = True
                            yield record
        if not loaded_dictionary:
            ipd = [member for member in members if member.isfile() and
                   PurePosixPath(member.name).name in {"hla.dat", "hla.dat.gz"}]
            if len(ipd) > 1:
                raise ValueError(f"Multiple IPD dictionary releases in {path}")
            if ipd:
                with archive.extractfile(ipd[0]) as raw:
                    if ipd[0].name.endswith(".gz"):
                        with GzipFile(fileobj=raw) as data, TextIOWrapper(data, encoding="ascii") as source:
                            yield from _ipd_records(source)
                    else:
                        with TextIOWrapper(raw, encoding="ascii") as source:
                            yield from _ipd_records(source)


def _from_ipd(path: Path):
    if path.suffix == ".zip":
        with ZipFile(path) as archive:
            members = [member for member in archive.namelist() if PurePosixPath(member).name == "hla.dat"]
            if len(members) != 1:
                raise ValueError(f"Expected one hla.dat in {path}")
            with archive.open(members[0]) as data, TextIOWrapper(data, encoding="ascii") as source:
                yield from _ipd_records(source)
        return
    opener = open_gzip if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as source:
        yield from _ipd_records(source)


def _ipd_intervals(location):
    if location.startswith("join(") and location.endswith(")"):
        spans = location[5:-1].split(",")
    else:
        spans = (location,)
    result = []
    for span in spans:
        if match := _EMBL_COORDS.fullmatch(span.strip()):
            result.append((int(match[1]), int(match[2])))
        elif match := _EMBL_SITE.fullmatch(span.strip()):
            result.append((int(match[1]), int(match[1])))
        else:
            return ()
    if any(left > right for left, right in result) or any(a[1] >= b[0] for a, b in zip(result, result[1:])):
        return ()
    return tuple(result)


def _ipd_records(source):
    allele, features, pending, sequence = None, [], None, []
    in_sequence = False
    for line in source:
        if line.startswith("//"):
            if allele is not None:
                bases = "".join(sequence)
                exons = sorted((number, spans[0][0], spans[-1][1])
                               for kind, number, spans in features if kind == "exon")
                introns = {number for kind, number, _ in features if kind == "intron"}
                for (number, _, end), (following, start, _) in zip(exons, exons[1:]):
                    if following == number + 1 and number not in introns and end + 1 < start:
                        features.append(("intron", number, ((end + 1, start - 1),)))
                for kind, number, spans in features:
                    if all(1 <= start <= stop <= len(bases) for start, stop in spans):
                        yield (Region(_gene(allele), kind, number), allele,
                               "".join(bases[start - 1:stop] for start, stop in spans))
            allele, features, pending, sequence = None, [], None, []
            in_sequence = False
        elif line.startswith("DE") and allele is None:
            allele = allele_name(line[2:])
        elif line.startswith("SQ"):
            in_sequence = True
        elif in_sequence and line[:1].isspace():
            sequence.extend(word for word in line.split() if word.isalpha())
        elif line.startswith("FT"):
            key = line[5:21].strip().lower()
            value = line[21:].strip()
            if key:
                pending = (key, value) if key in {"exon", "intron"} else None
            elif value.startswith("/allele="):
                allele = allele_name(value) or allele
            elif pending and (number := _NUMBER.match(value)):
                kind, location = pending
                if spans := _ipd_intervals(location):
                    features.append((kind, int(number[1]), spans))
                pending = None
            elif pending and not value.startswith("/"):
                pending = pending[0], pending[1] + value


def load_hla_regions(path: Path) -> dict[Region, dict[str, bytes]]:
    """Read an installed HLA-HD dictionary, release archive or IPD EMBL file."""
    groups = defaultdict(dict)
    if path.name.endswith((".dat", ".dat.gz", ".zip")):
        records = _from_ipd(path)
    elif path.name.endswith(_ARCHIVE_SUFFIXES):
        records = _from_archive(path)
    elif path.is_dir():
        dictionary = path / "dictionary" if (path / "dictionary").is_dir() else path
        aliases = _find_accessions(dictionary)
        membership_path = dictionary / "convert.list"
        members = None
        if membership_path.is_file():
            with membership_path.open(encoding="ascii") as source:
                members = _feature_members(source)
        files = sorted(file for file in dictionary.rglob("*") if file.is_file() and
                       file.name.lower().endswith(_DICTIONARY_SUFFIXES))
        records = (entry for file in files for entry in _from_fasta(file, aliases, members))
    else:
        records = _from_fasta(path, _find_accessions(path.parent))
    for region, allele, bases in records:
        # Flanking Ns in HLA-HD records are neutral padding.
        sequence = bases.upper().strip("N").translate(_AMBIGUOUS_BASES).encode("ascii")
        if not sequence:
            continue
        existing = groups[region].get(allele)
        if existing is None or existing == sequence:
            groups[region][allele] = sequence
        elif len(existing) == len(sequence) and all(a == b or ord("N") in (a, b)
                                                   for a, b in zip(existing, sequence, strict=True)):
            groups[region][allele] = bytes(b if a == ord("N") else a for a, b in zip(existing, sequence, strict=True))
        else:
            raise ValueError(f"Conflicting HLA feature sequence for {allele}, {region.kind} {region.number}")
    if not groups:
        raise ValueError(f"No numbered HLA exon/intron sequences found in {path}")
    return dict(groups)


def _read_gene_targets(source, present):
    genes = {}
    for line in source:
        if line.strip() and not line.startswith("#"):
            fields = re.split(r"[\t ,;]+", line.strip())
            for index, value in enumerate(fields):
                candidate = value.removeprefix("HLA-")
                if candidate in present:
                    targets = None
                    config = fields[index + 1:index + 3]
                    if len(config) == 2 and config[0].isdigit() and set(config[1]) <= {"0", "1"}:
                        length, mask = config
                        if len(mask) == int(length):
                            targets = frozenset(exon for exon, flag in enumerate(mask, 1) if flag == "1")
                    genes.setdefault(candidate, targets)
                    break
    return genes


def _bundled_gene_split(paths, name, dictionary):
    candidates = [path for path in paths if name(path) == "HLA_gene.split.txt"
                  or _VERSIONED_GENE_SPLIT.fullmatch(name(path))]
    standard = [path for path in candidates if name(path) == "HLA_gene.split.txt"]
    selected = standard or candidates
    if len(selected) > 1:
        raise ValueError(f"Multiple HLA gene split files in {dictionary}; set the gene split path explicitly")
    return selected[0] if selected else None


def split_gene_targets(path: Path | None, regions, *, dictionary: Path | None = None):
    """Return release loci in order with their initial exon sets, if specified."""
    present = dict.fromkeys(region.gene for region in regions)
    if path is None and dictionary is not None:
        if dictionary.is_dir():
            root = dictionary.parent if dictionary.name == "dictionary" else dictionary
            path = _bundled_gene_split((entry for entry in root.glob("HLA_gene.split*.txt") if entry.is_file()),
                                       lambda entry: entry.name, dictionary)
        elif dictionary.name.endswith(_ARCHIVE_SUFFIXES):
            with tarfile.open(dictionary, "r:*") as archive:
                member = _bundled_gene_split((member for member in archive if member.isfile()),
                                             lambda entry: PurePosixPath(entry.name).name, dictionary)
                if member is not None:
                    with archive.extractfile(member) as data, TextIOWrapper(data, encoding="ascii") as source:
                        genes = _read_gene_targets(source, present)
                    if not genes:
                        raise ValueError(f"No dictionary loci found in the gene split file inside {dictionary}")
                    return genes
    if path is None:
        return present
    with path.open(encoding="utf-8") as source:
        genes = _read_gene_targets(source, present)
    if not genes:
        raise ValueError(f"No dictionary loci found in {path}")
    return genes


def split_gene_order(path: Path | None, regions, *, dictionary: Path | None = None) -> tuple[str, ...]:
    return tuple(split_gene_targets(path, regions, dictionary=dictionary))
