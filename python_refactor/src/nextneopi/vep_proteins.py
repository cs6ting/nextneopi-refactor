"""Generate WildtypeProtein and FrameshiftSequence for VEP transcript annotations."""

from dataclasses import dataclass, field
from functools import lru_cache
from gzip import open as gzip_open
from pathlib import Path
import re
from urllib.parse import unquote

from .cis_splice import GTF_ATTRIBUTE
from .coding_sequence import COMPLEMENT, translate


PLUGIN_COLUMNS = ("FrameshiftSequence", "WildtypeProtein")
CDS_POSITION = re.compile(r"^(\d+)(?:-(\d+))?$")


@dataclass
class Transcript:
    chrom: str
    strand: str
    exons: list[tuple[int, int]] = field(default_factory=list)
    coding: list[tuple[int, int, int]] = field(default_factory=list)
    selenocysteine: list[tuple[int, int]] = field(default_factory=list)


def _read_vcf(path: Path):
    return gzip_open(path, "rt", encoding="utf-8") if path.suffix in (".gz", ".bgz") else path.open(encoding="utf-8")


def _layout(line: str) -> tuple[str, ...]:
    fields = line.rsplit("Format: ", 1)[-1].split('"', 1)[0].rstrip(">\n")
    result = tuple(fields.split("|"))
    required = {"Allele", "Consequence", "Feature_type", "Feature", "CDS_position"}
    if not required <= set(result):
        raise ValueError("VEP CSQ header does not define protein annotation inputs")
    return result


def _requested(source: Path) -> set[str]:
    transcripts = set()
    fields = None
    with _read_vcf(source) as stream:
        for line in stream:
            if line.startswith("##INFO=<ID=CSQ,"):
                fields = _layout(line)
            elif not line.startswith("#"):
                if fields is None:
                    raise ValueError(f"{source} has no CSQ layout")
                for _, annotations in _annotation_entries(line.split("\t", 8)[7]):
                    for annotation in annotations:
                        row = dict(zip(fields, annotation.split("|")))
                        if row.get("Feature_type") == "Transcript" and row.get("Feature"):
                            transcripts.add(row["Feature"].split(".", 1)[0])
    return transcripts


def _annotation_entries(info):
    for i, entry in enumerate(info.split(";")):
        if entry.startswith("CSQ="):
            yield i, entry[4:].split(",")


def _transcripts(gtf: Path, requested: set[str]):
    models = {}
    opener = gzip_open if gtf.suffix in {".gz", ".bgz"} else open
    with opener(gtf, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                continue
            chrom, _, feature, start, stop, _, strand, phase, attributes = line.split("\t", 8)
            if feature not in ("exon", "CDS", "Selenocysteine"):
                continue
            metadata = dict(GTF_ATTRIBUTE.findall(attributes))
            name = metadata.get("transcript_id", "").split(".", 1)[0]
            if name not in requested:
                continue
            model = models.get(name)
            if model is None:
                model = models[name] = Transcript(chrom, strand)
            if model.chrom != chrom or model.strand != strand:
                raise ValueError(f"GTF has conflicting placements for {name}")
            first, last = int(start) - 1, int(stop)
            if feature == "CDS":
                model.coding.append((first, last, int(phase) if phase != "." else 0))
            elif feature == "exon":
                model.exons.append((first, last))
            else:
                model.selenocysteine.append((first, last))
    return models


def _extract_model(model: Transcript, fasta):
    if not model.coding:
        return "", "", ""
    reverse = model.strand == "-"
    chrom = model.chrom
    references = set(fasta.references)
    if chrom not in references:
        bare = chrom.removeprefix("chr")
        aliases = (bare, f"chr{bare}", "MT", "chrM") if bare in {"M", "MT"} else (bare, f"chr{bare}")
        chrom = next((item for item in aliases if item in references), chrom)
    mitochondrial = chrom in {"chrM", "chrMT", "MT", "M"}
    exons = sorted(set(model.exons), reverse=reverse)
    codes = sorted(set(model.coding), reverse=reverse)
    coding = []
    coordinates = []
    for start, stop, _ in codes:
        seq = fasta.fetch(chrom, start, stop).upper()
        coding.append(seq.translate(COMPLEMENT)[::-1] if reverse else seq)
        coordinates.extend(range(stop - 1, start - 1, -1) if reverse else range(start, stop))
    phase = codes[0][2]
    cds = "".join(coding)[phase:]
    coordinates = coordinates[phase:]
    if not coordinates:
        return "", "", ""

    # The translated part and spliced 3' sequence together include the annotated stop codon.
    last = coordinates[-1]
    later = []
    for start, stop in exons:
        lo, hi = (start, min(stop, last)) if reverse else (max(start, last + 1), stop)
        if lo < hi:
            seq = fasta.fetch(chrom, lo, hi).upper()
            later.append(seq.translate(COMPLEMENT)[::-1] if reverse else seq)
    downstream = "".join(later)
    peptide = translate(cds, mitochondrial=mitochondrial)
    if model.selenocysteine:
        seleno_bases = {pos for start, stop in model.selenocysteine for pos in range(start, stop)}
        peptide = "".join("U" if aa == "*" and coordinates[index * 3] in seleno_bases else aa
                          for index, aa in enumerate(peptide))
    return cds, downstream, peptide.removesuffix("*")


def _allele_edit(ref: str, alt: str):
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return ref, alt


def frameshift_protein(cds: str, downstream: str, coordinates: str, inserted: str, *,
                       insertion: bool, mitochondrial: bool = False) -> str:
    match = CDS_POSITION.fullmatch(coordinates)
    if match is None:
        return ""
    a, second = match.groups()
    lo, hi = sorted((int(a), int(second or a)))
    if lo < 1 or hi > len(cds) + len(downstream):
        return ""
    first = lo if insertion else lo - 1
    last = hi - 1 if insertion else hi
    sequence = cds + downstream
    return translate(sequence[:first] + inserted + sequence[last:], to_stop=True, mitochondrial=mitochondrial)


def write_vep_proteins(source: Path, gtf: Path, reference: Path, output: Path) -> None:
    """Append two CSQ protein fields to transcripts from an already annotated VCF."""
    from pysam import FastaFile

    models = _transcripts(gtf, _requested(source))
    output.parent.mkdir(parents=True, exist_ok=True)
    with FastaFile(str(reference)) as fasta, _read_vcf(source) as incoming, output.open("w", encoding="utf-8") as out:
        @lru_cache(maxsize=512)
        def sequences(name):
            return _extract_model(models[name], fasta)

        fields = None
        for line in incoming:
            if line.startswith("##INFO=<ID=CSQ,"):
                fields = _layout(line)
                if set(fields) & set(PLUGIN_COLUMNS):
                    raise ValueError(f"{source} already contains protein plugin fields")
                line = line.replace("|".join(fields), "|".join((*fields, *PLUGIN_COLUMNS)), 1)
            elif not line.startswith("#"):
                if fields is None:
                    raise ValueError(f"{source} has no CSQ layout")
                row = line.rstrip("\n").split("\t")
                info = row[7].split(";")
                edits = {}
                for alt in row[4].split(","):
                    edit = _allele_edit(row[3], alt)
                    edits.setdefault(edit[1] or "-", edit)
                    edits.setdefault(alt, edit)
                for i, annotations in _annotation_entries(row[7]):
                    rewritten = []
                    for annotation in annotations:
                        parts = annotation.split("|")
                        values = dict(zip(fields, parts))
                        name = values.get("Feature", "").split(".", 1)[0]
                        shifted = wildtype = ""
                        if values.get("Feature_type") == "Transcript" and name in models:
                            cds, downstream, wildtype = sequences(name)
                            consequences = values.get("Consequence", "").split("&")
                            edit = edits.get(values.get("Allele"))
                            if cds and edit and "frameshift_variant" in consequences and not any("splice" in term for term in consequences):
                                deleted, inserted = edit
                                if models[name].strand == "-":
                                    inserted = inserted.translate(COMPLEMENT)[::-1]
                                shifted = frameshift_protein(cds, downstream, values.get("CDS_position", ""),
                                                             inserted, insertion=not deleted,
                                                             mitochondrial=models[name].chrom in {"chrM", "chrMT", "MT", "M"})
                        rewritten.append("|".join((*parts, *("" for _ in range(len(fields) - len(parts))), shifted, wildtype)))
                    info[i] = "CSQ=" + ",".join(rewritten)
                row[7] = ";".join(info)
                line = "\t".join(row) + "\n"
            out.write(line)


def _write_fasta_record(stream, name: str, sequence: str) -> None:
    stream.write(f">{name}\n")
    for start in range(0, max(1, len(sequence)), 80):
        stream.write(sequence[start:start + 80] + "\n")


def write_annotation_proteins(source: Path, cache: dict[str, dict[str, str]],
                              reference: Path, mutated: Path) -> None:
    """Publish the reference and edited proteins for non-frameshift CSQ entries."""
    reference.parent.mkdir(parents=True, exist_ok=True)
    mutated.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    with _read_vcf(source) as stream, reference.open("w", encoding="utf-8") as wt_out, \
            mutated.open("w", encoding="utf-8") as mut_out:
        fields = None
        for line in stream:
            if line.startswith("##INFO=<ID=CSQ,"):
                fields = _layout(line)
            if line.startswith("#") or not line.strip():
                continue
            if fields is None:
                raise ValueError(f"{source} has no CSQ layout")
            info = line.rstrip("\n").split("\t", 8)[7]
            for _, annotations in _annotation_entries(info):
                for annotation in annotations:
                    call = dict(zip(fields, map(unquote, annotation.split("|"))))
                    wildtype = cache.get(call["Feature"], {}).get("wildtype_protein")
                    hgvsp, peptides = call["HGVSp"], call["Amino_acids"]
                    terms = call["Consequence"].split("&")
                    positions = CDS_POSITION.fullmatch(call["Protein_position"])
                    if not (wildtype and hgvsp and peptides and positions) or "frameshift_variant" in terms:
                        continue
                    first, last = positions.groups()
                    start, stop = int(first) - 1, int(last or first)
                    if last is not None and peptides.startswith("-/"):
                        start = stop = int(first)
                    peptide = peptides.rpartition("/")[2]
                    if "stop_lost" not in terms:
                        peptide = peptide.replace("-", "")
                    translation = hgvsp.partition(":")[0].partition(".")[0]
                    if translation not in seen:
                        _write_fasta_record(wt_out, translation, wildtype)
                        seen.add(translation)
                    _write_fasta_record(mut_out, hgvsp, wildtype[:start] + peptide + wildtype[stop:])
