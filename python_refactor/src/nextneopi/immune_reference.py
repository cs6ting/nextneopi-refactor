"""Read human MiXCR references from their RepSeq.io library."""

from collections import defaultdict
from dataclasses import dataclass
from gzip import GzipFile, open as open_gzip
import json
from pathlib import Path, PurePosixPath
import re
from urllib.parse import unquote
from zipfile import ZipFile

from pysam import FastxFile

from .coding_sequence import COMPLEMENT


_POINT_ALIASES = (
    ("UTR5Begin", "V5UTRBegin"), ("L1Begin", "V5UTREnd"), ("L1End", "VIntronBegin"),
    ("L2Begin", "VIntronEnd"), ("FR1Begin", "L2End"), ("CDR1Begin", "FR1End"),
    ("FR2Begin", "CDR1End"), ("CDR2Begin", "FR2End"), ("FR3Begin", "CDR2End"),
    ("CDR3Begin", "FR3End"), ("FR4Begin", "CDR3End"),
)
_REGION_POINTS = {
    "V": ("FR1Begin", "VEnd"), "D": ("DBegin", "DEnd"),
    "J": ("JBegin", "FR4End"), "C": ("CBegin", "CExon1End"),
}
_ALLELE_EDITS = re.compile(r"S([ACGTN])(\d+)([ACGTN])|I(\d+)([ACGTN])|D([ACGTN])(\d+)")


@dataclass(frozen=True, slots=True)
class Segment:
    name: str
    chain: str
    kind: str
    sequence: str
    anchor: int | None
    points: tuple[tuple[str, int], ...] = ()


def _sequence_fragments(libraries):
    fragments = defaultdict(list)
    for library in libraries:
        for entry in library.get("sequenceFragments", ()):
            bounds = entry["range"]
            start, stop = bounds["from"], bounds["to"]
            sequence = entry["sequence"].upper()
            if stop - start != len(sequence):
                raise ValueError(f"Inconsistent RepSeq.io fragment range for {entry['uri']}")
            fragments[entry["uri"]].append((start, stop, sequence))
    return fragments


def _base_fragments(uri, fragments, fasta_cache, path):
    if uri in fragments:
        return fragments[uri]
    if not uri.startswith("file://"):
        raise ValueError(f"RepSeq.io sequence {uri!r} needs an embedded fragment in {path}")
    filename, separator, identifier = uri.removeprefix("file://").partition("#")
    if not separator or not identifier:
        raise ValueError(f"Missing RepSeq.io FASTA record identifier in {uri!r}")
    fasta = (path.parent / unquote(filename)).resolve()
    if fasta not in fasta_cache:
        records = {}
        with FastxFile(str(fasta)) as source:
            for record in source:
                sequence = record.sequence.upper()
                for alias in record.name.split("|"):
                    if alias and records.setdefault(alias, sequence) != sequence:
                        records[alias] = None
        fasta_cache[fasta] = records
    sequence = fasta_cache[fasta].get(unquote(identifier))
    if sequence is None:
        raise ValueError(f"Missing or ambiguous RepSeq.io record {identifier!r} in {fasta}")
    return [(0, len(sequence), sequence)]


def _feature_ranges(kind, points, feature):
    if kind == "V" and {"FR1Begin", "VEnd"} <= points.keys():
        coding, stop = points["FR1Begin"], points["VEnd"]
        if feature.startswith("VRegion"):
            return [(coding, stop)]
        if feature.startswith("VTranscript"):
            first = points.get("L1Begin", coding) if "Without5UTR" in feature else points.get("UTR5Begin", coding)
            if "L1End" in points and "L2Begin" in points and first < points["L1End"] <= points["L2Begin"] < stop:
                return [(first, points["L1End"]), (points["L2Begin"], stop)]
            return [(coding, stop)]
        if feature.startswith("VGene"):
            return [(points.get("UTR5Begin", points.get("L1Begin", coding)), stop)]
        raise ValueError(f"Unsupported RepSeq.io variable feature {feature!r}")
    if kind == "D" and {"DBegin", "DEnd"} <= points.keys():
        return [(points["DBegin"], points["DEnd"])]
    if kind == "J" and {"JBegin", "FR4End"} <= points.keys():
        return [(points["JBegin"], points["FR4End"])]
    if kind == "C" and {"CBegin", "CExon1End"} <= points.keys():
        return [(points["CBegin"], points["CExon1End"])]
    return []


def _slice_fragments(fragments, start, stop, uri):
    cursor = start
    parts = []
    for lo, hi, bases in fragments:
        if hi <= cursor:
            continue
        if lo > cursor:
            break
        end = min(stop, hi)
        parts.append(bases[cursor - lo:end - lo])
        cursor = end
        if cursor == stop:
            return "".join(parts)
    raise ValueError(f"RepSeq.io sequence {uri!r} lacks bases for {start}:{stop}")


def _apply_allele_edits(bases, points, start_name, stop_name, edits):
    """Apply RepSeq.io edits in original VRegion or JRegion coordinates."""
    start, stop = points[start_name], points[stop_name]
    updated = []
    changes = []
    consumed = 0
    cursor = 0
    for edit in _ALLELE_EDITS.finditer(edits):
        if edit.start() != consumed:
            break
        consumed = edit.end()
        before, substitution, after, insertion, inserted, deleted, deletion = edit.groups()
        position = start + int(substitution or insertion or deletion)
        old = before or deleted
        if not cursor <= position <= stop or old and (position == stop or bases[position] != old):
            raise ValueError(f"RepSeq.io allele edit {edit[0]!r} does not match its reference region")
        updated.extend((bases[cursor:position], after or inserted or ""))
        cursor = position + bool(old)
        if insertion is not None or deletion is not None:
            changes.append((position, 1 if insertion is not None else -1))
    if consumed != len(edits):
        raise ValueError(f"Invalid RepSeq.io allele edits {edits!r}")
    updated.append(bases[cursor:])
    points = {name: position + sum(delta for site, delta in changes if site < position or site == stop == position)
              for name, position in points.items()}
    return "".join(updated), points


def _gene_segment(gene, fragments, variable_feature):
    kind = gene["geneType"]
    allele = gene.get("alleleInfo")
    anchors = gene["anchorPoints"] if allele is None else allele["originalAnchorPoints"]
    points = {name: coordinate for name, coordinate in anchors.items()
              if isinstance(coordinate, int) and coordinate >= 0}
    for expected, alternate in _POINT_ALIASES:
        if expected not in points and alternate in points:
            points[expected] = points[alternate]
    start_name, stop_name = _REGION_POINTS[kind]
    if start_name not in points or stop_name not in points:
        return None
    reverse = points[start_name] > points[stop_name]
    if reverse:
        points = {name: -coordinate for name, coordinate in points.items()}
    ranges = [(start, stop) for start, stop in _feature_ranges(kind, points, variable_feature) if start < stop]
    if not ranges:
        return None
    sequence = []
    projected = {}
    offset = 0
    for start, stop in ranges:
        if reverse:
            part = _slice_fragments(fragments, -stop, -start, gene["baseSequence"])
            sequence.append(part.translate(COMPLEMENT)[::-1])
        else:
            sequence.append(_slice_fragments(fragments, start, stop, gene["baseSequence"]))
        projected.update((name, offset + coordinate - start)
                         for name, coordinate in points.items() if start <= coordinate <= stop)
        offset += stop - start
    bases = "".join(base if base in "ACGT" else "N" for part in sequence for base in part)
    if allele is not None and (edits := allele["mutations"]):
        if kind not in {"V", "J"}:
            raise ValueError(f"RepSeq.io allele edits are unsupported for {kind} segments")
        bases, projected = _apply_allele_edits(bases, projected, start_name, stop_name, edits)
    if kind == "D":
        # DRegionWithP uses the full reverse-complemented D region on both sides.
        left = right = bases.translate(COMPLEMENT)[::-1]
    else:
        left = bases[:20].translate(COMPLEMENT)[::-1] if kind == "J" else ""
        right = ""
        if kind == "V" and variable_feature.endswith("WithP"):
            right = bases[-20:].translate(COMPLEMENT)[::-1]
    projected = {name: position + len(left) for name, position in projected.items()}
    if kind == "V":
        anchor = projected.get("CDR3Begin")
    elif kind == "J":
        end = projected.get("FR4Begin", projected.get("CDR3End"))
        anchor = end - 3 if end is not None else None
    else:
        anchor = None
    if kind in {"V", "J"} and (anchor is None or not len(left) <= anchor <= len(left) + len(bases) - 3):
        return None
    return left + bases + right, anchor, tuple(projected.items())


def _read_library(path):
    if path.suffix == ".jar":
        with ZipFile(path) as archive:
            members = [name for name in archive.namelist() if "libraries" in PurePosixPath(name).parts[:-1]
                       and name.endswith((".json", ".json.gz"))]
            defaults = [name for name in members if PurePosixPath(name).name.lower().startswith(("repseqio", "default"))]
            chosen = defaults or members
            if "libraries/default.alias" in archive.namelist():
                alias = archive.read("libraries/default.alias").decode("utf-8").strip()
                chosen = [name for name in members if PurePosixPath(name).name in {f"{alias}.json", f"{alias}.json.gz"}]
            if len(chosen) != 1:
                raise ValueError(f"Specify the desired compiled RepSeq.io JSON from {path}")
            with archive.open(chosen[0]) as data:
                if chosen[0].endswith(".gz"):
                    with GzipFile(fileobj=data) as stream:
                        return json.load(stream)
                return json.load(data)
    opener = open_gzip if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as stream:
        return json.load(stream)


def _gene_chains(gene):
    chains = {chain for entry in gene["chains"] for chain in entry.split(",")}
    if "TRAD" in chains:
        chains.remove("TRAD")
        if gene["geneType"] == "V":
            chains.update(("TRA", "TRD"))
        elif gene["name"].startswith(("TRA", "TRD")):
            chains.add(gene["name"][:3])
    return sorted(chains)


def load_repseqio(path: Path, variable_feature: str, *, align_constant: bool):
    """Read human loci from compiled JSON, linked local FASTA, or a MiXCR archive."""
    root = _read_library(path)
    libraries = root if isinstance(root, list) else [root]
    human = [library for library in libraries if library.get("taxonId") == 9606]
    if not human:
        raise ValueError(f"No human RepSeq.io library in {path}")
    shared = [library for library in libraries if "taxonId" not in library]
    fragments = _sequence_fragments(shared + human)
    fasta_cache = {}
    for library in human:
        for gene in library["genes"]:
            # The default alignment library uses the reference allele for each gene.
            if gene.get("type") == "alternative":
                continue
            if gene["geneType"] == "C" and not align_constant:
                continue
            sequence = sorted(_base_fragments(gene["baseSequence"], fragments, fasta_cache, path))
            if parsed := _gene_segment(gene, sequence, variable_feature):
                for chain in _gene_chains(gene):
                    yield Segment(gene["name"], chain, gene["geneType"], *parsed)
