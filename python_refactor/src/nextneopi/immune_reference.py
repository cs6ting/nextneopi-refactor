"""Read human MiXCR references from their RepSeq.io library."""

from collections import defaultdict
from dataclasses import dataclass, field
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
    # A TRAV/DV gene retains both loci even when only one is indexed.
    declared_chains: frozenset[str] = field(default=frozenset(), compare=False)

    @property
    def chains(self):
        return self.declared_chains or frozenset((self.chain,))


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
            first = points.get("L1Begin" if "Without5UTR" in feature else "UTR5Begin")
            if (first is not None and "L1End" in points and "L2Begin" in points
                    and first < points["L1End"] <= points["L2Begin"] < stop):
                return [(first, points["L1End"]), (points["L2Begin"], stop)]
            return []
        if feature.startswith("VGene"):
            return [(points["UTR5Begin"], stop)] if "UTR5Begin" in points else []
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


def _gene_points(gene):
    allele = gene.get("alleleInfo")
    anchors = gene["anchorPoints"] if allele is None else allele["originalAnchorPoints"]
    points = {name: coordinate for name, coordinate in anchors.items()
              if isinstance(coordinate, int) and coordinate >= 0}
    for expected, alternate in _POINT_ALIASES:
        if expected not in points and alternate in points:
            points[expected] = points[alternate]
    return points


def _variable_feature(genes, requested, report=None):
    # CommandAlign.alignerParameters decides once for all selected primary V
    # genes. A missing leader on one gene does not justify shortening that gene.
    total = missing = recoverable = 0
    for gene in genes:
        if gene["geneType"] != "V":
            continue
        total += 1
        points = _gene_points(gene)
        if points.get("FR1Begin", 0) > points.get("VEnd", 0):
            points = {key: -value for key, value in points.items()}
        if not _feature_ranges("V", points, requested):
            missing += 1
            recoverable += bool(_feature_ranges("V", points, "VRegion"))
    if report is not None:
        report.update(v_genes=total, missing_requested_v_feature=missing, recoverable_v_region=recoverable)
    if not requested.startswith("VRegion") and missing * 10 > total * 9 and recoverable * 5 > missing * 4:
        return "VRegionWithP" if requested.endswith("WithP") else "VRegion"
    return requested


def _gene_segment(gene, fragments, variable_feature, *, diversity_feature="DRegionWithP", joining_feature="JRegionWithP"):
    kind = gene["geneType"]
    allele = gene.get("alleleInfo")
    points = _gene_points(gene)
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
    if kind == "D" and diversity_feature == "DRegionWithP":
        # DRegionWithP uses the full reverse-complemented D region on both sides.
        left = right = bases.translate(COMPLEMENT)[::-1]
    else:
        left = bases[:20].translate(COMPLEMENT)[::-1] if kind == "J" and joining_feature == "JRegionWithP" else ""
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


def _read_library(path, library_name="default"):
    if path.suffix == ".jar":
        with ZipFile(path) as archive:
            members = [name for name in archive.namelist() if name.endswith((".json", ".json.gz"))
                       and "libraries" in PurePosixPath(name).parts[:-1]]
            # Resolve a requested alias or exact name before falling back to
            # the single bundled default in archives without a default.alias.
            alias = f"libraries/{library_name}.alias"
            target = library_name
            if alias in archive.namelist():
                target = archive.read(alias).decode("utf-8").strip()
                target = re.sub(r"\.json(?:\.gz)?$", "", target)
            chosen = [name for name in members if PurePosixPath(name).name in {f"{target}.json", f"{target}.json.gz"}]
            if not chosen and library_name == "default" and alias not in archive.namelist():
                defaults = [name for name in members if PurePosixPath(name).name.lower().startswith(("repseqio", "default"))]
                chosen = defaults or members
            if len(chosen) != 1:
                raise ValueError(f"Specify the desired compiled RepSeq.io JSON for {library_name!r} from {path}")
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


def load_repseqio(path: Path, variable_feature: str, *, align_constant: bool, chains=None,
                  library_name="default", diversity_feature="DRegionWithP", joining_feature="JRegionWithP", report=None):
    """Read human loci from compiled JSON, linked local FASTA, or a MiXCR archive."""
    root = _read_library(path, library_name)
    libraries = root if isinstance(root, list) else [root]
    human = [library for library in libraries if library.get("taxonId") == 9606]
    if not human:
        raise ValueError(f"No human RepSeq.io library in {path}")
    shared = [library for library in libraries if "taxonId" not in library]
    fragments = _sequence_fragments(shared + human)
    fasta_cache = {}
    genes = [gene for library in human for gene in library["genes"]
             if gene.get("type") != "alternative"
             and (gene["geneType"] != "C" or align_constant)
             and (chains is None or not chains.isdisjoint(_gene_chains(gene)))]
    if report is not None:
        report.update(source="archive" if path.suffix == ".jar" else "repseqio",
                      taxon_id=9606, requested_v_feature=variable_feature, selected_genes=len(genes),
                      missing_feature_or_anchor=0, wildcard_genes=0,
                      excluded_by_function={"functional": 0, "nonfunctional": 0, "unspecified": 0})
    variable_feature = _variable_feature(genes, variable_feature, report)
    if report is not None:
        report["effective_v_feature"] = variable_feature
        report["features"] = {"V": variable_feature, "D": diversity_feature, "J": joining_feature}
        if align_constant:
            report["features"]["C"] = "CExon1"
    for gene in genes:
        sequence = sorted(_base_fragments(gene["baseSequence"], fragments, fasta_cache, path))
        parsed = _gene_segment(gene, sequence, variable_feature, diversity_feature=diversity_feature,
                               joining_feature=joining_feature)
        # CommandAlign counts exclusions per gene, before expanding TRAD loci.
        # Leave function unspecified when absent in the source annotation.
        if report is not None and (not parsed or "N" in parsed[0]):
            report["wildcard_genes" if parsed else "missing_feature_or_anchor"] += 1
            functional = gene.get("isFunctional")
            category = "functional" if functional is True else "nonfunctional" if functional is False else "unspecified"
            report["excluded_by_function"][category] += 1
        if parsed:
            loci = _gene_chains(gene)
            for chain in loci:
                if chains is None or chain in chains:
                    yield Segment(gene["name"], chain, gene["geneType"], *parsed, declared_chains=frozenset(loci))
