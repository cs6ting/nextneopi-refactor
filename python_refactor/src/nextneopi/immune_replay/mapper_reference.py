"""Construct an isolated RNA mapper from unambiguous primary transcript features.

An alignable transcript does not require a usable CDR3 point. Keep its actual
points when available, including an annotated CDR3 start at the end of the
unextended sequence. Only the mapper gains these references.
"""

from collections import defaultdict
from pathlib import Path

from nextneopi import immune_reference as ref
from nextneopi.immune_seeded_alignment import SeededDnaJunctionValidator


def transcript(gene, fragments):
    """Join the two expressed ranges and append the V palindrome."""
    parsed = ref._gene_segment(gene, fragments, "VTranscriptWithP")
    if parsed is not None:
        return parsed if set(parsed[0]) <= set("ACGT") else None

    # The usual parser also requires FR1 and a full conserved codon. Only
    # the transcript boundaries are required to enter the seed index.
    points = ref._gene_points(gene)
    keys = ("UTR5Begin", "L1End", "L2Begin", "VEnd")
    if not points.keys() >= set(keys):
        return None
    reverse = points[keys[0]] > points[keys[-1]]
    if reverse:
        points = {k: -v for k, v in points.items()}
    a, b, c, d = (points[k] for k in keys)
    if not a < b <= c < d:
        return None
    projected = {}
    parts = []
    offset = 0
    for first, last in ((a, b), (c, d)):
        low, high = (-last, -first) if reverse else (first, last)
        text = ref._slice_fragments(fragments, low, high, gene["baseSequence"])
        if reverse:
            text = text.translate(ref.COMPLEMENT)[::-1]
        parts.append(text)
        for name, pos in points.items():
            if first <= pos <= last:
                projected[name] = offset + pos - first
        offset += last - first
    sequence = "".join(parts)
    allele = gene.get("alleleInfo")
    if allele and allele.get("mutations"):
        sequence, projected = ref._apply_allele_edits(
            sequence, projected, "FR1Begin", "VEnd", allele["mutations"]
        )
    if set(sequence) - set("ACGT"):
        return None
    suffix = sequence[-20:].translate(ref.COMPLEMENT)[::-1]
    return sequence + suffix, projected.get("CDR3Begin"), tuple(projected.items())


def primary_variables(preset, archive, *, taxon=9606):
    """Read the requested taxon's VTranscriptWithP features without a codon gate."""
    if preset.variable_feature != "VTranscriptWithP":
        raise ValueError("Expected VTranscriptWithP")
    path = Path(archive)
    raw = ref._read_library(path, preset.library_name)
    libraries = raw if isinstance(raw, list) else [raw]
    shared = [entry for entry in libraries if "taxonId" not in entry]
    selected = [entry for entry in libraries if entry.get("taxonId") == taxon]
    if not selected:
        raise ValueError("Requested taxon unavailable")
    fragments = ref._sequence_fragments(shared + selected)
    fasta_cache = {}
    for lib in selected:
        for gene in lib["genes"]:
            if (
                gene["geneType"] != "V"
                or gene.get("type", "primary") != "primary"
                or gene.get("isAlias", False)
            ):
                continue
            parts = sorted(
                ref._base_fragments(gene["baseSequence"], fragments, fasta_cache, path)
            )
            parsed = transcript(gene, parts)
            if parsed is None:
                continue
            loci = frozenset(ref._gene_chains(gene))
            for ch in sorted(loci):
                yield ref.Segment(gene["name"], ch, "V", *parsed, declared_chains=loci)


def build(old, preset, archive, *, taxon=9606):
    """Return a new mapper. Preserve existing segments and the full J index."""
    existing = {(s.chain, s.name): s for s in old.segments["V"]}
    loaded = {
        (s.chain, s.name): s for s in primary_variables(preset, archive, taxon=taxon)
    }
    if not existing.keys() <= loaded.keys():
        raise ValueError("A pre-existing V gene is absent from the requested library")
    for key, seg in existing.items():
        if (seg.sequence, seg.anchor) != (loaded[key].sequence, loaded[key].anchor):
            raise ValueError("Incompatible V reference or anchor")
    loaded.update(existing)
    return SeededDnaJunctionValidator([*loaded.values(), *old.segments["J"]])


def install(survey, preset, archive=None, *, taxon=9606):
    """Call once in a new worker parent, after normal initialization and before fork."""
    source = survey.pan.reference if archive is None else archive
    mapper = build(survey.val, preset, source, taxon=taxon)
    scope = defaultdict(set)
    fr3 = {}
    for n, seg in enumerate(mapper.segments["V"]):
        scope[seg.chain].add(n)
        fr3[seg] = dict(seg.points).get("FR3Begin", -1)
    survey.val, survey.fr3, survey.vscope = mapper, fr3, scope
    return mapper
