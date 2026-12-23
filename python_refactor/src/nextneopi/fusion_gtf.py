"""Arriba GTF reader for the fusion caller, isolated from consequence annotation."""
from collections import defaultdict
from functools import cached_property
from gzip import open as gzip_open
from operator import itemgetter
from pathlib import Path

from .transcript_consequences import TranscriptModel


class FusionTranscript(TranscriptModel):
    @cached_property
    def bounds(self):
        # An exon nested inside another one can sort before its container.
        return min(self.exons)[0], max(self.exons, key=itemgetter(1))[1]


DEFAULT_FEATURES = ("gene_name=gene_name|gene_id gene_id=gene_id transcript_id=transcript_id "
                    "feature_exon=exon feature_CDS=CDS")
_FIELDS = ("gene_name", "gene_id", "transcript_id", "feature_exon", "feature_CDS")
_MAX_SPAN = 3_000_000
_EXCLUDED = frozenset({
    ("ENST00000507166", "4", "+"), ("ENST00000467125", "6", "-"),
    ("ENST00000404796", "9", "+"), ("ENST00000577563", "9", "+"),
    ("ENST00000580900", "9", "+"), ("ENSMUST00000124096", "7", "-"),
})


def parse_gtf_features(spec):
    choices = {key: [] for key in _FIELDS}
    for pair in spec.replace(",", " ").split():
        key, _, value = pair.partition("=")
        if not key:
            continue
        if key not in choices or not value:
            raise ValueError(f"Invalid Arriba GTF feature mapping {pair!r}")
        choices[key].extend(item for item in value.partition("=")[0].split("|") if item)
    if not all(choices.values()):
        raise ValueError("Arriba GTF feature mapping requires " + ", ".join(_FIELDS))
    return choices


def _attribute(raw, keys):
    for key in keys:
        start = raw.find(key + ' "')
        if start >= 0:
            start += len(key) + 2
            end = raw.find('"', start)
            return None if end == -1 else raw[start:end]
    return None


def _short(identifier):
    return identifier.rsplit(".", 1)[0] if identifier.startswith("ENS") else identifier


def _contig(name):
    name = name.removeprefix("chr")
    return "MT" if name == "M" else name


def transcript_models(gtf, *, features=None, lengths=None):
    """Group genes by short ID, contig and strand, but attach CDS by full ID."""
    fields = parse_gtf_features(DEFAULT_FEATURES if features is None else features)
    lengths = lengths or {}
    contigs = {_contig(name): name for name in lengths}
    models, genes, spans = {}, {}, {}
    bad_genes = set()
    coding = defaultdict(list)
    transcripts = {}
    # Adjacent exons/CDS often belong to the same transcript. Reuse the
    # parsed identity only when both leading GTF attributes, reference and
    # strand match exactly. Nonstandard mappings keep the general parser.
    standard = features is None or features == DEFAULT_FEATURES
    prefix = None
    opener = gzip_open if Path(gtf).suffix in {".gz", ".bgz"} else open
    with opener(gtf, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            parts = line.split("\t", 8)
            if len(parts) != 9:
                continue
            chrom, _, feature, first, last, _, strand, phase, raw = parts
            exon = feature in fields["feature_exon"]
            if not chrom or not strand or not exon and feature not in fields["feature_CDS"]:
                continue
            try:
                lo, hi = int(first) - 1, int(last)
            except ValueError:
                continue
            if lo < 0 or hi <= lo:
                continue
            strand = "+" if strand.startswith("+") else "-"
            same = (prefix is not None and chrom == prior_chrom and strand == prior_strand
                    and raw.startswith(prefix))
            if not same:
                identifier = _attribute(raw, fields["gene_id"])
                name = _attribute(raw, fields["transcript_id"])
                symbol = _attribute(raw, fields["gene_name"])
                if identifier is None or name is None or symbol is None:
                    prefix = None
                    continue
                prior_chrom, prior_strand = chrom, strand
                contig = _contig(chrom)
                reference = contigs.setdefault(contig, chrom)
                full = name, contig, strand
                prefix = None
                if standard:
                    # Include the validated gene symbol in the prefix.
                    # Any reordered, missing or malformed attribute falls
                    # back to the ordinary name/ID parser for that line.
                    symbol_start = raw.find('gene_name "')
                    identity = f'gene_id "{identifier}"; transcript_id "{name}"'
                    if symbol_start >= len(identity) and raw.startswith(identity):
                        prefix = raw[:symbol_start + len('gene_name "') + len(symbol) + 1]
                model = None
            if not exon:
                coding[full].append((lo, hi, int(phase) if phase in {"0", "1", "2"} else 0))
                continue
            # Arriba shares the transcript record (name and extreme exons)
            # by short ID, but links exons and attaches CDS by full ID.
            # Gene membership belongs to the exon, not the transcript.
            if model is None:
                gene = _short(identifier), contig, strand
                short = _short(name), contig, strand
                record = transcripts.setdefault(short, [name, lo, hi])
                key = full, gene
                meta = genes.setdefault(gene, {"gene_id": identifier, "gene_name": symbol})
                model = models.get(key)
                if model is None:
                    models[key] = model = FusionTranscript(reference, strand, record[0], meta)
                span = spans.setdefault(gene, [lo, hi])
                reference_length = lengths.get(reference)
            if lo < record[1]:
                record[1] = lo
            if hi > record[2]:
                record[2] = hi
            model.exons.append((lo, hi))
            if lo < span[0]:
                span[0] = lo
            if hi > span[1]:
                span[1] = hi
            if span[1] - span[0] - 1 > _MAX_SPAN or reference_length is not None and hi > reference_length:
                bad_genes.add(gene)
    if not models:
        raise ValueError("Failed to parse exons from Arriba GTF, check the feature mapping")
    # Intersect CDS with every overlapping exon. A later CDS replaces the
    # interval of that exon. The order of CDS and exon rows is immaterial.
    retained = defaultdict(list)
    for (full, gene), model in models.items():
        name, contig, strand = full
        short = _short(name), contig, strand
        _, begin, end = transcripts[short]
        if gene in bad_genes or short in _EXCLUDED or end - begin - 1 > _MAX_SPAN:
            continue
        regions = coding.get(full)
        if regions:
            for start, stop in model.exons:
                for lo, hi, phase in reversed(regions):
                    if start < hi and stop > lo:
                        model.cds.append((max(start, lo), min(stop, hi), phase))
                        break
        # common.hpp orders annotations by end, then start.
        model.exons.sort(key=itemgetter(1, 0), reverse=model.reverse)
        model.cds.sort(reverse=model.reverse)
        retained[gene].append((short, full, model))
    # A name collision resolves to the last surviving gene in original
    # insertion order, even if its first transcript has been removed.
    result = {}
    for gene in genes:
        for short, full, model in retained.get(gene, ()):
            result[short if short not in result else (full, gene)] = model
    return result


def load_gene_set_order(path: Path, gtf: Path, reference: Path, count: int) -> dict[int, int]:
    """Load reference-only iteration ranks, keeping gene IDs unchanged for hashing."""
    from hashlib import file_digest, sha256
    import json

    record = json.loads(path.read_text(encoding="utf-8"))
    if record.get("format") != "arriba-gene-set-v1" or record.get("gene_count") != count:
        raise ValueError("Arriba gene set index does not match the annotation")
    for source, field in ((gtf, "gtf_sha256"), (reference, "fasta_sha256")):
        with source.open("rb") as stream:
            if file_digest(stream, "sha256").hexdigest() != record.get(field):
                raise ValueError(f"Arriba gene set index has the wrong {field}")
    ranks = {}
    checksum = sha256()
    for start, stop in record["ranges"]:
        if type(start) is not int or type(stop) is not int or not 0 <= start < stop <= count:
            raise ValueError("Invalid Arriba gene ordinal range")
        for index in range(start, stop):
            if index in ranks:
                raise ValueError("Duplicate Arriba gene ordinal")
            ranks[index] = len(ranks)
            checksum.update(f"{index}\n".encode("ascii"))
    if len(ranks) != count or checksum.hexdigest() != record.get("order_sha256"):
        raise ValueError("Incomplete or altered Arriba gene set index")
    return ranks
