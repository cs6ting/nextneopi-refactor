"""Optional Arriba tag and retained-domain columns, in transcript order."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from ctypes import c_float
import gzip
import re
from urllib.parse import unquote_to_bytes


def _chrom(name):
    name = name.removeprefix("chr")
    return "MT" if name == "M" else name


def _gene_id(value):
    return value.rsplit(".", 1)[0] if value.startswith("ENS") else value


def _rows(path, size):
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    with opener(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            fields = line.rstrip("\r\n").split("\t")
            if not line.startswith("#") and len(fields) >= size and fields[size - 1]:
                yield fields[:size]


def _tag_rule(text, names, contigs):
    if text in names:
        return names[text]
    match = re.fullmatch(r"([+-]?)(.+):(\d+)(?:-(\d+))?", text)
    if not match:
        return None
    strand, chrom, start, end = match.groups()
    chrom = _chrom(chrom)
    if chrom.endswith("*") and len(chrom) > 1:
        prefix = chrom[:-1]
        at = bisect_left(contigs, prefix)
        if at == len(contigs) or not contigs[at].startswith(prefix):
            return None
        chrom = contigs[at]
    return strand, chrom, int(start) - 1, int(end or start) - 1


def _tag_matches(rule, point, gene, label, transcripts, split, gap):
    if len(rule) in (2, 3):
        return rule == gene
    strand, chrom, lo, hi = rule
    predicted = label.split("/")[-1]
    if chrom != _chrom(point.chrom) or strand and predicted in {"+", "-"} and strand != predicted:
        return False
    if lo == hi:
        delta = lo - point.position if point.direction == "downstream" else point.position - lo
        return delta == 0 or (not split and 0 <= delta <= gap)
    bounds = [tx.bounds for tx in transcripts if _chrom(tx.chrom) == chrom]
    if not bounds:
        return False
    start, end = min(a for a, _ in bounds), max(b for _, b in bounds) - 1
    if lo <= start and end <= hi:
        return True
    # overlapping_fraction counts the inclusive denominator only.
    return c_float((min(end, hi) - max(start, lo)) / (end - start + 1)).value > 0.5


def _load_tags(path, names, contigs):
    result = defaultdict(list)
    for left, right, value in _rows(path, 3):
        a, b = (_tag_rule(text, names, contigs) for text in (left, right))
        if a is None or b is None:
            continue
        clean = re.sub(rb"[^!-~]|,", b"_", value.encode()).decode()
        result[a if len(a) in (2, 3) else a[1]].append((a, b, clean))
    return result


def _load_domains(path, names, contigs, by_gene):
    ids = {_gene_id(gene[0]): gene for gene in by_gene}
    result, boundaries = defaultdict(list), defaultdict(set)
    for chrom, _, _, start, end, _, strand, _, attrs in _rows(path, 9):
        chrom = _chrom(chrom)
        if not strand or chrom not in contigs:
            continue
        try:
            lo, hi = int(start) - 1, int(end) - 1
            values = {}
            for key in ("gene_id", "gene_name", "Name"):
                _, marker, tail = attrs.partition(key + "=")
                if marker:
                    values[key] = tail.partition(";")[0]
            gene = ids.get(_gene_id(values["gene_id"]), names.get(values["gene_name"]))
            name = re.sub(rb"[^!-~]|[,|]", b"_", unquote_to_bytes(values["Name"])).decode()
        except (KeyError, ValueError):
            continue
        if gene is None or hi < lo:
            continue
        result[chrom, gene].append((lo, hi, name))
        boundaries[chrom].update((lo - 1, hi))
    if not result:
        raise ValueError("failed to parse GFF3 file")
    return result, {chrom: sorted(edges) for chrom, edges in boundaries.items()}


def _retained_domains(point, gene, label, transcripts, index, boundaries):
    if label not in {"+/+", "-/-"} or not any(tx.cds for tx in transcripts):
        return ""
    chrom = _chrom(point.chrom)
    records = index.get((chrom, gene))
    if not records:
        return ""
    lo = min(tx.bounds[0] for tx in transcripts)
    hi = max(tx.bounds[1] for tx in transcripts) - 1
    totals = defaultdict(lambda: [0, 0])
    for start, end, name in records:
        # The C++ annotation index visits a feature once per intersecting index interval.
        edges = boundaries[chrom]
        copies = bisect_right(edges, min(end, hi)) - bisect_left(edges, max(start, lo))
        if copies <= 0:
            continue
        if point.direction == "upstream":
            retained = end - max(start, point.position) + 1
        else:
            retained = min(end, point.position) - start + 1
        totals[name][0] += copies * (end - start + 1)
        totals[name][1] += copies * max(retained, 0)
    return ",".join(f"{name}({kept * 100 // length}%)" for name, (length, kept) in sorted(totals.items()) if kept)


class OptionalFusionAnnotations:
    def __init__(self, tags, protein_domains, by_gene, references):
        self.by_gene = by_gene
        names = {gene[1]: gene for gene, models in by_gene.items() if models}
        contigs = {_chrom(chrom) for chrom in references}
        self.tags = _load_tags(tags, names, sorted(contigs)) if tags else {}
        self.domains = _load_domains(protein_domains, names, contigs, by_gene) if protein_domains else None

    def columns(self, points, genes, labels, split, gap):
        sides = [(point, gene, label, self.by_gene.get(gene, ()))
                 for point, gene, label in zip(points, genes, labels, strict=True)]
        matches = {tag for key in (genes[0], _chrom(points[0].chrom))
                   for left, right, tag in self.tags.get(key, ())
                   if _tag_matches(left, *sides[0], split, gap) and _tag_matches(right, *sides[1], split, gap)}
        domains = "."
        if self.domains:
            retained = [_retained_domains(*side, *self.domains) for side in sides]
            if any(retained):
                domains = "|".join(retained)
        return ",".join(sorted(matches)) or ".", domains
