"""Assign RNA fragments to genes by exon overlap and normalize counts to TPM."""

import argparse
from collections import defaultdict
from collections.abc import Iterable, Iterator
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from gzip import open as gzip_open
from hashlib import blake2b
from itertools import groupby
from multiprocessing import get_context
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np
from pysam import AlignmentFile, AlignedSegment, sort


_GENE_NAME = re.compile(r'(?:^|;)\s*gene_name\s+"([^"]+)"')
_BIN_SHIFT = 10


@dataclass(slots=True)
class GeneAnnotation:
    names: list[str]
    lengths: np.ndarray
    bins: dict[tuple[str, int], list[tuple[int, int, int]]]

    @classmethod
    def load(cls, gtf: Path) -> "GeneAnnotation":
        exons = defaultdict(list)
        genes = {}
        reader = gzip_open if gtf.suffix == ".gz" else open
        with reader(gtf, "rt", encoding="utf-8") as stream:
            for number, line in enumerate(stream, 1):
                if line.startswith("#") or not line.strip():
                    continue
                chrom, _, kind, start, stop, _, strand, _, attributes = line.split("\t", 8)
                if kind != "exon" or (key := attributes.find("gene_name")) < 0:
                    continue
                upstream = attributes.rfind(";", 0, key)
                name = _GENE_NAME.search(attributes, max(0, upstream))
                if name is None:
                    continue
                if not 1 <= int(start) <= int(stop):
                    raise ValueError(f"{gtf}:{number}: invalid exon boundaries")
                gene = genes.setdefault(name[1], len(genes))
                # Opposite-strand exons contribute separately to the length of a gene name.
                exons[gene, chrom, strand].append((int(start) - 1, int(stop)))
        lengths = np.zeros(len(genes), dtype=np.int64)
        bins = defaultdict(list)
        for (gene, chrom, _), intervals in exons.items():
            for start, stop in _union(intervals):
                lengths[gene] += stop - start
                for slot in range(start >> _BIN_SHIFT, ((stop - 1) >> _BIN_SHIFT) + 1):
                    bins[chrom, slot].append((start, stop, gene))
        return cls(list(genes), lengths, bins)

    def hits(self, read: AlignedSegment) -> set[int]:
        chrom = read.reference_name
        assigned = set()
        for start, end in read.get_blocks():
            for slot in range(start >> _BIN_SHIFT, ((end - 1) >> _BIN_SHIFT) + 1):
                for left, right, gene in self.bins.get((chrom, slot), ()):
                    if left < end and right > start:
                        assigned.add(gene)
        return assigned


def _union(intervals: list[tuple[int, int]]) -> Iterator[tuple[int, int]]:
    intervals.sort()
    left, right = intervals[0]
    for start, stop in intervals[1:]:
        if start <= right:
            right = max(right, stop)
        else:
            yield left, right
            left, right = start, stop
    yield left, right


def _fragment_genes(reads: Iterable[AlignedSegment], annotation: GeneAnnotation) -> set[int]:
    first, second = set(), set()
    for read in reads:
        if read.is_unmapped or (read.has_tag("NH") and read.get_tag("NH") > 1):
            continue
        (second if read.is_read2 else first).update(annotation.hits(read))
    return (first & second) or (first | second)


def count_expression(bam: Path, annotation: GeneAnnotation, *, paired: bool) -> np.ndarray:
    counts = np.zeros(len(annotation.names), dtype=np.int64)
    with AlignmentFile(str(bam), "rb") as source:
        available = source.fetch(until_eof=True)
        fragments = (group for _, group in groupby(available, lambda read: read.query_name)) if paired else ((read,) for read in available)
        for reads in fragments:
            genes = _fragment_genes(reads, annotation)
            if len(genes) == 1:
                counts[genes.pop()] += 1
    return counts


def _name_fingerprints(names):
    # Spawned workers have independent Python hash seeds. Only use these
    # compact, stable IDs to reject the shortcut, never to merge two names.
    return np.fromiter((int.from_bytes(blake2b(name.encode(), digest_size=8).digest(), "little")
                        for name in names), dtype=np.uint64, count=len(names))


def _coordinate_counts(bam: Path, contig: str, bins, gene_count: int):
    index = GeneAnnotation([], np.empty(0), bins)
    counts = np.zeros(gene_count, dtype=np.int64)
    local, crossing = {}, {}
    with AlignmentFile(str(bam), "rb") as source:
        for read in source.fetch(contig):
            if read.is_unmapped or (read.has_tag("NH") and read.get_tag("NH") > 1):
                continue
            if (not read.query_name or read.is_secondary or read.is_supplementary or not read.is_paired
                    or (read.next_reference_id == -1 and not read.mate_is_unmapped)):
                return None
            genes = index.hits(read)
            if not genes:
                continue
            other_contig = read.next_reference_id not in (-1, read.reference_id)
            fragments = crossing if other_contig else local
            ends = fragments.get(read.query_name)
            if ends is None:
                ends = fragments[read.query_name] = (set(), set())
            ends[read.is_read2].update(genes)
    for first, second in local.values():
        genes = (first & second) or (first | second)
        if len(genes) == 1:
            counts[genes.pop()] += 1
    return counts, crossing, _name_fingerprints(local)


def _star_expression_header(header):
    programs = header.get("PG", ())
    if any(program.get("PN") == "STAR" for program in programs):
        return True
    return ("nextneopi.star_alignment.write_exact_star_pairs profile=expression" in header.get("CO", ())
            and any(program.get("ID") == "nextneopi-star" and program.get("PN") == "nextneopi-workflow"
                    for program in programs))


def _parallel_star_counts(bam: Path, annotation: GeneAnnotation, threads: int) -> np.ndarray | None:
    with AlignmentFile(str(bam), "rb") as source:
        header = source.header.to_dict()
        if (not source.has_index() or header.get("HD", {}).get("SO") != "coordinate"
                or not _star_expression_header(header)):
            return None
        contigs = sorted(source.get_index_statistics(), key=lambda item: item.mapped, reverse=True)
    by_contig = defaultdict(dict)
    for key, intervals in annotation.bins.items():
        by_contig[key[0]][key] = intervals
    work = [(item.contig, by_contig[item.contig]) for item in contigs if item.mapped]
    counts = np.zeros(len(annotation.names), dtype=np.int64)
    if not work:
        return counts
    crossing = {}
    groups = []
    with ProcessPoolExecutor(max_workers=min(threads, len(work)), mp_context=get_context("spawn")) as pool:
        batches = [pool.submit(_coordinate_counts, bam, contig, bins, len(counts)) for contig, bins in work]
        for batch in batches:
            partial = batch.result()
            if partial is None:
                return None
            local, fragments, names = partial
            if len(names):
                groups.append(names)
            counts += local
            for name, (first, second) in fragments.items():
                ends = crossing.get(name)
                if ends is None:
                    crossing[name] = first, second
                else:
                    ends[0].update(first)
                    ends[1].update(second)
    # Each local name may contribute on only one contig, and may not also
    # be a crossing fragment. Repeated names or a hash collision fall back
    # to the full query-name sort. Include ambiguous local hits in this check.
    if crossing:
        groups.append(_name_fingerprints(crossing))
    if len(groups) > 1:
        identifiers = np.concatenate(groups)
        identifiers.sort()
        if np.any(identifiers[1:] == identifiers[:-1]):
            return None
    for first, second in crossing.values():
        genes = (first & second) or (first | second)
        if len(genes) == 1:
            counts[genes.pop()] += 1
    return counts


def write_tpm(genes: list[str], lengths: np.ndarray, counts: np.ndarray, output: Path) -> None:
    rates = np.divide(counts, lengths, dtype=np.float64)
    total = float(np.sum(rates, dtype=np.longdouble))
    TPM = rates / total * 1e6 if total else np.full(len(rates), np.nan)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as stream:
        stream.write("Geneid\tRaw_Counts\tTPM\n")
        stream.writelines(f"{gene}\t{count}\t{value:.15g}\n" if np.isfinite(value) else f"{gene}\t{count}\tNA\n"
                          for gene, count, value in zip(genes, counts, TPM, strict=True))


def write_gene_expression(bam: Path, gtf: Path, output: Path, *, paired: bool, threads: int,
                          name_sorted: bool = False, count_table: Path | None = None,
                          coordinate_parallel: bool = False) -> None:
    annotation = GeneAnnotation.load(gtf)
    output.parent.mkdir(parents=True, exist_ok=True)
    counts = _parallel_star_counts(bam, annotation, threads) if paired and coordinate_parallel and threads > 1 else None
    if counts is None and paired and not name_sorted:
        with TemporaryDirectory(prefix="rna-fragments-", dir=output.parent) as temporary:
            grouped = Path(temporary) / "queryname.bam"
            sort("-n", "-@", str(threads), "-m", "512M", "-l", "1", "-o", str(grouped), str(bam))
            counts = count_expression(grouped, annotation, paired=True)
    elif counts is None:
        counts = count_expression(bam, annotation, paired=paired)
    if count_table is not None:
        with count_table.open("w", encoding="utf-8") as stream:
            stream.write("Geneid\tLength\tCounts\n")
            stream.writelines(f"{name}\t{length}\t{count}\n"
                              for name, length, count in zip(annotation.names, annotation.lengths, counts, strict=True))
    write_tpm(annotation.names, annotation.lengths, counts, output)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam", type=Path)
    parser.add_argument("gtf", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--counts", type=Path)
    parser.add_argument("--paired", action="store_true")
    parser.add_argument("--name-sorted", action="store_true")
    parser.add_argument("--coordinate-parallel", action="store_true")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    write_gene_expression(args.bam, args.gtf, args.output, paired=args.paired, threads=args.threads,
                          name_sorted=args.name_sorted, count_table=args.counts,
                          coordinate_parallel=args.coordinate_parallel)


if __name__ == "__main__":
    main()
