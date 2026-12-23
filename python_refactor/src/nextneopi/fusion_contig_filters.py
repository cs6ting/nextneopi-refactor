"""Read-only contig quality filters for chimeric alignment reports."""

from collections import Counter, defaultdict
from math import ceil
from pathlib import Path

from pysam import AlignmentFile, FastaFile


def _normalized(contig):
    name = contig.removeprefix("chr")
    return "MT" if name == "M" else name


def contig_patterns(values: tuple[str, ...] | str | None) -> tuple[str, ...]:
    if isinstance(values, str):
        values = tuple(values.replace(",", " ").split())
    return tuple(_normalized(value) for value in values or ())


def contig_matches(contig: str, patterns: tuple[str, ...]) -> bool:
    name = _normalized(contig)
    for pattern in patterns:
        pattern = _normalized(pattern)
        if not pattern:
            continue
        pos = 0
        for segment in pattern.replace("*", " ").split():
            at = name.find(segment, pos)
            if at < 0 or (pos == 0 and not pattern.startswith("*") and at != 0):
                break
            pos = at + len(segment)
        else:
            # Arriba takes the first occurrence of every segment without
            # backtracking to try a different suffix.
            if pos == len(name) or pattern.endswith("*"):
                return True
    return False


def _kmers(sequence: str) -> set[str]:
    return {sequence[i:i + 12] for i in range(len(sequence) - 11) if "N" not in sequence[i:i + 12]}


def _top_groups(lengths, counts, reference, limit):
    ranked = sorted(lengths, key=lambda chrom: (counts[chrom] / lengths[chrom], chrom), reverse=True)
    seeds = []
    retained = set()
    with FastaFile(str(reference)) as fasta:
        for chrom in ranked:
            if not counts[chrom]:
                continue
            kmers = _kmers(fasta.fetch(chrom).upper())
            related = any(kmers and group and len(kmers & group) >= 0.1 * min(len(kmers), len(group))
                          for group in seeds)
            if not related and len(seeds) == limit:
                continue
            if not related:
                seeds.append(kmers)
            retained.add(chrom)
    return ranked, retained


def viral_contig_filters(bam: Path, reference: Path, patterns: tuple[str, ...], *, top: int = 5,
                         minimum_fraction: float = 0.05, host_annotation=None) -> tuple[set, set, set]:
    """Return designated contigs, expression-filtered contigs and focal-coverage contigs."""
    if not patterns:
        return set(), set(), set()
    if top <= 0 or not 0 <= minimum_fraction <= 1:
        raise ValueError("Arriba contig filters require a positive top count and a fraction between zero and one")
    window = 100
    counts = Counter()
    coverage = defaultdict(Counter)
    partners = defaultdict(dict)
    with AlignmentFile(str(bam), "rb") as source, FastaFile(str(reference)) as fasta:
        references = dict(zip(fasta.references, fasta.lengths, strict=True))
        lengths = {name: references[name] for name in source.references
                   if name in references and references[name] > 0 and contig_matches(name, patterns)}
        if not lengths:
            return set(), set(), set()
        for read in source.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or read.is_duplicate:
                continue
            chrom = read.reference_name
            if host_annotation is not None:
                alternate = []
                if read.has_tag("SA"):
                    alternate = [(fields[0], int(fields[1]) - 1) for entry in read.get_tag("SA").split(";")
                                 if (fields := entry.split(",")) and len(fields) == 6 and fields[1].isdigit()]
                if read.is_paired and not read.mate_is_unmapped and read.next_reference_id >= 0:
                    alternate.append((read.next_reference_name, read.next_reference_start))
                for name, position in alternate:
                    if chrom in lengths and name not in lengths:
                        partners[chrom].update(host_annotation(name, position))
                    elif name in lengths and chrom not in lengths:
                        partners[name].update(host_annotation(chrom, read.reference_start))
            if chrom not in lengths:
                continue
            counts[chrom] += 1
            for start, stop in read.get_blocks():
                for bin_ in range(start // window, (stop - 1) // window + 1):
                    coverage[chrom][bin_] += min(stop, (bin_ + 1) * window) - max(start, bin_ * window)
    ranked, retained = _top_groups(lengths, counts, reference, top)
    for chrom in ranked[:50]:
        hosts = partners.get(chrom, {})
        if counts[chrom] and hosts and sum(hosts.values()) / len(hosts) >= 1 / 3:
            retained.add(chrom)
    focal = set()
    for chrom, length in lengths.items():
        windows = ceil(length / window)
        average = sum(coverage[chrom].values()) / windows
        enough = sum(value > 0.05 * average for value in coverage[chrom].values())
        if enough / windows < minimum_fraction or enough * window <= 100:
            focal.add(chrom)
    return set(lengths), set(lengths) - retained, focal


def contig_filter_reason(first: str, second: str, filtered: tuple[set, set, set], disabled=frozenset()) -> str | None:
    designated, low_expression, focal = filtered
    if "viral_contigs" not in disabled and first in designated and second in designated:
        return "viral_contigs"
    if "top_expressed_viral_contigs" not in disabled and (first in low_expression or second in low_expression):
        return "top_expressed_viral_contigs"
    if "low_coverage_viral_contigs" not in disabled and (first in focal or second in focal):
        return "low_coverage_viral_contigs"
    return None
