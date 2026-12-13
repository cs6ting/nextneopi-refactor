"""Infer RNA library orientation and write the XS tags used by splice detection."""

from bisect import bisect_left
from collections import defaultdict
from gzip import open as gzip_open
from itertools import accumulate
from pathlib import Path

from pysam import AlignmentFile, index

from .scientific_steps import xs_strand


PAIRED_PATTERNS = ("1++,1--,2+-,2-+", "1+-,1-+,2++,2--")
SINGLE_PATTERNS = ("++,--", "+-,-+")
EXCLUDED_FLAGS = 0x704


def _gene_bounds(bed: Path) -> dict[str, dict[str, tuple[tuple[int, ...], list[int]]]]:
    by_strand = defaultdict(lambda: defaultdict(list))
    opener = gzip_open if bed.suffix in {".gz", ".bgz"} else open
    with opener(bed, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith(("#", "track", "browser")):
                continue
            fields = line.split()
            if len(fields) < 6:
                continue
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                continue
            by_strand[fields[0]][fields[5]].append((start, end))
    bounds = {}
    for chrom, strands in by_strand.items():
        bounds[chrom] = {}
        for strand, intervals in strands.items():
            intervals.sort()
            starts, ends = zip(*intervals, strict=True)
            bounds[chrom][strand] = (starts, list(accumulate(ends, max)))
    return bounds


def _overlapping_strands(bounds: dict[str, tuple[tuple[int, ...], list[int]]], start: int, end: int) -> list[str]:
    strands = []
    for strand, (starts, rightmost_ends) in bounds.items():
        before_end = bisect_left(starts, end) - 1
        if before_end >= 0 and rightmost_ends[before_end] > start:
            strands.append(strand)
    return strands


def write_strandedness(bam_path: Path, bed: Path, report: Path, *, sample_size: int = 1_000_000,
                       min_mapq: int = 30, threads: int = 1) -> int:
    """Sample mapped records in BAM order and report RSeQC-compatible strand fractions."""
    bounds = _gene_bounds(bed)
    paired = [0, 0, 0]
    single = [0, 0, 0]
    used = 0
    with AlignmentFile(str(bam_path), "rb", threads=threads) as bam:
        references = [bounds.get(chrom, {}) for chrom in bam.references]
        for read in bam.fetch(until_eof=True):
            if used >= sample_size:
                break
            if read.flag & EXCLUDED_FLAGS or read.mapping_quality < min_mapq:
                continue
            start = read.reference_start
            strands = _overlapping_strands(references[read.reference_id], start, start + read.query_alignment_length)
            if not strands:
                continue
            counts = paired if read.is_paired else single
            if len(strands) != 1 or strands[0] not in ("+", "-") or (
                read.is_paired and not (read.is_read1 or read.is_read2)
            ):
                counts[2] += 1
            else:
                reverse = read.is_reverse != (strands[0] == "-")
                counts[int(reverse != (read.is_paired and read.is_read2))] += 1
            used += 1
    paired_total, single_total = sum(paired), sum(single)
    with report.open("w", encoding="utf-8") as output:
        if bool(paired_total) == bool(single_total):
            output.write("Unknown Data type\n")
        else:
            counts, total, protocol, patterns = (
                (paired, paired_total, "PairEnd", PAIRED_PATTERNS) if paired_total else
                (single, single_total, "SingleEnd", SINGLE_PATTERNS)
            )
            forward, reverse = counts[0] / total, counts[1] / total
            output.write(f"\n\nThis is {protocol} Data\n")
            output.write(f"Fraction of reads failed to determine: {max(0, 1 - forward - reverse):.4f}\n")
            for pattern, value in zip(patterns, (forward, reverse), strict=True):
                output.write(f'Fraction of reads explained by "{pattern}": {value:.4f}\n')
    return used


def write_strand_bam(bam_path: Path, annotated: Path, matching_mate: int = 2, threads: int = 1) -> None:
    """Append XS:A and index the strand-tagged BAM without using a SAM round trip."""
    with AlignmentFile(str(bam_path), "rb", threads=threads) as source, AlignmentFile(
        str(annotated), "wb", template=source, threads=threads
    ) as target:
        for read in source.fetch(until_eof=True):
            strand = xs_strand(read.flag, read.reference_start + 1, matching_mate)
            if strand is not None:
                read.set_tag("XS", strand, value_type="A", replace=False)
            target.write(read)
    index("-@", str(threads), str(annotated))
