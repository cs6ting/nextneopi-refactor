"""Build the annotated splice junction portion of a STAR 2.7.1a genome index."""

import argparse
from bisect import bisect_right
from collections import namedtuple
from itertools import groupby, pairwise
from mmap import ACCESS_READ, mmap
from operator import itemgetter
from pathlib import Path
import re


_TRANSCRIPT = re.compile(rb'(?:^|;)[ \t]*transcript_id[ \t=]+"?([^";\s]+)')
_GENE = re.compile(rb'(?:^|;)[ \t]*gene_id[ \t=]+"?([^";\s]+)')
_GENCODE = re.compile(rb'gene_id "([^"]+)"; transcript_id "([^"]+)";')
_STRANDS = ".+-"
_STRAND_CODE = {b"+": 1, b"-": 2}
_STRAND_ORDER = (2, 0, 1)
_MOTIF = {
    (b"\x02\x03", b"\x00\x02"): 1,  # GT-AG
    (b"\x01\x03", b"\x00\x01"): 2,  # CT-AC
    (b"\x02\x01", b"\x00\x02"): 3,  # GC-AG
    (b"\x01\x03", b"\x02\x01"): 4,  # CT-GC
    (b"\x00\x03", b"\x00\x01"): 5,  # AT-AC
    (b"\x02\x03", b"\x00\x03"): 6,  # GT-AT
}
_SPACING = b"\x05"
_Junction = namedtuple("_Junction", "start end strand motif left right")


def _annotated_introns(gtf: Path, offsets: dict[bytes, int]):
    transcripts, strands, genes = {}, {}, {}
    previous_gene = previous_transcript = None
    gene_position = 0
    current_exons = None
    exon_number = 0
    with gtf.open("rb") as source:
        for index, line in enumerate(source):
            if line.startswith(b"#"):
                continue
            fields = line.split(b"\t", 8) if b"\texon\t" in line else line.split(None, 8)
            if len(fields) < 8 or fields[2] != b"exon" or fields[0] not in offsets:
                continue
            if len(fields) == 8:
                fields.append(b"")
            contig, _, _, first, last, _, strand, _, attributes = fields
            beg, end = int(first), int(last)
            if not 0 < beg <= end:
                raise ValueError(f"Invalid GTF exon coordinates on line {index + 1}")
            standard = _GENCODE.match(attributes)
            if standard:
                gene, transcript = standard.groups()
            else:
                transcript_attr = _TRANSCRIPT.search(attributes)
                gene_attr = _GENE.search(attributes)
                transcript = (transcript_attr[1] if transcript_attr else
                              b"tr_%s_%d_%d_%d" % (contig, beg, end, exon_number))
                gene = gene_attr[1] if gene_attr else b"MissingGeneID"
            exon_number += 1
            if gene != previous_gene:
                gene_position = genes.setdefault(gene, len(genes) + 1)
                previous_gene = gene
            if transcript != previous_transcript:
                current_exons = transcripts.setdefault(transcript, [])
                previous_transcript = transcript
            origin = offsets[contig] - 1
            current_exons.append((origin + beg, origin + end, gene_position))
            strands[transcript] = _STRAND_CODE.get(strand, 0)
    if not transcripts:
        raise ValueError("No GTF exons match the reference contig names")

    junctions = []
    for transcript, exons in transcripts.items():
        exons.sort(key=itemgetter(0))
        strand = strands[transcript]
        for (_, end, _), (start, _, gene) in pairwise(exons):
            if start > end + 1:
                junctions.append((end + 1, start - 1, strand, gene))
    junctions.sort(key=itemgetter(0, 1))
    for (start, end, strand), group in groupby(junctions, itemgetter(0, 1, 2)):
        yield start, end, strand, sorted({row[3] for row in group})


def _junction_shift(genome, start: int, end: int, boundary: int):
    left = right = 0
    left_limit, right_limit = min(start, 255), min(boundary - end - 1, 255)
    while left < left_limit and genome[start - 1 - left] == genome[end - left] < 4:
        left += 1
    while right < right_limit and genome[start + right] == genome[end + 1 + right] < 4:
        right += 1
    return left, right


def _normalized_junctions(rows):
    rows.sort(key=lambda row: (_STRAND_ORDER[row.strand], row.start, row.end))
    compact = []
    for row in rows:
        if not compact or row[:2] != compact[-1][:2]:
            compact.append(row)
            continue
        previous = compact[-1]
        if (not bool(row.motif), row.left) < (not bool(previous.motif), previous.left):
            compact[-1] = row

    for index, row in enumerate(compact):
        if row.motif:
            compact[index] = row._replace(start=row.start + row.left, end=row.end + row.left)
    compact.sort(key=itemgetter(0, 1))
    previous = None
    for row in compact:
        inferred = row if row.strand or not row.motif else row._replace(strand=2 - row.motif % 2)
        if previous is None or row[:2] != previous[:2]:
            if previous is not None:
                yield previous
            previous = inferred
        elif previous.strand and not row.strand:
            continue
        elif not previous.strand and row.strand:
            previous = inferred
        elif not previous.motif and not row.motif:
            previous = previous._replace(strand=0)
        elif not (previous.motif and not row.motif or previous.motif % 2 == 2 - previous.strand):
            previous = inferred
    if previous is not None:
        yield previous


def _reference_slice(genome, start: int, stop: int, boundary: int) -> bytes:
    if 0 <= start and stop <= boundary:
        return genome[start:stop]
    return _SPACING * max(0, -start) + genome[max(0, start):min(stop, boundary)] + _SPACING * max(0, stop - boundary)


def write_star_junction_database(gtf: Path, reference_dir: Path, output_dir: Path, *, overhang: int = 150) -> None:
    """Write the three junction tables and packed overhangs without running STAR."""
    if overhang < 1:
        raise ValueError("STAR splice junction overhang must be positive")
    names = (reference_dir / "chrName.txt").read_text().splitlines()
    offsets = tuple(map(int, (reference_dir / "chrStart.txt").read_text().splitlines()))
    if not names or len(offsets) != len(names) + 1 or offsets[0] != 0 or any(
        start >= end for start, end in pairwise(offsets)
    ):
        raise ValueError("Invalid STAR reference contig offsets")
    origin = dict(zip((name.encode() for name in names), offsets[:-1], strict=True))
    boundary = offsets[-1]
    output_dir.mkdir(parents=True, exist_ok=True)
    with (reference_dir / "Genome").open("rb") as reference, mmap(reference.fileno(), 0, access=ACCESS_READ) as genome:
        if len(genome) < boundary:
            raise ValueError("STAR reference sequence is smaller than its contig offsets")
        rows = []
        with (output_dir / "sjdbList.fromGTF.out.tab").open("w", encoding="utf8") as annotated:
            for start, end, strand, genes in _annotated_introns(gtf, origin):
                chrom = bisect_right(offsets, start) - 1
                local = offsets[chrom] - 1
                annotated.write(f"{names[chrom]}\t{start - local}\t{end - local}\t{_STRANDS[strand]}\t"
                                f"{','.join(map(str, genes))}\n")
                motif = _MOTIF.get((genome[start:start + 2], genome[end - 1:end + 1]), 0)
                left, right = _junction_shift(genome, start, end, boundary)
                rows.append(_Junction(start - left, end - left, strand, motif, left, right))

        entries = list(_normalized_junctions(rows))
        with (output_dir / "sjdbInfo.txt").open("w", encoding="utf8") as info, \
             (output_dir / "sjdbList.out.tab").open("w", encoding="utf8") as loci, \
             (output_dir / "sjdbSequences.bin").open("wb") as sequences:
            info.write(f"{len(entries)}\t{overhang}\n")
            for start, end, strand, motif, left, right in entries:
                info.write(f"{start}\t{end}\t{motif}\t{left}\t{right}\t{strand}\n")
                chrom = bisect_right(offsets, start) - 1
                local = offsets[chrom] - 1 + (0 if motif else -left)
                loci.write(f"{names[chrom]}\t{start - local}\t{end - local}\t{_STRANDS[strand]}\n")
                donor = start + (0 if motif else left)
                acceptor = end + 1 + (0 if motif else left)
                sequences.write(_reference_slice(genome, donor - overhang, donor, boundary)
                                + _reference_slice(genome, acceptor, acceptor + overhang, boundary) + _SPACING)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gtf", type=Path)
    parser.add_argument("reference_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--overhang", type=int, default=150)
    args = parser.parse_args()
    write_star_junction_database(args.gtf, args.reference_dir, args.output_dir, overhang=args.overhang)
