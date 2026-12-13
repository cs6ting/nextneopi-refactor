"""Extract splice junction support from indexed RNA alignments."""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass

from pysam import AlignedSegment, AlignmentFile


@dataclass(slots=True)
class Junction:
    chrom: str
    start: int
    end: int
    strand: str
    name: str
    left: int
    right: int
    support: int = 1

    def bed_row(self) -> str:
        return "\t".join(map(str, (self.chrom, self.left, self.right, self.name, self.support, self.strand,
                                  self.left, self.right, "255,0,0", 2,
                                  f"{self.start - self.left},{self.right - self.end}", f"0,{self.end - self.left}")))


def _junction_anchors(cigar: list[tuple[int, int]], position: int) -> Iterator[tuple[int, int, int, int]]:
    left = position
    intron = None
    for operation, length in cigar:
        if operation == 3:
            if intron is not None:
                start, end = intron
                yield left, start, end, position
                left = end
            intron = position, position + length
            position += length
        elif operation in (0, 7):
            position += length
        elif operation in (1, 2, 4, 8):
            if intron is not None:
                yield left, *intron, position
                intron = None
            if operation in (2, 8):
                position += length
            left = position
    if intron is not None:
        yield left, *intron, position


def _read_strand(read: AlignedSegment, mode: str) -> str:
    if mode == "XS":
        try:
            value, tag_type = read.get_tag("XS", with_value_type=True)
        except KeyError:
            return "?"
        return value if tag_type == "A" else "?"
    first = (mode == "RF") ^ read.is_read1 ^ read.is_reverse
    second = (mode == "RF") ^ read.is_read2 ^ read.mate_is_reverse
    if first != second:
        return "?"
    return "+" if first else "-"


def extract_junctions(chrom: str, alignments: Iterable[AlignedSegment], mode: str,
                      *, min_intron: int = 70, max_intron: int = 500_000) -> list[Junction]:
    if mode not in {"XS", "FR", "RF"}:
        raise ValueError(f"Unsupported junction strand mode {mode}")
    junctions = {}
    for read in alignments:
        cigar = read.cigartuples
        if not cigar or len(cigar) <= 1:
            continue
        strand = None
        for left, start, end, right in _junction_anchors(cigar, read.reference_start):
            if not min_intron <= end - start <= max_intron:
                continue
            if strand is None:
                strand = _read_strand(read, mode)
            key = start, end, strand if strand in ("+", "-") else "?"
            previous = junctions.get(key)
            if previous is None:
                name = f"JUNC{len(junctions) + 1:08d}"
                junctions[key] = Junction(chrom, start, end, strand, name, left, right)
            else:
                previous.left = min(previous.left, left)
                previous.right = max(previous.right, right)
                previous.support += 1
                previous.strand = strand
    return sorted(junctions.values(), key=lambda item: (item.left, item.right, item.name))


def junction_bed_rows(bam: AlignmentFile, chrom: str, start: int, end: int, mode: str,
                      *, min_anchor: int = 8) -> Iterator[str]:
    for junction in extract_junctions(chrom, bam.fetch(chrom, start, end), mode):
        if junction.start - junction.left >= min_anchor and junction.right - junction.end >= min_anchor:
            yield junction.bed_row()
