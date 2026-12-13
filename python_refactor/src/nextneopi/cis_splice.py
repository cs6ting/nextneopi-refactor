"""Find RNA splice junctions near DNA variants and annotate them with a GTF."""

from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass, field
from gzip import open as gzip_open
from pathlib import Path
import re

from pysam import AlignmentFile, FastaFile, VariantFile

from .splice_junctions import Junction, extract_junctions


HEADER = ("chrom", "start", "end", "name", "score", "strand", "splice_site", "acceptors_skipped",
          "exons_skipped", "donors_skipped", "anchor", "known_donor", "known_acceptor", "known_junction",
          "gene_names", "gene_ids", "transcripts", "variant_info")
BIN_OFFSETS = (37359, 4681, 585, 73, 9, 1, 0)
GTF_ATTRIBUTE = re.compile(r'(\w+)\s+"([^"]*)"')
COMPLEMENT = dict(zip("ACGT", "TGCA", strict=True))


@dataclass(slots=True)
class _Transcript:
    identifier: str
    chrom: str
    strand: str
    gene: tuple[str, str]
    exons: list[tuple[int, int]] = field(default_factory=list)


def _gtf_index(path: Path) -> dict[str, dict[int, list[_Transcript]]]:
    transcripts = {}
    opener = gzip_open if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt", encoding="utf-8") as source:
        for line in source:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, strand, _, attributes = line.rstrip("\n").split("\t", 8)
            if feature != "exon":
                continue
            fields = dict(GTF_ATTRIBUTE.findall(attributes))
            identifier = fields.get("transcript_id")
            if not identifier:
                continue
            if identifier not in transcripts:
                gene = fields.get("gene_name", "NA"), fields.get("gene_id", "NA")
                transcripts[identifier] = _Transcript(identifier, chrom, strand, gene)
            transcripts[identifier].exons.append((int(start), int(end)))
    index = defaultdict(lambda: defaultdict(list))
    for identifier in sorted(transcripts):
        transcript = transcripts[identifier]
        exons = transcript.exons
        exons.sort(key=lambda exon: exon[0], reverse=transcript.strand == "-")
        first, last = exons[0][0] >> 14, (exons[-1][1] - 1) >> 14
        chrom_bins = index[transcript.chrom]
        for offset in BIN_OFFSETS:
            if first == last:
                chrom_bins[offset + first].append(transcript)
                break
            first >>= 3
            last >>= 3
    return index


def _transcripts(chrom_bins: dict[int, list[_Transcript]], start: int, end: int) -> Iterator[_Transcript]:
    first, last = start >> 14, end >> 14
    for offset in BIN_OFFSETS:
        for group in range(first + offset, last + offset + 1):
            yield from chrom_bins.get(group, ())
        first >>= 3
        last >>= 3


def _variant_window(chrom_bins: dict[int, list[_Transcript]], position: int) -> tuple[int, int] | None:
    windows = []
    for transcript in _transcripts(chrom_bins, position - 3, position + 1):
        exons = transcript.exons
        last = len(exons) - 1
        reverse = transcript.strand == "-"
        first_exon, last_exon = (exons[-1], exons[0]) if reverse else (exons[0], exons[-1])
        if not first_exon[0] <= position <= last_exon[1]:
            continue
        for index, (start, end) in enumerate(exons):
            left = index + 1 if reverse else index - 1
            right = index - 1 if reverse else index + 1
            left_is_splice = 0 <= left <= last and (
                start <= position <= min(start + 3, end) or max(start - 2, exons[left][1] + 1) <= position < start
            )
            right_is_splice = 0 <= right <= last and (
                max(start, end - 3) <= position <= end or end < position <= min(end + 2, exons[right][0] - 1)
            )
            if left_is_splice or right_is_splice:
                windows.append((exons[left][0] if 0 <= left <= last else start,
                                exons[right][1] if 0 <= right <= last else end))
                break
    if windows:
        return min(window[0] for window in windows), max(window[1] for window in windows)
    return None


def _junction_context(chrom_bins: dict[int, list[_Transcript]], junction: Junction) -> tuple:
    start, end = junction.start, junction.end + 1
    known_left = known_right = known_pair = False
    skipped_left, skipped_right, skipped_exons = set(), set(), set()
    genes, transcripts = set(), set()
    reverse = junction.strand == "-"
    for transcript in _transcripts(chrom_bins, start, end - 1):
        if transcript.strand != junction.strand or len(transcript.exons) == 1:
            continue
        exons = transcript.exons
        first, last = (exons[-1], exons[0]) if reverse else (exons[0], exons[-1])
        if first[0] > end or last[1] < start:
            continue
        reached = False
        final = len(exons) - 1
        for index, (left, right) in enumerate(exons):
            if (reverse and right < start) or (not reverse and left > end):
                break
            donor = left if reverse else right
            acceptor = exons[index + 1][1 if reverse else 0] if index < final else None
            if (donor, acceptor) == ((end, start) if reverse else (start, end)):
                known_left = known_right = known_pair = True
                continue
            reached = reached or (left <= end if reverse else right >= start)
            if not reached:
                continue
            if start < left and right < end and 0 < index < final:
                skipped_exons.add((left, right))
            if start < right < end and index < final:
                skipped_right.add(right)
            if start < left < end and (reverse or index > 0):
                skipped_left.add(left)
            known_left |= right == start
            known_right |= left == end
        # The original adds overlapping transcripts once an anchor has been seen among the candidates.
        if known_left or known_right:
            transcripts.add(transcript.identifier)
            genes.add(transcript.gene)

    donor, acceptor = (known_right, known_left) if reverse else (known_left, known_right)
    donors, acceptors = (skipped_left, skipped_right) if reverse else (skipped_right, skipped_left)
    anchor = "DA" if known_pair else "NDA" if donor and acceptor else "D" if donor else "A" if acceptor else "N"
    ordered_genes = sorted(genes)
    return (len(acceptors), len(skipped_exons), len(donors), anchor, int(donor), int(acceptor), int(known_pair),
            ",".join(name for name, _ in ordered_genes) or "NA",
            ",".join(identifier for _, identifier in ordered_genes) or "NA",
            ",".join(sorted(transcripts)) or "NA")


def write_cis_splice(bam_path: Path, vcf_path: Path, reference: Path, gtf: Path, output: Path,
                     mode: str, *, threads: int = 1, bed: Path | None = None) -> None:
    """Write the annotated junction TSV for the workflow's cis-splice defaults."""
    index = _gtf_index(gtf)
    junctions = {}
    variants = defaultdict(set)
    with VariantFile(str(vcf_path)) as vcf, AlignmentFile(
        str(bam_path), "rb", require_index=True, threads=threads
    ) as bam:
        for record in vcf:
            chrom, position = record.contig, record.pos
            window = _variant_window(index.get(chrom, {}), position)
            if window is None:
                continue
            left, right = window
            # RegTools 1.0.0's cis extractor constructor uses the 8-base anchor value as its intron minimum.
            for junction in extract_junctions(chrom, bam.fetch(chrom, left - 1, right), mode, min_intron=8):
                if left <= junction.start <= right or left <= junction.end <= right:
                    key = chrom, junction.start, junction.end
                    junctions.setdefault(key, junction)
                    variants[key].add(position)
    with FastaFile(str(reference)) as fasta, output.open("w", encoding="utf-8") as target:
        target.write("\t".join(HEADER) + "\n")
        for number, (key, junction) in enumerate(sorted(junctions.items()), 1):
            chrom, start, end = key
            junction.name = f"JUNC{number:08d}"
            left, right = fasta.fetch(chrom, start, start + 2), fasta.fetch(chrom, end - 2, end)
            if junction.strand == "-":
                left, right = ("".join(COMPLEMENT.get(base, "N") for base in reversed(sequence))
                               for sequence in (right, left))
            fields = (chrom, start, end + 1, junction.name, junction.support, junction.strand, f"{left}-{right}",
                      *_junction_context(index[chrom], junction),
                      ",".join(f"{chrom}:{position - 1}-{position}" for position in sorted(variants[key])))
            target.write("\t".join(map(str, fields)) + "\n")
    if bed is not None:
        with bed.open("w", encoding="utf-8") as target:
            for _, junction in sorted(junctions.items()):
                target.write(junction.bed_row() + "\n")
