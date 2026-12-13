"""Recover diploid read-backed phasing evidence from indexed BAMs."""

from argparse import ArgumentParser
from bisect import bisect_left
from collections.abc import Iterator, Sequence
from contextlib import ExitStack
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import json

from pysam import AlignmentFile, FastaFile

from .variant_tranches import open_vcf


MATCH_OPS = (0, 7, 8)
EXCLUDED_FLAGS = 0x4 | 0x100 | 0x400 | 0x800
Allele = tuple[int, int, int]  # zero-based locus, REF/ALT index, quality


@dataclass(frozen=True, slots=True)
class Variant:
    position: int
    reference: str
    alternate: str


@dataclass(frozen=True, slots=True)
class Fragment:
    name: str
    source: int
    start: int
    mapqs: tuple[int, ...]
    barcode: str
    alleles: tuple[Allele, ...]


def heterozygous_variants(source: Path, chromosome: str, samples: Sequence[str]) -> dict[str, list[Variant]]:
    output = {sample: [] for sample in samples}
    with open_vcf(source) as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                sample_columns = line.rstrip("\n").split("\t")[9:]
                indices = {sample: sample_columns.index(sample) + 9 for sample in samples}
                break
        else:
            raise ValueError(f"VCF has no #CHROM header: {source}")
        previous = -1
        for line in stream:
            if not line.startswith(chromosome + "\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            alt = fields[4]
            if alt == "." or "," in alt:
                continue
            position = int(fields[1]) - 1
            if position < previous:
                raise ValueError(f"Unsorted VCF chromosome {chromosome}: {source}")
            if position == previous:
                continue
            previous = position
            keys = fields[8].split(":")
            if "GT" not in keys:
                continue
            genotype_index = keys.index("GT")
            for sample, column in indices.items():
                genotype = fields[column].split(":", genotype_index + 1)
                if len(genotype) > genotype_index and genotype[genotype_index] in ("0/1", "1/0", "0|1", "1|0"):
                    output[sample].append(Variant(position, fields[3], alt))
    return output


@lru_cache(maxsize=4096)
def _base_masks(query: str) -> dict[str, int]:
    masks = {}
    for index, base in enumerate(query):
        masks[base] = masks.get(base, 0) | (1 << index)
    return masks


def _global_distance(query: str, target: str) -> int:
    """Unit-cost global edit distance using one bit per query position."""
    if not query:
        return len(target)
    masks = _base_masks(query)
    highest = 1 << (len(query) - 1)
    full = (highest << 1) - 1
    positive, negative, score = full, 0, len(query)
    for base in target:
        equal = masks.get(base, 0)
        vertical = equal | negative
        horizontal = (((equal & positive) + positive) ^ positive) | equal
        increase = negative | ~(horizontal | positive)
        decrease = positive & horizontal
        score += bool(increase & highest) - bool(decrease & highest)
        increase = (increase << 1) | 1
        decrease <<= 1
        positive = (decrease | ~(vertical | increase)) & full
        negative = increase & vertical & full
    return score


@lru_cache(maxsize=65_536)
def _choose_inexact_allele(query: str, reference: str, alternate: str) -> int | None:
    distance_ref = _global_distance(query, reference)
    distance_alt = _global_distance(query, alternate)
    return None if distance_ref == distance_alt else int(distance_alt < distance_ref)


def _anchors(cigar, read_start: int, positions, index: int):
    query = 0
    ref = read_start
    for operation_index, (op, length) in enumerate(cigar):
        if index == len(positions):
            return
        if op in MATCH_OPS or op in (2, 3):
            end = ref + length
            while index < len(positions) and positions[index] < end:
                offset = positions[index] - ref
                if op != 3:
                    yield index, operation_index, offset, query + (offset if op != 2 else 0)
                index += 1
            ref = end
            if op in MATCH_OPS:
                query += length
        elif op == 1:
            if positions[index] == ref:
                yield index, operation_index, 0, query
                index += 1
            query += length
        elif op == 4:
            query += length
        elif op not in (5, 6):
            raise ValueError(f"Unsupported CIGAR operation {op}")


def _flank(cigar, index: int, direction: int, first_length: int, limit: int) -> tuple[int, int]:
    reference = query = 0
    length = first_length
    while 0 <= index < len(cigar):
        if length:
            op = cigar[index][0]
            if op in MATCH_OPS or op == 2:
                consumed = min(length, limit - reference)
                reference += consumed
                if op != 2:
                    query += consumed
                if reference == limit:
                    break
            elif op == 1:
                query += length
            elif op == 3:
                break
            elif op not in (4, 5):
                raise ValueError(f"Unsupported CIGAR operation {op} in phasing context")
        index += direction
        if 0 <= index < len(cigar):
            length = cigar[index][1]
    return reference, query


def _alleles(sequence, cigar, read_start, variants, positions, contexts, first, overhang):
    for variant_index, operation_index, offset, query_position in _anchors(cigar, read_start, positions, first):
        variant = variants[variant_index]
        if variant.alternate.startswith("<"):
            continue
        left_ref, left_query = _flank(cigar, operation_index, -1, offset, overhang)
        right_ref, right_query = _flank(cigar, operation_index, 1, cigar[operation_index][1] - offset,
                                       len(variant.reference) + overhang)
        context, center = contexts[variant.position]
        left = context[center - left_ref:center]
        right = context[center:center + right_ref]
        ref = left + right
        alt = left + variant.alternate + right[len(variant.reference):]
        query = sequence[query_position - left_query:query_position + right_query]
        if ref == alt:
            continue
        if query == ref:
            allele = 0
        elif query == alt:
            allele = 1
        else:
            allele = _choose_inexact_allele(query, ref, alt)
            if allele is None:
                continue
        yield variant.position, allele, 30


def _regions(positions: Sequence[int], gap: int) -> Iterator[tuple[int, int]]:
    start = max(0, positions[0] - 1)
    end = positions[0] + 1
    for position in positions[1:]:
        # A terminal CIGAR insertion can be anchored at the alignment's exclusive end.
        if position - 1 > end + gap:
            yield start, end
            start = position - 1
        end = position + 1
    yield start, end


def _indexed_alignments(bam, chromosome, regions, groups, min_mapq):
    previous_end = 0
    for start, end in regions:
        for read in bam.fetch(chromosome, start, end):
            # Reads spanning two windows were already emitted by the earlier fetch.
            if (read.reference_start < previous_end or read.flag & EXCLUDED_FLAGS
                    or read.mapping_quality < min_mapq):
                continue
            if groups is None or read.get_tag("RG") in groups:
                yield read
        previous_end = end


def _combine(first: Fragment, second: Fragment) -> Fragment:
    combined = {position: (allele, quality) for position, allele, quality in first.alleles}
    for position, allele, quality in second.alleles:
        if position not in combined:
            combined[position] = allele, quality
            continue
        called, previous_quality = combined[position]
        if called == allele:
            combined[position] = allele, previous_quality + quality
        elif quality > previous_quality:
            combined[position] = allele, quality
    return Fragment(first.name, first.source, first.start, first.mapqs + second.mapqs, first.barcode,
                    tuple((pos, *combined[pos]) for pos in sorted(combined)))


def bam_evidence(paths: Sequence[Path], reference: Path, chromosome: str, variants: Sequence[Variant],
                 sample: str | None, *, min_mapq: int = 20, overhang: int = 10,
                 window_gap: int = 16_384) -> list[Fragment]:
    """Call local alleles and combine informative mates without scanning unrelated BAM regions."""
    if not variants:
        return []
    positions = [variant.position for variant in variants]
    if any(left >= right for left, right in zip(positions, positions[1:])):
        raise ValueError("Phasing variants must have unique, ascending positions")
    if min(overhang, window_gap) < 0:
        raise ValueError("Phasing overhang and BAM window gap must be nonnegative")
    regions = tuple(_regions(positions, window_gap))
    fragments = {}
    with FastaFile(str(reference)) as fasta, ExitStack() as files:
        chrom_length = fasta.get_reference_length(chromosome)
        contexts = {
            site.position: (fasta.fetch(chromosome, max(0, site.position - overhang),
                                       min(chrom_length, site.position + len(site.reference) + overhang)),
                            min(site.position, overhang))
            for site in variants
        }
        for source, path in enumerate(paths):
            bam = files.enter_context(AlignmentFile(str(path), reference_filename=str(reference), require_index=True))
            groups = None if sample is None else {
                group["ID"] for group in bam.header.to_dict().get("RG", []) if group.get("SM") == sample
            }
            if groups == set():
                continue
            first = 0
            for read in _indexed_alignments(bam, chromosome, regions, groups, min_mapq):
                start = read.reference_start
                first = bisect_left(positions, start, first)
                if first == len(positions):
                    break
                if read.reference_end is None or positions[first] > read.reference_end:
                    continue
                cigar = read.cigartuples
                if not cigar or not read.query_sequence:
                    continue
                alleles = tuple(_alleles(read.query_sequence, cigar, start, variants, positions, contexts,
                                         first, overhang))
                if not alleles:
                    continue
                fragment = Fragment(read.query_name, source, start, (read.mapping_quality,),
                                    read.get_tag("BX") if read.has_tag("BX") else "", alleles)
                key = source, fragment.name
                previous = fragments.get(key)
                if previous:
                    if len(previous.mapqs) == 2:
                        raise ValueError(f"Read {fragment.name!r} occurs more than twice in {path}")
                    fragment = _combine(previous, fragment)
                fragments[key] = fragment
    return list(fragments.values())


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--chromosome", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--window-gap", type=int, default=16_384)
    parser.add_argument("bams", nargs="+", type=Path)
    args = parser.parse_args()
    sites = heterozygous_variants(args.vcf, args.chromosome, (args.sample,))[args.sample]
    fragments = bam_evidence(args.bams, args.reference, args.chromosome, sites, args.sample,
                             window_gap=args.window_gap)
    with args.output.open("w", encoding="utf-8") as output:
        for fragment in sorted(fragments, key=lambda item: (item.source, item.name)):
            fields = [fragment.source, fragment.name, fragment.start, fragment.mapqs, fragment.barcode,
                      fragment.alleles]
            output.write(json.dumps(fields, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
