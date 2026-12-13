"""Count base evidence at the fixed loci used by ASCAT."""

import argparse
from array import array
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

from pysam import AlignmentFile


BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}
REQUIRED_FLAGS = 3
EXCLUDED_FLAGS = 3852


def _count_contig(bam: AlignmentFile, chrom: str, positions: list[int], min_baseq: int, min_mapq: int,
                  required: int, excluded: int, dense: bool) -> array:
    counts = array("I", [0]) * (len(positions) * 4)
    first_base_at = {}
    expired = 0
    for read in bam.fetch(chrom, positions[0], positions[-1] + 1):
        flag = read.flag
        if flag & excluded or flag & required != required or read.mapping_quality < min_mapq:
            continue
        if dense and required & 2 and bool(flag & 16) == bool(flag & 32):
            continue
        ref = read.reference_start
        index = bisect_left(positions, ref, lo=expired)
        for previous in range(expired, index):
            first_base_at.pop(previous, None)
        expired = index
        end = read.reference_end
        if index == len(positions) or end is None or end <= positions[index]:
            continue

        query = 0
        sequence = read.query_sequence or ""
        qualities = read.query_qualities
        name = read.query_name
        for operation, length in read.cigartuples or ():
            match = operation in (0, 7, 8)
            if match or operation in (2, 3):
                stop = bisect_left(positions, ref + length, lo=index)
                for locus_index in range(index, stop):
                    qpos = query + (positions[locus_index] - ref if match else 0)
                    base = sequence[qpos] if qpos < len(sequence) else "N"
                    names = first_base_at.setdefault(locus_index, {})
                    previous = names.get(name)
                    if previous is None:
                        names[name] = base
                    if (match and base != previous and base in BASE_INDEX
                            and (qualities is None or qualities[qpos] >= min_baseq)):
                        counts[locus_index * 4 + BASE_INDEX[base]] += 1
                index = stop
                ref += length
            if match or operation in (1, 4):
                query += length
    return counts


def write_allele_counts(bam_path: Path, loci: Path, output: Path, *, min_baseq: int = 20, min_mapq: int = 35,
                        required: int = REQUIRED_FLAGS, excluded: int = EXCLUDED_FLAGS, dense: bool = True,
                        contig: str | None = None, reference: Path | None = None) -> None:
    sites = defaultdict(list)
    with loci.open(encoding="utf-8") as source:
        for line in source:
            chrom, position, *_ = line.split()
            if contig is None or contig == chrom:
                position = int(position)
                if position < 1:
                    raise ValueError(f"Expected one-based positive locus in {loci}: {line.rstrip()}")
                sites[chrom].append(position - 1)
    reference_name = str(reference).removesuffix(".fai") if reference is not None else None
    with AlignmentFile(str(bam_path), "rb", require_index=True, reference_filename=reference_name) as bam, \
            output.open("w", encoding="utf-8") as target:
        target.write("#CHR\tPOS\tCount_A\tCount_C\tCount_G\tCount_T\tGood_depth\n")
        for chrom, records in sorted(sites.items()):
            positions = sorted(set(records))
            counts = _count_contig(bam, chrom, positions, min_baseq, min_mapq, required, excluded, dense)
            previous = None
            index = 0
            for position in sorted(records):
                if previous is not None and position != previous:
                    index += 1
                start = index * 4
                a, c, g, t = counts[start:start + 4] if not dense or position != previous else (0, 0, 0, 0)
                target.write(f"{chrom}\t{position + 1}\t{a}\t{c}\t{g}\t{t}\t{a + c + g + t}\n")
                previous = position


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-b", "--hts-file", type=Path, required=True)
    parser.add_argument("-l", "--loci-file", type=Path, required=True)
    parser.add_argument("-o", "--output-file", type=Path, required=True)
    parser.add_argument("-m", "--min-base-qual", type=int, default=20)
    parser.add_argument("-q", "--min-map-qual", type=int, default=35)
    parser.add_argument("-r", "--ref-file", type=Path)
    parser.add_argument("-c", "--contig")
    parser.add_argument("-d", "--dense-snps", action="store_true")
    parser.add_argument("-f", "--required-flag", type=int, default=REQUIRED_FLAGS)
    parser.add_argument("-F", "--filtered-flag", type=int, default=EXCLUDED_FLAGS)
    parser.add_argument("-v", "--version", action="version", version="4.3.0-compatible (nextneopi Python)")
    args = parser.parse_args()
    write_allele_counts(args.hts_file, args.loci_file, args.output_file,
                        min_baseq=args.min_base_qual, min_mapq=args.min_map_qual,
                        required=args.required_flag, excluded=args.filtered_flag, dense=args.dense_snps,
                        contig=args.contig, reference=args.ref_file)


if __name__ == "__main__":
    main()
