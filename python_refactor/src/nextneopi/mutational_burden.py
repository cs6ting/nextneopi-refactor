"""nextNEOpi's mutation load on jointly covered normal and tumor DNA."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from pathlib import Path


CODING = {
    "stop_gained", "frameshift_variant", "stop_lost", "inframe_insertion", "inframe_deletion",
    "missense_variant", "splice_acceptor_variant", "splice_donor_variant",
}


def bed_intervals(path: Path) -> dict[str, list[tuple[str, int, int]]]:
    opener = gzip.open if path.suffix == ".gz" else open
    regions = defaultdict(list)
    with opener(path, "rt", encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{number}: expected a BED interval")
            start, end = map(int, fields[1:3])
            if not 0 <= start <= end:
                raise ValueError(f"{path}:{number}: invalid BED interval boundaries")
            if start != end:
                regions[fields[0]].append((fields[0], start, end))
    # BED coordinates are half-open. Each covered base belongs to the denominator once.
    for chrom, entries in regions.items():
        merged = []
        for _, start, end in sorted(entries):
            if merged and start <= merged[-1][2]:
                merged[-1] = (chrom, merged[-1][1], max(merged[-1][2], end))
            else:
                merged.append((chrom, start, end))
        regions[chrom] = merged
    return regions


def _site(chrom: str, pos: int) -> tuple[str, int]:
    # ccf_table adds a chr prefix even when the original VCF used bare chromosomes.
    return chrom.removeprefix("chr").removeprefix("Chr"), pos


def clonal_sites(ccf: Path, minimum_ccf: float, minimum_probability: float) -> set[tuple[str, int]]:
    classifications = {}
    with ccf.open(newline="", encoding="utf-8") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not {"Chr", "pos", "CCF", "pClonal"} <= set(rows.fieldnames or ()):
            raise ValueError(f"{ccf}: missing CCF fields")
        for row in rows:
            site = _site(row["Chr"], int(row["pos"]))
            ccf_value, probability = row["CCF"], row["pClonal"]
            missing = {None, "", "NA", "."}
            classifications[site] = (ccf_value not in missing and probability not in missing
                                     and float(ccf_value) >= minimum_ccf and float(probability) >= minimum_probability)
    return {site for site, clonal in classifications.items() if clonal}


def variant_counts(vcf: Path, kind: str, sites: set[tuple[str, int]]) -> tuple[int, int]:
    from pysam import VariantFile

    total = clonal = 0
    with VariantFile(str(vcf)) as handle:
        if kind == "coding" and "CSQ" not in handle.header.info:
            raise ValueError(f"{vcf}: coding mutation load requires VEP CSQ annotations")
        consequence = 1
        if kind == "coding":
            schema = handle.header.info["CSQ"].description.partition("Format:")[2].strip()
            if schema:
                consequence = schema.split("|").index("Consequence")
        for record in handle:
            if kind == "coding":
                annotations = record.info.get("CSQ", ()) or ()
                if isinstance(annotations, str):
                    annotations = annotations.split(",")
                if not any(annotation and len(fields := annotation.split("|", consequence + 1)) > consequence
                           and CODING.intersection(fields[consequence].split("&")) for annotation in annotations):
                    continue
            total += 1
            clonal += _site(record.contig, record.pos) in sites
    return total, clonal


def common_positions(left, right) -> int:
    left, right = iter(left), iter(right)
    a, b = next(left, None), next(right, None)
    shared = 0
    while a is not None and b is not None:
        if a == b:
            shared += 1
            a, b = next(left, None), next(right, None)
        elif a < b:
            a = next(left, None)
        else:
            b = next(right, None)
    return shared


def covered_positions(tumor: Path, normal: Path, regions: list[tuple[str, int, int]], truncate: bool,
                      quality: int, depth: int, reference: Path | None) -> int:
    from contextlib import ExitStack
    from pysam import AlignmentFile, FastaFile

    with ExitStack() as stack:
        t = stack.enter_context(AlignmentFile(str(tumor), "rb", threads=2))
        n = stack.enter_context(AlignmentFile(str(normal), "rb", threads=2))
        fasta = stack.enter_context(FastaFile(str(reference))) if reference else None

        def positions(bam, contig, start, end):
            columns = bam.pileup(contig=contig, start=start, stop=end, compute_baq=False, min_base_quality=quality,
                                 truncate=truncate, stepper="samtools", fastafile=fasta)
            return (column.pos for column in columns if column.get_num_aligned() >= depth)

        return sum(common_positions(positions(t, *region), positions(n, *region)) for region in regions)


def coverage_for_job(job):
    return covered_positions(*job)


def calculate(args: argparse.Namespace) -> None:
    from numpy import float64
    from pysam import AlignmentFile

    if args.cpus < 1 or args.min_BQ < 0 or args.min_coverage < 1:
        raise ValueError("Invalid worker count, depth or base quality threshold")
    sites = clonal_sites(args.ccf, args.ccf_clonal_thresh, args.p_clonal_thresh) if args.ccf else set()
    variants, clonal = variant_counts(args.vcf, args.variant_type, sites)
    bed = bed_intervals(args.bed) if args.bed else None
    with AlignmentFile(str(args.tumor_bam), "rb") as tumor:
        contigs = [(name, length) for name, length in zip(tumor.references, tumor.lengths) if length > 40_000_000]
    jobs = [(args.tumor_bam, args.normal_bam, bed.get(name, []) if bed is not None else [(name, 1, length)],
             bed is not None, args.min_BQ, args.min_coverage, args.fasta) for name, length in contigs
            if bed is None or name in bed]
    if args.cpus == 1:
        coverage = sum(map(coverage_for_job, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.cpus) as pool:
            coverage = sum(pool.map(coverage_for_job, jobs))
    region = "exons" if bed is not None else "entire genome"

    def per_mb(count):
        return round(float64(count * 1_000_000 / coverage), 3) if coverage else "NA"

    with args.output_file.open("w", encoding="utf-8") as stream:
        stream.write(f"Coverage over {region}:\t{coverage}\nMin depth in T and N:\t{args.min_coverage}\n")
        stream.write(f"Min base call quality considered:\t{args.min_BQ}\nVariants of type {args.variant_type}:\t{variants}\n")
        stream.write(f"Mutational load (variants/Mbps):\t{per_mb(variants)}\n")
        if args.ccf:
            stream.write(f"Mutational load clonal (variants/Mbps):\t{per_mb(clonal)}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("normal_bam", "tumor_bam", "vcf", "output_file"):
        parser.add_argument(f"--{argument}", required=True, type=Path)
    for argument in ("bed", "fasta", "ccf"):
        parser.add_argument(f"--{argument}", type=Path)
    parser.add_argument("--ccf_clonal_thresh", type=float, default=0.95)
    parser.add_argument("--p_clonal_thresh", type=float, default=0.95)
    parser.add_argument("--min_BQ", type=int, default=20)
    parser.add_argument("--min_coverage", type=int, default=10)
    parser.add_argument("--variant_type", choices=("all", "coding"), default="all")
    parser.add_argument("--cpus", type=int, default=1)
    calculate(parser.parse_args())


if __name__ == "__main__":
    main()
