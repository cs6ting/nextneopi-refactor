"""Native evidence and selection steps for the paired Mutect2 workflow."""

from array import array
from bisect import bisect_left, bisect_right
from collections import defaultdict
from concurrent.futures import Executor, wait
from contextlib import contextmanager
from csv import DictReader
from dataclasses import dataclass
from decimal import Decimal
from gzip import open as gzip_open
from math import fsum, isfinite
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from typing import TextIO

import pysam

from .bqsr_estimate import adaptor_boundary
from .genome_intervals import load_targets
from .rna_workflow import pack_vcf


_BASES = "ACGT"
_MIN_MAPPING_QUALITY = 50
_ADAPTOR_FRAGMENT_LENGTH = 100
_MATCH_OPERATIONS = (0, 7, 8)
_EXCLUDED_FLAGS = 0xF04  # Unmapped, secondary, QC-failed, duplicate, supplementary.


def gatk_number(value: float) -> str:
    """Format the ordinary and scientific notation used in GATK TSV files."""
    if 0 < abs(value) < 0.001 or abs(value) >= 10_000_000:
        mantissa, exponent = format(Decimal(str(value)).normalize(), "E").split("E")
        return f"{mantissa if '.' in mantissa else mantissa + '.0'}E{int(exponent)}"
    return str(value)


@contextmanager
def staged_text(output: Path):
    with TemporaryDirectory(prefix=".mutect-", dir=output.parent) as temporary:
        staged = Path(temporary) / output.name
        with staged.open("w", encoding="utf-8", newline="\n") as stream:
            yield stream
        staged.replace(output)


def merge_callable_stats(inputs: tuple[Path, ...], output: Path) -> None:
    """Sum callable loci reported by the individual Mutect2 shards."""
    totals = []
    for source in dict.fromkeys(inputs):
        with source.open(encoding="utf-8") as stream:
            rows = DictReader((line for line in stream if not line.startswith("#")), delimiter="\t")
            if not {"statistic", "value"} <= set(rows.fieldnames or ()):
                raise ValueError(f"{source}: invalid Mutect2 stats header")
            for row in rows:
                if row["statistic"] != "callable":
                    raise ValueError(f"{source}: unknown statistic {row['statistic']}")
                value = float(row["value"])
                if not isfinite(value) or value < 0:
                    raise ValueError(f"{source}: invalid callable-site count")
                totals.append(value)
    with staged_text(output) as stream:
        stream.write("statistic\tvalue\n")
        if totals:
            stream.write(f"callable\t{gatk_number(fsum(totals))}\n")


@dataclass(frozen=True)
class Site:
    position: int  # Zero-based.
    reference: str
    alternate: str
    frequency: float


def population_sites(
    panel: Path, lengths: dict[str, int], intervals: Path, min_af: float, max_af: float,
) -> dict[str, list[Site]]:
    """Read biallelic panel SNPs in target regions and apply strict AF bounds."""
    targets: dict[str, tuple[list[int], list[int]]] = defaultdict(lambda: ([], []))
    for contig, start, end in load_targets(intervals, lengths):
        left, right = targets[contig]
        left.append(start - 1)
        right.append(end)

    by_contig: dict[str, list[Site]] = defaultdict(list)
    feature_ends: dict[str, int] = {}
    last_starts: dict[str, int] = {}
    found_header_af = saw_af = saw_missing_af = False
    open_vcf = gzip_open if panel.suffix in {".gz", ".bgz", ".bgzf"} else open
    with open_vcf(panel, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                found_header_af |= line.startswith("##INFO=<ID=AF,")
                continue
            if not found_header_af:
                raise ValueError(f"{panel}: missing population AF header")
            contig, pos, _, ref, alt, _, _, info, *_ = line.rstrip("\n").split("\t", 8)
            ref, alt = ref.upper(), alt.upper()
            if contig not in targets:
                continue
            position = int(pos) - 1
            if position < last_starts.get(contig, -1):
                raise ValueError(f"{panel}: population VCF must be coordinate sorted")
            last_starts[contig] = position
            attributes = dict(field.split("=", 1) for field in info.split(";") if "=" in field)
            end = int(attributes["END"]) if attributes.get("END", ".") != "." else position + len(ref)
            earlier_end = feature_ends.get(contig, -1)
            feature_ends[contig] = max(earlier_end, end)
            if position < earlier_end or len(ref) != 1 or len(alt) != 1 or ref not in _BASES or alt not in _BASES:
                continue
            starts, ends = targets[contig]
            region = bisect_right(starts, position) - 1
            if region < 0 or position >= ends[region]:
                continue
            frequency = attributes.get("AF", ".")
            if frequency == ".":
                saw_missing_af = True
                continue
            saw_af = True
            af = float(frequency)
            if min_af < af < max_af:
                by_contig[contig].append(Site(position, ref, alt, af))
    if not found_header_af or (saw_missing_af and not saw_af):
        raise ValueError(f"{panel}: no population allele frequencies in the input")
    return by_contig


def eligible_read(read: pysam.AlignedSegment, length: int, *, minimum_mapq: int = _MIN_MAPPING_QUALITY,
                  excluded_flags: int = _EXCLUDED_FLAGS, same_chromosome_mate: bool = True) -> bool:
    if (read.flag & excluded_flags or not minimum_mapq <= read.mapping_quality < 255
            or not 0 <= read.reference_start < length or not read.has_tag("RG")
            or (same_chromosome_mate and read.is_paired and not read.mate_is_unmapped
                and read.next_reference_id != read.reference_id)):
        return False
    length_on_read = read.query_length
    if not length_on_read or read.query_qualities is None:
        return False
    cigar = read.cigartuples or ()
    if len(cigar) == 1:
        operation, size = cigar[0]
        return operation in _MATCH_OPERATIONS and size == length_on_read
    if read.infer_query_length() != length_on_read:
        return False
    if any(op in (3, 9) or size <= 0 for op, size in cigar):
        return False
    operations = [op for op, _ in cigar]
    unclipped = [op for op in operations if op not in (4, 5)]
    if (not unclipped or unclipped[0] == 2 or unclipped[-1] == 2
            or not any(op in _MATCH_OPERATIONS for op in operations)):
        return False
    first, last = operations.index(unclipped[0]), len(operations) - 1 - operations[::-1].index(unclipped[-1])
    return (not any(op in (4, 5) for op in operations[first:last + 1])
            and not any(a in (1, 2) and b in (1, 2) for a, b in zip(operations, operations[1:])))


def count_pileup(
    reads: pysam.AlignmentFile, contig: str, sites: list[Site], length: int, output: TextIO,
) -> None:
    """Walk CIGARs over selected positions without imposing a base-quality or depth cutoff."""
    positions = [site.position for site in sites]
    matches = array("I", [0]) * len(sites)
    alternates = array("I", [0]) * len(sites)
    others = array("I", [0]) * len(sites)
    seen = bytearray(len(sites))
    for read in reads.fetch(contig, positions[0], positions[-1] + 1):
        start, end = read.reference_start, read.reference_end
        if end is None:
            continue
        first = bisect_left(positions, start)
        last = bisect_left(positions, end, lo=first)
        if first == last or not eligible_read(read, length):
            continue
        if read.template_length <= _ADAPTOR_FRAGMENT_LENGTH:
            boundary = adaptor_boundary(read, end)
            if boundary is not None:
                if read.is_reverse:
                    first = bisect_right(positions, boundary, first, last)
                else:
                    last = bisect_left(positions, boundary, first, last)
        offset = 0
        sequence = read.query_sequence.upper()
        for operation, size in read.cigartuples:
            if first >= last:
                break
            if operation in _MATCH_OPERATIONS or operation == 2:
                stop = start + size
                while first < last and positions[first] < stop:
                    seen[first] = 1
                    if operation != 2:
                        base = sequence[offset + positions[first] - start]
                        site = sites[first]
                        if base == site.reference:
                            matches[first] += 1
                        elif base == site.alternate:
                            alternates[first] += 1
                        elif base in _BASES:
                            others[first] += 1
                    first += 1
                start = stop
            if operation in _MATCH_OPERATIONS or operation in (1, 4):
                offset += size
    for site, touched, ref, alt, other in zip(sites, seen, matches, alternates, others, strict=True):
        if touched:
            output.write(f"{contig}\t{site.position + 1}\t{ref}\t{alt}\t{other}\t{gatk_number(site.frequency)}\n")


def _write_contig_pileup(bam: Path, contig: str, sites: list[Site], length: int, path: Path) -> None:
    with pysam.AlignmentFile(bam, "rb") as reads, path.open("w", encoding="utf-8") as stream:
        count_pileup(reads, contig, sites, length, stream)


def write_pileup_summaries(
    bam: Path, panel: Path, intervals: Path, output: Path, *, min_af: float = 0.01, max_af: float = 0.20,
    executor: Executor | None = None,
) -> None:
    """Produce the GATK contamination input for a sorted, indexed DNA BAM."""
    with pysam.AlignmentFile(bam, "rb") as reads:
        samples = {rg["SM"] for rg in reads.header.to_dict().get("RG", ()) if rg.get("SM")}
        if not samples:
            raise ValueError(f"{bam}: no sample name in BAM read groups")
        lengths = dict(zip(reads.references, reads.lengths, strict=True))
        sites = population_sites(panel, lengths, intervals, min_af, max_af)
        contigs = [contig for contig in lengths if contig in sites]
        with staged_text(output) as stream:
            stream.write(f"#<METADATA>SAMPLE={min(samples)}\n")
            stream.write("contig\tposition\tref_count\talt_count\tother_alt_count\tallele_frequency\n")
            if executor is None or len(contigs) < 2:
                for contig in contigs:
                    count_pileup(reads, contig, sites[contig], lengths[contig], stream)
                return
            with TemporaryDirectory(prefix=".pileup-", dir=output.parent) as temporary:
                paths = [Path(temporary) / f"{i}.tsv" for i in range(len(contigs))]
                jobs = [executor.submit(_write_contig_pileup, bam, contig, sites[contig], lengths[contig], path)
                        for contig, path in zip(contigs, paths, strict=True)]
                wait(jobs)
                for path, job in zip(paths, jobs, strict=True):
                    job.result()
                    with path.open(encoding="utf-8") as part:
                        copyfileobj(part, stream)


def _gatk_vcf_float_list(values: str) -> str:
    formatted = []
    for text in values.split(","):
        if text == ".":
            formatted.append(text)
            continue
        value = float(text)
        if not isfinite(value):
            formatted.append(text)
        elif abs(value) < 1e-20:
            formatted.append("0.00")
        elif value < .01:
            formatted.append(f"{value:.3e}")
        elif value < 1:
            formatted.append(f"{value:.3f}")
        else:
            formatted.append(f"{value:.2f}")
    return ",".join(formatted)


def _format_mutect_record(fields: list[str]) -> str:
    decimals = {"TLOD", "NLOD", "NALOD", "POPAF"}
    info = [item.partition("=") for item in fields[7].split(";")]
    fields[7] = ";".join(key + separator + (_gatk_vcf_float_list(value) if key in decimals else value)
                         for key, separator, value in sorted(info))
    names = fields[8].split(":")
    ordered_names = sorted(names, key=lambda name: (name != "GT", name))
    fields[8] = ":".join(ordered_names)
    for column in range(9, len(fields)):
        tokens = dict(zip(names, fields[column].split(":")))
        if "AF" in tokens:
            tokens["AF"] = _gatk_vcf_float_list(tokens["AF"])
        values = [tokens.get(name, ".") for name in ordered_names]
        while len(values) > 1 and not values[-1].strip(".,"):
            values.pop()
        fields[column] = ":".join(values)
    return "\t".join(fields) + "\n"


def select_supported_variants(source: Path, sample: str, minimum: int, output: Path, *, gatk_format: bool = False) -> None:
    """Keep passing somatic calls meeting the first alternate allele's AD cutoff."""
    sample_column = None
    open_vcf = gzip_open if source.suffix == ".gz" else open
    with TemporaryDirectory(prefix=".mutect-selection-", dir=output.parent) as temporary:
        directory = Path(temporary)
        plain, packed = directory / "selected.vcf", directory / output.name
        with open_vcf(source, "rt", encoding="utf-8") as inp, plain.open("w", encoding="utf-8") as out:
            for line in inp:
                if line.startswith("#"):
                    if line.startswith("#CHROM\t"):
                        names = line.rstrip("\n").split("\t")[9:]
                        if sample not in names:
                            raise ValueError(f"{source}: missing tumor sample {sample}")
                        sample_column = names.index(sample) + 9
                    out.write(line)
                    continue
                if sample_column is None:
                    raise ValueError(f"{source}: missing VCF header")
                fields = line.rstrip("\n").split("\t")
                if fields[6] not in ("PASS", "."):
                    continue
                genotype = dict(zip(fields[8].split(":"), fields[sample_column].split(":")))
                depths = genotype.get("AD", "").split(",")
                if len(depths) > 1 and depths[1] != "." and int(depths[1]) >= minimum:
                    out.write(_format_mutect_record(fields) if gatk_format else line)
        if sample_column is None:
            raise ValueError(f"{source}: missing VCF header")
        pack_vcf(plain, packed)
        packed.replace(output)
        Path(str(packed) + ".tbi").replace(Path(str(output) + ".tbi"))
