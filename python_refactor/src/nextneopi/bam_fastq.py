"""Recover original reads from query-name groups and select HLA-mapping inputs."""

from contextlib import ExitStack
from gzip import open as gzip_open
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

from pysam import AlignedSegment, AlignmentFile, sort, view


QUALITY_ASCII = bytes((value + 33) % 256 for value in range(256))


def _fastq_record(read: AlignedSegment, suffix: str) -> bytes:
    sequence = read.get_forward_sequence() or ""
    qualities = read.get_forward_qualities()
    quality_text = bytes(qualities).translate(QUALITY_ASCII) if qualities is not None else b"B" * len(sequence)
    return f"@{read.query_name}{suffix}\n{sequence}\n+\n".encode() + quality_text + b"\n"


def write_fastq(bam: Path, outputs: tuple[Path, ...], temporary: Path, *, threads: int = 1,
                casava_names: bool = False) -> None:
    """Name-sort a BAM, then write complete mates or unpaired reads in natural order."""
    if len(outputs) not in (1, 2):
        raise ValueError("FASTQ extraction requires one or two output files")
    paired = len(outputs) == 2
    ordered = temporary / "name_sorted.bam"
    try:
        sort("-n", "--no-PG", "-@", str(threads), "-T", str(temporary / "sort"),
             "-o", str(ordered), str(bam), catch_stdout=False)
        with AlignmentFile(str(ordered), "rb", check_sq=False, threads=threads) as source, ExitStack() as stack:
            destinations = [stack.enter_context(gzip_open(path, "wb", compresslevel=1) if path.suffix == ".gz"
                                                else path.open("wb")) for path in outputs]
            suffixes = [f" {index}:N:0:NNNNNNNN" if casava_names else "" for index in range(1, len(outputs) + 1)]
            for _, alignments in groupby(source.fetch(until_eof=True), key=lambda read: read.query_name):
                chosen = {}
                for read in alignments:
                    if read.flag & 0x900:
                        continue
                    category = 0 if read.is_read1 == read.is_read2 else 1 if read.is_read1 else 2
                    previous = chosen.get(category)
                    if previous is None or (previous.query_qualities is None and read.query_qualities is not None):
                        chosen[category] = read
                if paired and 1 in chosen and 2 in chosen:
                    for category, stream, suffix in zip((1, 2), destinations, suffixes, strict=True):
                        stream.write(_fastq_record(chosen[category], suffix))
                elif not paired and 0 in chosen:
                    destinations[0].write(_fastq_record(chosen[0], suffixes[0]))
    finally:
        ordered.unlink(missing_ok=True)


def extract_mhc_fastq(marked: Path, outputs: tuple[Path, ...], region: str, work: Path, threads: int = 1) -> None:
    """Select the HLA-region alignment records and unmapped records, then recover FASTQ."""
    work.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="mhc-", dir=work) as temporary:
        scratch = Path(temporary)
        selected = scratch / "selected.bam"
        # Limit the regional iterator to the indexed interval. Keep flag-4
        # selection independent: paired records can have coordinates even
        # when unmapped, and the interval and flag selections may overlap.
        unmapped = scratch / "unmapped.bam"
        with AlignmentFile(str(marked), "rb", require_index=True, threads=threads) as source:
            with AlignmentFile(str(selected), "wb0", template=source) as target:
                for read in source.fetch(region=region):
                    target.write(read)
                # Scan in HTSlib rather than materializing every aligned record
                # in Python. Coordinate-sorted input places no-coordinate reads last.
                view("--no-PG", "-u", "-f", "4", "-@", str(max(0, threads - 1)),
                     "-o", str(unmapped), str(marked), catch_stdout=False)
                with AlignmentFile(str(unmapped), "rb") as filtered:
                    for read in filtered.fetch(until_eof=True):
                        target.write(read)
        write_fastq(selected, outputs, scratch, threads=threads, casava_names=len(outputs) == 2)
