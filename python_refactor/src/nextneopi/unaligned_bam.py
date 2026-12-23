"""Build the query-name-ordered unmapped BAM consumed by DNA alignment merging."""

from array import array
from contextlib import ExitStack
from itertools import islice, zip_longest
from math import floor, log10
import os
from pathlib import Path

import pysam

from .alignment_order import write_queryname_bam


def fastq_quality_format(inputs: tuple[Path, ...]) -> str:
    with ExitStack() as stack:
        streams = [stack.enter_context(pysam.FastxFile(str(path))) for path in inputs]
        qualities = (read.quality for mates in zip_longest(*streams) for read in mates if read is not None)
        observed = set()
        for quality in islice(qualities, 10_000):
            if quality is None:
                raise ValueError("Expected a FASTQ quality string")
            observed.update(quality.encode("ascii"))
    if not observed or min(observed) < 33 or max(observed) > 126:
        raise ValueError("FASTQ is empty or has invalid quality characters")
    minimum = min(observed)
    if minimum <= 58:
        return "standard"
    return "solexa" if minimum < 64 else "illumina"


def quality_decoder(encoding: str) -> dict[int, int]:
    if encoding == "standard":
        return {byte: byte - 33 for byte in range(33, 127)}
    if encoding == "illumina":
        return {byte: byte - 64 for byte in range(64, 127)}
    return {byte: (floor(10 * log10(1 + 10 ** ((byte - 64) / 10)) + 0.5) if byte >= 64 else 0)
            for byte in range(59, 127)}


def query_name(read: pysam.FastxRecord) -> str:
    name = read.name
    while name.endswith(("/1", "/2")):
        name = name[:-2]
    if not name:
        raise ValueError("FASTQ read name is empty")
    return name


def write_unaligned_bam(
    inputs: tuple[Path, ...], output: Path, temporary: Path, group: str, threads: int, sort_memory: str,
) -> None:
    """Convert FASTQ names, quality scores and pair state before writing query-name BAM."""
    if len(inputs) not in (1, 2):
        raise ValueError("Expected single-end FASTQ or two mate FASTQs")
    decoder = quality_decoder(fastq_quality_format(inputs))
    quality_table = bytes(decoder.get(value, 255) for value in range(256))
    if os.environ.get("NEXTNEOPI_UBAM_ENGINE", "native") == "native":
        from .native_ubam import try_paired_ubam

        if try_paired_ubam(inputs, output, temporary, group, threads, sort_memory, quality_table):
            return
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "RG": [{"ID": group, "SM": group, "LB": group, "PL": "ILLUMINA"}]}
    flags = (77, 141) if len(inputs) == 2 else (4,)
    record_header = pysam.AlignmentHeader.from_dict(header)
    with ExitStack() as stack:
        readers = [stack.enter_context(pysam.FastxFile(str(path))) for path in inputs]

        def records():
            for mates in zip_longest(*readers):
                if any(read is None for read in mates):
                    raise ValueError("Paired FASTQ files have different record counts")
                names = [query_name(read) for read in mates]
                if len(set(names)) != 1:
                    raise ValueError(f"Paired FASTQ names do not match: {names[0]} and {names[1]}")
                for read, flag in zip(mates, flags, strict=True):
                    if read.quality is None or len(read.quality) != len(read.sequence):
                        raise ValueError(f"Missing or incomplete FASTQ qualities for {names[0]}")
                    scores = read.quality.encode("ascii").translate(quality_table)
                    if b"\xff" in scores:
                        raise ValueError(f"FASTQ quality character outside the observed encoding in {names[0]}")
                    record = pysam.AlignedSegment(record_header)
                    record.query_name = names[0]
                    record.flag = flag
                    record.query_sequence = read.sequence
                    record.query_qualities = array("B", scores)
                    record.set_tag("RG", group)
                    yield record

        write_queryname_bam(records(), header, output, temporary, sort_memory, threads, record_program=False)
