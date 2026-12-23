"""Read fixed-profile paired FASTQs before STAR's sequence-length checks."""

from dataclasses import dataclass
from gzip import GzipFile
from pathlib import Path

from pysam import FastxFile


@dataclass(frozen=True, slots=True)
class Read:
    name: str
    sequence: str
    quality: str | None
    comment: str | None


# STAR's readLoad removes controls from sequence lines before checking the
# quality length. FastxFile checks lengths while parsing, before that cleanup.
# Keep IUPAC letters for BAM, but do not let htslib turn digits into A/C/G/T.
_CONTROLS = bytes(range(32))
_BASES = bytes(c if c in b"=ACMGRSVTWYHKDBNacmgrsvtwyhkdbn" else ord("N") for c in range(256))


def _read_fastq(stream):
    while header := stream.readline():
        fields = header.split(None, 2)
        if not header.startswith(b"@") or len(fields[0]) < 2:
            raise ValueError("STAR requires a FASTQ read name beginning with @")
        sequence = stream.readline().translate(_BASES, _CONTROLS)
        if not sequence:
            raise ValueError("STAR requires a nonempty sequence for each mate")
        if not stream.readline().startswith(b"+"):
            raise ValueError("STAR requires a single sequence line followed by a FASTQ + line")
        quality = stream.readline().removesuffix(b"\n").removesuffix(b"\r")
        if len(quality) != len(sequence):
            raise ValueError("STAR FASTQ quality and sequence lengths differ")
        # processChunks reads only the second token for the Illumina filter.
        comment = fields[1].decode("utf-8") if len(fields) > 1 else None
        yield Read(fields[0][1:].decode("utf-8"), sequence.decode("ascii"), quality.decode("ascii"), comment)


def _open_reads(stack, path):
    source = stack.enter_context(Path(path).open("rb"))
    if source.peek(2).startswith(b"\x1f\x8b"):
        source = stack.enter_context(GzipFile(fileobj=source, mode="rb"))
    if source.peek(1).startswith(b">"):
        # Preserve the existing multiline FASTA path outside the FASTQ profiles.
        records = stack.enter_context(FastxFile(str(path), persist=False))
        return (Read(r.name, r.sequence, r.quality, r.comment) for r in records)
    return _read_fastq(source)


def paired_records(stack, reads):
    """Return immutable, input-ordered records for both direct and pooled mapping."""
    return zip(*(_open_reads(stack, path) for path in reads), strict=True)
