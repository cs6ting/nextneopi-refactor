"""Structural probes for supported sequencing and HLA input files."""

import gzip
from itertools import islice
from pathlib import Path
import re
import zlib


FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
FIRST_RECORD_LIMIT = 1_048_576


class UploadError(ValueError):
    """A file or form does not meet sequencing input requirements."""


def read_suffix(path: Path, label: str) -> str:
    """Identify the read container from its signature for subsequent validation."""
    with path.open("rb") as source:
        signature = source.read(4)
    if signature.startswith(b"\x1f\x8b"):
        try:
            with gzip.open(path, "rb") as source:
                signature = source.read(4)
        except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
            raise UploadError(f"{label} 的 gzip 文件无法读取。") from exc
        if signature == b"BAM\x01":
            return ".bam"
        if signature.startswith(b"@"):
            return ".fastq.gz"
    elif signature.startswith(b"@"):
        return ".fastq"
    raise UploadError(f"无法识别{label}的格式，请提供 FASTQ（可用 gzip 压缩）或 BAM。")


def check_fastq(path: Path, label: str) -> None:
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    try:
        with opener(path, "rb") as source:
            limit = FIRST_RECORD_LIMIT
            header = source.readline(limit)
            limit -= len(header)
            if not header.startswith(b"@") or not header.strip()[1:]:
                raise UploadError(f"{label} 的首条 FASTQ 读段缺少标题。")
            bases = 0
            while line := source.readline(limit):
                limit -= len(line)
                if line.startswith(b"+"):
                    break
                bases += len(line.rstrip(b"\r\n"))
            else:
                raise UploadError(f"{label} 的首条 FASTQ 读段缺少分隔行。")
            qualities = 0
            while qualities < bases and (line := source.readline(limit)):
                limit -= len(line)
                qualities += len(line.rstrip(b"\r\n"))
            if not limit or not bases or qualities != bases:
                raise UploadError(f"{label} 的首条 FASTQ 读段不完整。")
    except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
        raise UploadError(f"{label} 不是有效的 gzip 压缩文件。") from exc


def bam_layout(path: Path) -> str:
    from pysam import AlignmentFile

    try:
        with gzip.open(path, "rb") as signature:
            if signature.read(4) != b"BAM\x01":
                raise UploadError(f"{path.name} 不是 BAM 文件。")
        with AlignmentFile(str(path), "rb", check_sq=False) as stream:
            if not stream.is_bam:
                raise UploadError(f"{path.name} 不是 BAM 文件。")
            records = stream.fetch(until_eof=True)
            first = next(records, None)
            if first is None:
                raise UploadError(f"{path.name} 没有测序读段。")
            return "paired" if first.is_paired or any(read.is_paired for read in islice(records, 9_999)) else "single"
    except UploadError:
        raise
    except (OSError, ValueError, EOFError, zlib.error) as exc:
        raise UploadError(f"无法读取 BAM {path.name}。") from exc


HLA_UNIT = r"(?:HLA-)?[A-Z][A-Z0-9]*\*\d{2,3}(?::\d{2,3}){1,3}[A-Z]?"
HLA_LINE = re.compile(rf"{HLA_UNIT}(?:-{HLA_UNIT})?")


def hla_lines(path: Path) -> tuple[str, ...]:
    if path.stat().st_size > FIRST_RECORD_LIMIT:
        raise UploadError("HLA 分型文件应为每行一个等位基因的文本列表。")
    try:
        entries = tuple(line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines() if line.strip())
    except UnicodeError as exc:
        raise UploadError("HLA 分型文件必须为 UTF-8 文本。") from exc
    if not entries or any(not HLA_LINE.fullmatch(line) for line in entries):
        raise UploadError("HLA 文件应每行填写一种型别，例如 HLA-A*02:01。")
    return tuple(dict.fromkeys(entries))


