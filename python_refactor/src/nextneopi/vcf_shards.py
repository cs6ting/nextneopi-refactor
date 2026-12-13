"""Merge coordinate-ordered VCF shards and normalize somatic sample columns."""

from collections.abc import Callable
from contextlib import ExitStack, contextmanager
from decimal import Decimal, ROUND_HALF_UP
from gzip import open as gzip_open
from heapq import merge
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TextIO

import pysam

from .genome_intervals import read_sequence_dictionary
from .rna_workflow import pack_vcf


@contextmanager
def publish_vcf(output: Path):
    with TemporaryDirectory(prefix=".vcf-", dir=output.parent) as temporary:
        plain = Path(temporary) / "result.vcf"
        yield plain
        if output.suffix == ".gz":
            packed = Path(temporary) / output.name
            pack_vcf(plain, packed)
            packed.replace(output)
            Path(f"{packed}.tbi").replace(Path(f"{output}.tbi"))
        else:
            plain.replace(output)


def ordered_records(source: TextIO, contig_order: dict[str, int], *, first_record: str = ""):
    previous = (-1, -1)
    for line in chain((first_record,), source):
        if not line or line.startswith("#"):
            continue
        contig, pos, _ = line.split("\t", 2)
        if contig not in contig_order:
            raise ValueError(f"{source.name}: unknown contig {contig}")
        position = (contig_order[contig], int(pos))
        if position < previous:
            raise ValueError(f"{source.name}: unordered VCF position {contig}:{pos}")
        previous = position
        yield position, line


def _read_header_text(source: TextIO) -> tuple[str, str]:
    header = []
    for line in source:
        if not line.startswith("#"):
            return "".join(header), line
        header.append(line)
    return "".join(header), ""


def merge_shards(inputs: list[Path] | tuple[Path, ...], output: Path, dictionary: Path | None = None,
                 *, gatk_format: bool = False) -> None:
    """Stream a k-way merge without dropping duplicate rows at shard boundaries."""
    if not inputs:
        raise ValueError("At least one VCF shard is required")
    with ExitStack() as stack:
        headers = {}
        sources = []
        for path in inputs:
            source = stack.enter_context((gzip_open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8"))
            header_text, first_record = _read_header_text(source)
            sources.append((source, first_record))
            if header_text not in headers:
                with pysam.VariantFile(str(path)) as indexed:
                    headers[header_text] = path, indexed.header.copy()
        _, first = next(iter(headers.values()))
        if dictionary is None:
            if not first.contigs:
                raise ValueError(f"{inputs[0]}: VCF has no contigs and no reference dictionary was supplied")
            lengths = {name: contig.length for name, contig in first.contigs.items()}
        else:
            _, lengths = read_sequence_dictionary(dictionary)
        contig_order = {name: index for index, name in enumerate(lengths)}
        header = pysam.VariantHeader()
        for name, length in lengths.items():
            if length is None:
                header.contigs.add(name)
            else:
                header.contigs.add(name, length=length)
        samples = list(first.samples)
        header.add_samples(samples)
        for path, current in headers.values():
            if list(current.samples) != samples:
                raise ValueError(f"{path}: VCF sample columns differ across shards")
            for name, contig in current.contigs.items():
                if name not in lengths or (contig.length and lengths[name] and contig.length != lengths[name]):
                    raise ValueError(f"{path}: incompatible sequence dictionary entry for {name}")
            for left, right in ((header.info, current.info), (header.formats, current.formats)):
                for key in set(left) & set(right):
                    if (left[key].type, left[key].number) != (right[key].type, right[key].number):
                        raise ValueError(f"{path}: incompatible declaration for {key}")
            header.merge(current)
        with publish_vcf(output) as plain, plain.open("w", encoding="utf-8") as destination:
            destination.write(str(header))
            streams = (ordered_records(source, contig_order, first_record=line) for source, line in sources)
            for _, line in merge(*streams, key=lambda row: row[0]):
                if gatk_format:
                    fields = line.split("\t", 8)
                    if fields[5] != ".":
                        quality = f"{Decimal(fields[5]).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP):f}"
                        fields[5] = quality.removesuffix(".00")
                    fields[7] = ";".join(sorted(fields[7].split(";")))
                    line = "\t".join(fields)
                destination.write(line.rstrip("\n") + "\n")


def rename_somatic_samples(source: Path, output: Path, case: str, *, filtered: bool, sort_info: bool = False,
                           format_record: Callable[[str], str] | None = None) -> None:
    """Preserve genotypes while renaming caller columns and optionally discarding filtered records."""
    names = {"TUMOR": f"{case}_tumor", "NORMAL": f"{case}_normal"}
    open_vcf = gzip_open if source.suffix == ".gz" else open
    with publish_vcf(output) as plain, open_vcf(source, "rt", encoding="utf-8") as stream, plain.open("w") as target:
        columns_seen = False
        for line in stream:
            if line.startswith("#CHROM\t"):
                fields = line.rstrip("\n").split("\t")
                labels = fields[9:]
                if set(labels) != set(names) or len(labels) != 2:
                    raise ValueError(f"{source}: expected two TUMOR and NORMAL sample columns")
                columns_seen = True
                target.write("\t".join([*fields[:9], *(names[name] for name in labels)]) + "\n")
            elif line.startswith("#") or not filtered or line.split("\t", 7)[6] in (".", "PASS"):
                if not line.startswith("#"):
                    if sort_info:
                        fields = line.split("\t", 8)
                        fields[7] = ";".join(sorted(fields[7].split(";")))
                        line = "\t".join(fields)
                    if format_record is not None:
                        line = format_record(line)
                target.write(line)
        if not columns_seen:
            raise ValueError(f"{source}: missing VCF column header")
