"""Aggregate Sequenza depth windows while retaining evidence at informative loci."""

from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path


def binned_rows(source: Iterable[str], width: int) -> Iterator[str]:
    fields = (line if line.startswith("chromosome\t") else line.rstrip("\r\n").split("\t") for line in source)
    return binned_field_rows(fields, width)


def binned_field_rows(source: Iterable[str | Sequence[str | int | float]], width: int) -> Iterator[str]:
    if width < 0:
        raise ValueError("The Sequenza window size must be nonnegative")

    current_chrom = None
    first = normal = tumor = total_ratio = total_gc = count = 0
    retained = []
    for fields in source:
        if isinstance(fields, str):
            yield fields
            continue
        chrom, position, _, normal_depth, tumor_depth, ratio, _, _, genotype, gc, _, _, alleles, _ = fields
        position = int(position)
        if genotype == "het" or alleles != ".":
            # The released binning command buffers the boundary row before closing the previous window.
            retained.append(fields)
        if count and (chrom != current_chrom or position - first > width):
            mean_gc = round(total_gc / count)
            yield _depth_row(current_chrom, first, normal, tumor, total_ratio, mean_gc, count)
            yield from _retained_rows(retained, mean_gc)
            normal = tumor = total_ratio = total_gc = count = 0
            retained.clear()
        if not count:
            current_chrom, first = chrom, position
        normal += int(normal_depth)
        tumor += int(tumor_depth)
        total_ratio += float(ratio)
        total_gc += float(gc)
        count += 1
    if count:
        mean_gc = round(total_gc / count)
        yield _depth_row(current_chrom, first, normal, tumor, total_ratio, mean_gc, count)
        yield from _retained_rows(retained, mean_gc)


def _depth_row(chrom: str, pos: int, normal: int, tumor: int, ratio: float, gc: int, count: int) -> str:
    return (f"{chrom}\t{pos}\tN\t{round(normal / count)}\t{round(tumor / count)}\t{round(ratio / count, 3)}"
            f"\t1.0\t0\thom\t{gc}\t{count}\tN\t.\t0\n")


def _retained_rows(rows: list[Sequence[str | int | float]], gc: int) -> Iterator[str]:
    for fields in rows:
        yield "\t".join(map(str, (*fields[:9], gc, *fields[10:]))) + "\n"


def write_seqz_binning(source: Path, output: Path, width: int = 50) -> None:
    with source.open(encoding="utf-8") as data, output.open("w", encoding="utf-8") as target:
        target.writelines(binned_rows(data, width))
