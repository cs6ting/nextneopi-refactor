"""Convert paired pileup columns and reference GC intervals into Sequenza site records."""

import argparse
from collections.abc import Iterable, Iterator, Sequence
from contextlib import ExitStack
from functools import lru_cache
from gzip import open as gzip_open
from itertools import chain
from pathlib import Path
import re

from .seqz_binning import binned_field_rows


BASES = "ACGT"
BASE_INDEX = {base: index for index, base in enumerate(BASES)}
READ_MARKERS = re.compile(r"\^.|\$")
_GC_SECTION = b"\nvariableStep"
Site = tuple[str | int | float, ...]
SampleCounts = tuple[int, Sequence[int], Sequence[int]]
PileupCounts = tuple[str, int, str, tuple[SampleCounts, ...]]
HEADER = ("chromosome\tposition\tbase.ref\tdepth.normal\tdepth.tumor\tdepth.ratio\tAf\tBf\tzygosity.normal\t"
          "GC.percent\tgood.reads\tAB.normal\tAB.tumor\ttumor.strand\n")


@lru_cache(maxsize=16)
def _low_quality(cutoff: int):
    return re.compile(f"[\\x00-{re.escape(chr(cutoff - 1))}]") if cutoff else re.compile(r"(?!)")


def pileup_bases(text: str, qualities: str, reference: str, minimum: int) -> tuple[list[int], list[int]]:
    cutoff = minimum + 33
    if "+" not in text and "-" not in text and _low_quality(cutoff).search(qualities) is None:
        if "^" in text or "$" in text:
            text = READ_MARKERS.sub("", text)
        same_forward, same_reverse = text.count("."), text.count(",")
        index = BASE_INDEX.get(reference)
        if index is not None and same_forward + same_reverse == len(text):
            counts, forward = [0] * 4, [0] * 4
        else:
            forward = [text.count(base) for base in BASES]
            counts = [forward[i] + text.count(base) for i, base in enumerate("acgt")]
        if index is not None:
            counts[index] += same_forward + same_reverse
            forward[index] += same_forward
        return counts, forward
    counts, forward = [0] * 4, [0] * 4
    position = quality = 0
    while position < len(text):
        letter = text[position]
        position += 1
        if letter == "^":
            position += 1
            continue
        if letter == "$":
            continue
        if letter in "+-":
            digits = position
            while position < len(text) and text[position].isdigit():
                position += 1
            position += int(text[digits:position])
            continue
        base = reference if letter in ".," else letter.upper()
        index = BASE_INDEX.get(base)
        if index is not None and ord(qualities[quality]) >= cutoff:
            counts[index] += 1
            forward[index] += letter == "." or letter.isupper()
        quality += 1
    return counts, forward


def _site(fields: list[str], gc: str, minimum_quality: int, minimum_combined_depth: int) -> Site | None:
    contig, position, reference, normal_depth, normal_bases, normal_qualities, tumor_depth, tumor_bases, tumor_qualities = fields
    normal_depth, tumor_depth = int(normal_depth), int(tumor_depth)
    if not normal_depth or not tumor_depth or normal_depth + tumor_depth < minimum_combined_depth:
        return None
    reference = reference.upper()
    normal, _ = pileup_bases(normal_bases, normal_qualities, reference, minimum_quality)
    tumor, forward = pileup_bases(tumor_bases, tumor_qualities, reference, minimum_quality)
    return _site_from_counts(contig, position, reference, normal_depth, tumor_depth, normal, tumor, forward, gc)


def _counted_site(row: PileupCounts, gc: str, minimum_combined_depth: int) -> Site | None:
    contig, position, reference, samples = row
    (normal_depth, normal, _), (tumor_depth, tumor, forward) = samples
    if not normal_depth or not tumor_depth or normal_depth + tumor_depth < minimum_combined_depth:
        return None
    return _site_from_counts(contig, position, reference.upper(), normal_depth, tumor_depth, normal, tumor, forward, gc)


def _site_from_counts(contig: str, position: int | str, reference: str, normal_depth: int, tumor_depth: int,
                      normal: Sequence[int], tumor: Sequence[int], forward: Sequence[int], gc: str) -> Site | None:
    n_total, t_total = sum(normal), sum(tumor)
    if not n_total or not t_total:
        return None

    ratio = tumor_depth / normal_depth
    index = BASE_INDEX.get(reference)
    if index is not None and normal[index] == n_total and tumor[index] == t_total:
        return (contig, position, reference, normal_depth, tumor_depth, round(ratio, 3),
                1.0, 0, "hom", gc, t_total, reference, ".", "0")

    first, second, *_ = sorted(range(4), key=normal.__getitem__, reverse=True)
    primary, alternate = normal[first] / n_total, normal[second] / n_total
    if primary < 0.9 and alternate >= 0.25:
        if tumor[first] < tumor[second]:
            first, second = second, first
        af, bf = round(tumor[first] / t_total, 3), round(tumor[second] / t_total, 3)
        data = (f"{ratio:.3f}", af, bf, "het", gc, t_total, BASES[first] + BASES[second], ".", "0")
    else:
        novel = [index for index, count in enumerate(tumor) if count and normal[index] == 0]
        novel_bases = ":".join(f"{BASES[i]}{round(tumor[i] / t_total, 3)}" for i in novel)
        novel_strand = ":".join(f"{BASES[i]}{round(forward[i] / tumor[i], 3)}" for i in novel)
        data = (round(ratio, 3), round(tumor[first] / t_total, 3), 0, "hom", gc, t_total, BASES[first],
                novel_bases or ".", novel_strand or "0")
    return contig, position, reference, normal_depth, tumor_depth, *data


def gc_intervals(source: Iterable[str], contig: str) -> Iterator[tuple[int, int, str]]:
    selected = False
    for line in source:
        if line.startswith("variableStep"):
            options = dict(part.split("=", 1) for part in line.split()[1:])
            if selected and options["chrom"] != contig:
                return
            selected = options["chrom"] == contig
            span = int(options["span"])
        elif selected:
            start, value = line.strip().split("\t", 1)
            start = int(start)
            yield start, start + span, value


def _gc_blocks(source) -> Iterator[bytes]:
    carry = b""
    for block in iter(lambda: source.read(1024 * 1024), b""):
        pending = carry + block
        boundary = pending.rfind(b"\n") + 1
        if boundary:
            yield pending[:boundary]
        carry = pending[boundary:]
    if carry:
        yield carry


def _gc_headers(block: bytes) -> Iterator[tuple[int, bytes]]:
    newline = -1 if block.startswith(_GC_SECTION[1:]) else block.find(_GC_SECTION)
    if newline < 0 and not block.startswith(_GC_SECTION[1:]):
        return
    begin = newline + 1
    while begin < len(block):
        end = block.find(b"\n", begin)
        if end < 0:
            end = len(block)
        options = block[begin:end].split()
        if options[0] == _GC_SECTION[1:]:
            chrom = next((field[6:] for field in options[1:] if field.startswith(b"chrom=")), b"")
            yield begin, chrom
        newline = block.find(_GC_SECTION, end)
        if newline < 0:
            break
        begin = newline + 1


def _gc_section_lines(source, contig: str) -> Iterator[str]:
    """Skip earlier WIG sections in blocks while retaining complete header and data lines."""
    target = contig.encode()
    blocks = _gc_blocks(source)
    for block in blocks:
        for start, chrom in _gc_headers(block):
            if chrom == target:
                yield from (line.decode() for line in block[start:].splitlines(keepends=True))
                for following in blocks:
                    yield from (line.decode() for line in following.splitlines(keepends=True))
                return


def partition_gc_wig(source: Path, directory: Path, wanted: Iterable[str]) -> dict[str, Path]:
    """Copy requested GC sections byte for byte, decompressing the WIG only once."""
    requested = {contig.encode(): contig for contig in wanted}
    if not requested:
        return {}
    directory.mkdir(parents=True, exist_ok=True)
    paths = {}
    target = None
    current = None
    with gzip_open(source, "rb") if source.suffix == ".gz" else source.open("rb") as track:
        try:
            for block in _gc_blocks(track):
                cursor = 0
                for start, chrom in _gc_headers(block):
                    if chrom == current:
                        continue
                    if target is not None:
                        target.write(block[cursor:start])
                        target.close()
                        target = None
                    if chrom in requested and (name := requested[chrom]) not in paths:
                        path = directory / f"gc-{len(paths)}.wig"
                        target = path.open("wb")
                        paths[name] = path
                    elif len(paths) == len(requested):
                        return paths
                    current, cursor = chrom, start
                if target is not None:
                    target.write(block[cursor:])
        finally:
            if target is not None:
                target.close()
    return paths


def seqz_rows(pileup: Iterable[str], gc: Iterator[tuple[int, int, str]], *,
              minimum_quality: int = 20, minimum_combined_depth: int = 20) -> Iterator[str]:
    fields = (line.rstrip("\r\n").split("\t") for line in pileup)
    return _seqz_text_rows(_seqz_field_rows(fields, gc, minimum_quality, minimum_combined_depth))


def _seqz_field_rows(pileup: Iterable[list[str] | PileupCounts], gc: Iterator[tuple[int, int, str]],
                     minimum_quality: int, minimum_combined_depth: int, *, counts: bool = False) -> Iterator[str | Site]:
    yield HEADER
    pileup = iter(pileup)
    first = next(pileup, None)
    if first is None:
        return
    interval = next(gc, None)
    for fields in chain((first,), pileup):
        position = int(fields[1])
        while interval is not None and interval[1] <= position:
            interval = next(gc, None)
        if interval is None:
            break
        if position >= interval[0]:
            site = (_counted_site(fields, interval[2], minimum_combined_depth) if counts
                    else _site(fields, interval[2], minimum_quality, minimum_combined_depth))
            if site is not None:
                yield site


def _seqz_text_rows(rows: Iterable[str | Site]) -> Iterator[str]:
    for row in rows:
        yield row if isinstance(row, str) else "\t".join(map(str, row)) + "\n"


def write_seqz_sites(pileup: Path, gc: Path, contig: str, output: Path, *, bin_width: int | None = None) -> None:
    with pileup.open(encoding="utf-8") as bases:
        fields = (line.rstrip("\r\n").split("\t") for line in bases)
        write_seqz_fields(fields, gc, contig, output, bin_width=bin_width)


def write_seqz_fields(pileup: Iterable[list[str]], gc: Path, contig: str, output: Path, *,
                      bin_width: int | None = None) -> None:
    _write_seqz(pileup, gc, contig, output, bin_width=bin_width, counts=False)


def write_seqz_counts(pileup: Iterable[PileupCounts], gc: Path, contig: str, output: Path, *,
                      bin_width: int | None = None) -> None:
    """Accumulate Sequenza sites from pre-counted normal and tumor observations."""
    _write_seqz(pileup, gc, contig, output, bin_width=bin_width, counts=True)


def _write_seqz(pileup: Iterable[list[str] | PileupCounts], gc: Path, contig: str, output: Path, *,
                bin_width: int | None, counts: bool) -> None:
    with ExitStack() as stack:
        reference = stack.enter_context(gzip_open(gc, "rb") if gc.suffix == ".gz" else gc.open("rb"))
        target = stack.enter_context(output.open("w", encoding="utf-8"))
        rows = _seqz_field_rows(pileup, gc_intervals(_gc_section_lines(reference, contig), contig), 20, 20,
                                counts=counts)
        target.writelines(_seqz_text_rows(rows) if bin_width is None else binned_field_rows(rows, bin_width))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pileup", type=Path)
    parser.add_argument("gc", type=Path)
    parser.add_argument("contig")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_seqz_sites(args.pileup, args.gc, args.contig, args.output)


if __name__ == "__main__":
    main()
