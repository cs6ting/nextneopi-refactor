"""Prepare and partition the reference intervals used by the DNA and RNA workflows."""

from collections.abc import Iterable, Iterator
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import pysam


Interval = tuple[str, int, int]
_CANONICAL = re.compile(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)")
_NO_CALLS = re.compile(r"[Nn.]+")
_FASTA_CHUNK = 1 << 20


def read_sequence_dictionary(path: Path) -> tuple[list[str], dict[str, int]]:
    headers, lengths = [], {}
    with path.open() as source:
        for line in source:
            if not line.startswith("@"):
                break
            if line.startswith("@SQ\t"):
                tags = dict(field.split(":", 1) for field in line.rstrip("\n").split("\t")[1:])
                contig = tags.pop("SN")
                length = int(tags.pop("LN"))
                if contig in lengths or length <= 0:
                    raise ValueError(f"{path}: invalid sequence entry for {contig}")
                lengths[contig] = length
                headers.append("\t".join(["@SQ", f"SN:{contig}", f"LN:{length}",
                                           *(f"{tag}:{value}" for tag, value in tags.items())]))
    if not lengths:
        raise ValueError(f"{path}: missing sequence entries")
    return headers, lengths


def load_targets(path: Path, lengths: dict[str, int], *, join_adjacent: bool = False) -> list[Interval]:
    """Load one-based inclusive targets, folding overlaps and optionally joining adjacent targets."""
    order = {contig: rank for rank, contig in enumerate(lengths)}
    intervals = []
    with path.open() as source:
        for number, line in enumerate(source, start=1):
            if not line.strip() or line.startswith("@"):
                continue
            contig, first, last, *_ = line.split()
            start, end = int(first), int(last)
            if not 1 <= start <= end <= lengths.get(contig, 0):
                raise ValueError(f"{path}:{number}: interval outside the reference")
            intervals.append((order[contig], start, end, contig))

    merged: list[Interval] = []
    for _, start, end, contig in sorted(intervals):
        if merged and contig == merged[-1][0] and start <= merged[-1][2] + join_adjacent:
            _, left, right = merged[-1]
            merged[-1] = contig, left, max(end, right)
        else:
            merged.append((contig, start, end))
    return merged


def pad_targets(intervals: list[Interval], lengths: dict[str, int], padding: int) -> list[Interval]:
    if padding < 0:
        raise ValueError("Padding must be nonnegative")
    padded = [(contig, max(1, start - padding), min(lengths[contig], end + padding))
              for contig, start, end in intervals]
    for index, ((contig, _, previous_end), (next_contig, next_start, _)) in enumerate(
        zip(intervals, intervals[1:])
    ):
        _, left, end = padded[index]
        _, start, right = padded[index + 1]
        if contig == next_contig and end >= start:
            cut = (previous_end + next_start) // 2
            padded[index] = contig, left, cut
            padded[index + 1] = contig, cut + 1, right
    return padded


def no_call_runs(reference: pysam.FastaFile, contig: str, length: int, *,
                 pattern: re.Pattern[str] = _NO_CALLS) -> Iterator[tuple[int, int]]:
    """Yield zero-based half-open runs, including runs crossing read chunks."""
    pending = None
    for offset in range(0, length, _FASTA_CHUNK):
        bases = reference.fetch(contig, offset, min(length, offset + _FASTA_CHUNK))
        for block in pattern.finditer(bases):
            start, end = offset + block.start(), offset + block.end()
            if pending is not None:
                if start == pending[1]:
                    start = pending[0]
                else:
                    yield pending
            pending = start, end
        if pending is not None and pending[1] < offset + len(bases):
            yield pending
            pending = None
    if pending is not None:
        yield pending


def callable_regions(reference: pysam.FastaFile, lengths: dict[str, int]) -> Iterator[Interval]:
    for contig, length in lengths.items():
        if not _CANONICAL.fullmatch(contig):
            continue
        cursor = 0
        for start, end in no_call_runs(reference, contig, length):
            # Picard tolerates one unknown base between two called blocks.
            if end - start == 1 and start > 0 and end < length:
                continue
            if start > cursor:
                yield contig, cursor + 1, start
            cursor = end
        if cursor < length:
            yield contig, cursor + 1, length


def write_intervals(
    output: Path, headers: list[str], intervals: Iterable[Interval], *, sorted_header: bool, name: str,
) -> None:
    with TemporaryDirectory(prefix=".intervals-", dir=output.parent) as temporary:
        staged = Path(temporary) / output.name
        with staged.open("w", encoding="utf-8") as handle:
            handle.write("@HD\tVN:1.6" + ("\tSO:coordinate" if sorted_header else "") + "\n")
            handle.write("\n".join(headers) + "\n")
            for contig, start, end in intervals:
                handle.write(f"{contig}\t{start}\t{end}\t+\t{name}\n")
        staged.replace(output)


def prepare_intervals(fasta: Path, output: Path, targets: Path | None, padding: int) -> None:
    headers, lengths = read_sequence_dictionary(fasta.with_suffix(".dict"))
    with pysam.FastaFile(fasta) as reference:
        if dict(zip(reference.references, reference.lengths, strict=True)) != lengths:
            raise ValueError(f"{fasta}: FASTA index and sequence dictionary disagree")
        if targets is None:
            write_intervals(output, headers, callable_regions(reference, lengths),
                            sorted_header=True, name="ACGTmer")
        else:
            padded = pad_targets(load_targets(targets, lengths), lengths, padding)
            retained = ((contig, start, end) for contig, start, end in padded
                        if reference.fetch(contig, start - 1, end).strip("Nn"))
            write_intervals(output, headers, retained, sorted_header=False, name=".")


def scatter_intervals(intervals: list[Interval], count: int) -> Iterator[list[Interval]]:
    """Balance total bases while keeping intervals intact, allowing overflow for large tails."""
    if count < 1:
        raise ValueError("Scatter count must be positive")
    if not intervals:
        return
    weights = [end - start + 1 for _, start, end in intervals]
    remaining = sum(weights)
    ideal = max(remaining // count, max(weights))
    first, current = 0, 0
    for index, weight in enumerate(weights):
        if count > 1 and current + weight > ideal and ideal * (count - 1) >= remaining - current:
            yield intervals[first:index]
            remaining -= current
            first, current = index, 0
            count -= 1
        current += weight
    yield intervals[first:]


def split_intervals(fasta: Path, targets: Path, count: int, output: Path) -> None:
    headers, lengths = read_sequence_dictionary(fasta.with_suffix(".dict"))
    intervals = load_targets(targets, lengths)
    output.mkdir(parents=True, exist_ok=True)
    digits = max(4, len(str(count - 1)))
    for index, shard in enumerate(scatter_intervals(intervals, count)):
        write_intervals(output / f"{index:0{digits}d}-scattered.interval_list", headers, shard,
                        sorted_header=True, name=".")
