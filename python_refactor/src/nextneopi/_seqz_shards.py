"""Plan balanced Sequenza BAM intervals with boundaries in uncovered reference gaps."""

from bisect import bisect_left
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from contextlib import ExitStack
from heapq import heapreplace
from pathlib import Path
from struct import error as StructError, unpack_from

from pysam import AlignmentFile, FastaFile


_BAI_TILE = 16_384
_BAI_METADATA = 37_450
_BAI_MAX_TILES = 1 << 15
_BGZF_OFFSET_SHIFT = 16


def _bai_costs(bam: Path, reference_names: Sequence[str], lengths: Sequence[int],
               selected: set[str]) -> dict[str, tuple[int, ...]] | None:
    possible = (Path(f"{bam}.bai"), bam.with_suffix(".bai"))
    index = next((file for file in possible if file.is_file()), None)
    if index is None:
        return None
    try:
        data = index.read_bytes()
        if data[:4] != b"BAI\1" or unpack_from("<I", data, 4)[0] != len(reference_names):
            return None

        result = {}
        offset = 8
        for chrom, length in zip(reference_names, lengths, strict=True):
            bins, = unpack_from("<I", data, offset)
            offset += 4
            if bins > _BAI_METADATA + 1:
                return None
            limits = None
            for _ in range(bins):
                bin_number, chunks = unpack_from("<II", data, offset)
                offset += 8
                if bin_number == _BAI_METADATA and chunks == 2:
                    limits = unpack_from("<QQ", data, offset)
                offset += 16 * chunks
            intervals, = unpack_from("<I", data, offset)
            offset += 4
            tiles = (length + _BAI_TILE - 1) // _BAI_TILE
            if intervals > min(tiles, _BAI_MAX_TILES) or offset + 8 * intervals > len(data):
                return None
            if chrom in selected and limits is not None and intervals:
                offsets = unpack_from(f"<{intervals}Q", data, offset)
                first, last = (limit >> _BGZF_OFFSET_SHIFT for limit in limits)
                if first > last or any(offset > limits[1] for offset in offsets):
                    return None
                previous = first
                costs = []
                for item in offsets:
                    previous = max(previous, item >> _BGZF_OFFSET_SHIFT)
                    costs.append(previous - first)
                costs.extend([last - first] * (tiles + 1 - len(costs)))
                result[chrom] = tuple(costs)
            elif chrom in selected:
                result[chrom] = (0,) * (tiles + 1)
            offset += 8 * intervals
        return result if len(data) - offset in (0, 8) else None
    except (OSError, StructError):
        return None


def _split_targets(length: int, parts: int, costs: Sequence[int] | None) -> tuple[int, ...]:
    if not costs or not costs[-1] or len(costs) <= 2:
        return tuple(length * part // parts for part in range(1, parts))
    targets = []
    for part in range(1, parts):
        expected = costs[-1] * part / parts
        index = bisect_left(costs, expected)
        if index > 0 and expected - costs[index - 1] <= costs[index] - expected:
            index -= 1
        target = min(length - 1, index * _BAI_TILE)
        if target > 0 and (not targets or target > targets[-1]):
            targets.append(target)
    return tuple(targets)


def _nearest_uncovered(sources: Sequence[AlignmentFile], chrom: str, desired: int,
                       lower: int, upper: int, radius: int) -> int | None:
    start, stop = max(lower, desired - radius), min(upper, desired + radius + 1)
    if start >= stop:
        return None
    covered = []
    for source in sources:
        for read in source.fetch(chrom, start, stop):
            read_end = read.reference_end
            if read_end is not None and read_end > read.reference_start:
                covered.append((max(start, read.reference_start), min(stop, read_end)))
    candidates = []
    cursor = start
    for first, last in sorted(covered):
        if first > cursor:
            candidates.append(min(first - 1, max(cursor, desired)))
        cursor = max(cursor, last)
    if cursor < stop:
        candidates.append(min(stop - 1, max(cursor, desired)))
    return min(candidates, key=lambda coordinate: abs(coordinate - desired), default=None)


def _balance_parts(workload: Mapping[str, int], workers: int) -> dict[str, int]:
    """Refine the longest-first schedule using the same mapped counts as dispatch."""
    total = max(1, sum(workload.values()))
    parts = {c: max(1, (w * workers + total - 1) // total) for c, w in workload.items()}
    if workers <= 1 or len(parts) > 64 or workers > 256:
        return parts

    def predicted(split):
        loads = [0.0] * workers
        sizes = (w / split[c] for c, w in workload.items() for _ in range(split[c]))
        for size in sorted(sizes, reverse=True):
            heapreplace(loads, loads[0] + size)
        # Prefer the smallest amount of additional unbinned intermediate
        # data when several choices have the same projected tail.
        raw = sum(w for c, w in workload.items() if split[c] > 1)
        return max(loads), raw

    for _ in range(min(workers, len(parts))):
        prior, _ = predicted(parts)
        if not prior:
            break
        (score, _), key = min((predicted({**parts, c: n + 1}), c)
                              for c, n in parts.items() if workload[c])
        # Small theoretical gains can be lost to another FASTA and GC pass.
        if score >= 0.99 * prior:
            break
        parts[key] += 1
    return parts


def plan_seqz_shards(bams: Sequence[Path], reference: Path, contigs: Iterable[str], workers: int, *,
                     weights: Mapping[str, int] | None = None, gap_radius: int = 65_536, balance: bool = False
                     ) -> dict[str, tuple[tuple[int, int], ...]]:
    """Return zero-based half-open intervals in the requested contig order."""
    if not bams or workers < 1 or gap_radius < 0:
        raise ValueError("Sequenza shard planning requires BAMs, workers and a nonnegative gap radius")
    contigs = tuple(dict.fromkeys(contigs))
    if not contigs:
        return {}
    with FastaFile(str(reference)) as fasta:
        lengths = {chrom: fasta.get_reference_length(chrom) for chrom in contigs}
    if workers == 1:
        return {chrom: ((0, length),) for chrom, length in lengths.items()}

    with ExitStack() as resources:
        sources = [resources.enter_context(AlignmentFile(str(path), "rb", require_index=True)) for path in bams]
        for source in sources:
            if any(source.get_reference_length(chrom) != length for chrom, length in lengths.items()):
                raise ValueError("Sequenza BAM and FASTA contig lengths differ")
        requested = set(contigs)
        indices = [_bai_costs(Path(path), source.references, source.lengths, requested)
                   for path, source in zip(bams, sources, strict=True)]
        track = {}
        if all(index is not None for index in indices):
            track = {chrom: tuple(map(sum, zip(*(index[chrom] for index in indices), strict=True))) for chrom in contigs}
        estimated = {chrom: sums[-1] for chrom, sums in track.items()}
        if weights is None and not any(estimated.values()):
            estimated = Counter()
            for source in sources:
                estimated.update({stat.contig: stat.mapped for stat in source.get_index_statistics()})
        costs = estimated if weights is None else weights
        workload = {chrom: costs.get(chrom, 0) for chrom in contigs}
        if any(weight < 0 for weight in workload.values()):
            raise ValueError("Sequenza shard weights must be nonnegative")
        total = max(1, sum(workload.values()))

        refined = _balance_parts(workload, workers) if balance else {}
        plan = {}
        for chrom, length in lengths.items():
            default = max(1, (workload[chrom] * workers + total - 1) // total)
            parts = min(length, refined.get(chrom, default))
            boundaries = [0]
            for target in _split_targets(length, parts, track.get(chrom)):
                if target <= boundaries[-1]:
                    continue
                safe = _nearest_uncovered(sources, chrom, target, boundaries[-1] + 1, length, gap_radius)
                if safe is not None:
                    boundaries.append(safe)
            boundaries.append(length)
            plan[chrom] = tuple(zip(boundaries, boundaries[1:]))
        return plan
