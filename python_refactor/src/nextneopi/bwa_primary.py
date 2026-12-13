"""Rank BWA-MEM candidate regions across primary and alternate contigs."""

from dataclasses import dataclass, field
from math import log


@dataclass(frozen=True, slots=True)
class Region:
    query_start: int
    query_end: int
    reference_start: int
    reference_end: int
    score: int
    tandem_score: int = 0
    repetitive_fraction: float = 0.0
    close_hit_count: int = 0


@dataclass(frozen=True, slots=True)
class RankedRegion:
    input_index: int
    secondary_to: int | None
    suboptimal_score: int
    close_hit_count: int
    mapq: int
    secondary_all: int | None = field(default=None, compare=False)
    alternate_score: int = 0


def alignment_hash(value: int) -> int:
    mask = (1 << 64) - 1
    value = (value + ~(value << 32)) & mask
    value ^= value >> 22
    value = (value + ~(value << 13)) & mask
    value ^= value >> 8
    value = (value + (value << 3)) & mask
    value ^= value >> 15
    value = (value + ~(value << 27)) & mask
    return value ^ (value >> 31)


def mapping_quality(region: Region, suboptimal_score: int, close_hit_count: int) -> int:
    competitor = max(suboptimal_score or 19, region.tandem_score)
    if competitor >= region.score:
        return 0
    length = max(region.query_end - region.query_start, region.reference_end - region.reference_start)
    identity = 1 - (length - region.score) / 5 / length
    length_scale = 1.0 if length < 50 else 3 / log(length)
    quality = int(6.02 * (region.score - competitor) * (length_scale * identity * identity) ** 2 + .499)
    if close_hit_count:
        quality -= int(4.343 * log(close_hit_count + 1) + .499)
    return int(min(60, max(0, quality)) * (1 - region.repetitive_fraction) + .499)


def rank_regions(regions: list[Region], read_index: int, *, alternate: tuple[bool, ...] = ()) -> list[RankedRegion]:
    """Rank against all hits, then rank primary-assembly hits independently."""
    if len(regions) == 1:
        region, = regions
        count = region.close_hit_count
        return [RankedRegion(0, None, 0, count, mapping_quality(region, 0, count))]
    if not alternate or not any(alternate):
        order = sorted(range(len(regions)), key=lambda i: (-regions[i].score, alignment_hash(read_index + i)))
        parents = [None] * len(order)
        suboptimal = [0] * len(order)
        close = [regions[i].close_hit_count for i in order]
        _mark_overlaps(regions, order, alternate, parents, suboptimal, close, len(order))
        return _ranked(regions, order, parents, suboptimal, close, parents, [0] * len(order))

    hashes = [alignment_hash(read_index + i) for i in range(len(regions))]
    order = sorted(range(len(regions)), key=lambda i: (-regions[i].score, alternate[i], hashes[i]))
    parents = [None] * len(order)
    suboptimal = [0] * len(order)
    close = [regions[i].close_hit_count for i in order]
    _mark_overlaps(regions, order, alternate, parents, suboptimal, close, len(order))
    primary_count = len(order) - sum(alternate)
    if not primary_count:
        return _ranked(regions, order, parents, suboptimal, close, parents, [0] * len(order))

    rank_by_assembly = sorted(range(len(order)), key=lambda j: alternate[order[j]])
    moved = {before: after for after, before in enumerate(rank_by_assembly)}
    all_parents = [moved[parents[j]] if parents[j] is not None else None for j in rank_by_assembly]
    order = [order[j] for j in rank_by_assembly]
    alt_scores = [regions[order[parent]].score if j < primary_count and parent is not None and parent >= primary_count else 0
                  for j, parent in enumerate(all_parents)]
    parents = [None] * primary_count + all_parents[primary_count:]
    suboptimal = [0] * primary_count + [suboptimal[j] for j in rank_by_assembly[primary_count:]]
    close = [close[j] for j in rank_by_assembly]
    _mark_overlaps(regions, order, alternate, parents, suboptimal, close, primary_count)
    return _ranked(regions, order, parents, suboptimal, close, all_parents, alt_scores)


def _ranked(regions, order, parents, suboptimal, close, all_parents, alternate_scores):
    return [RankedRegion(index, parent, sub, count, mapping_quality(regions[index], sub, count) if parent is None else 0,
                         all_parent, alternate_score)
            for index, parent, sub, count, all_parent, alternate_score in zip(
                order, parents, suboptimal, close, all_parents, alternate_scores, strict=True)]


def _mark_overlaps(regions, order, alternate, parents, suboptimal, close, limit):
    primary = []
    for rank in range(limit):
        index = order[rank]
        region = regions[index]
        for parent_rank in primary:
            parent = regions[order[parent_rank]]
            overlap = min(parent.query_end, region.query_end) - max(parent.query_start, region.query_start)
            shorter = min(parent.query_end - parent.query_start, region.query_end - region.query_start)
            if overlap > 0 and 2 * overlap >= shorter:
                parents[rank] = parent_rank
                if suboptimal[parent_rank] == 0:
                    suboptimal[parent_rank] = region.score
                if parent.score - region.score <= 7 and (not alternate or alternate[order[parent_rank]] or not alternate[index]):
                    close[parent_rank] += 1
                break
        else:
            primary.append(rank)
