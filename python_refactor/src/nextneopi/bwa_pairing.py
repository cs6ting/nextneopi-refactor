"""Estimate BWA-MEM insert distributions and choose paired alignment regions."""

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from math import erfc, log, sqrt

from .bwa_extension import local_match
from .bwa_primary import RankedRegion, Region, alignment_hash, mapping_quality, rank_regions
from .bwa_regions import ChainRegion, reduce_regions
from .bwa_seeds import FmIndex


_REVERSE_BASES = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True, slots=True)
class InsertDistribution:
    count: int = 0
    lower: int = 0
    upper: int = 0
    mean: float = 0.0
    deviation: float = 0.0
    usable: bool = False

    def contains(self, distance: int) -> bool:
        return self.usable and self.lower <= distance <= self.upper


@dataclass(frozen=True, slots=True)
class PairedHit:
    indices: tuple[int, int]
    score: int
    suboptimal_score: int
    close_alternatives: int


@dataclass(frozen=True, slots=True)
class PairDecision:
    indices: tuple[int | None, int | None]
    mapping_qualities: tuple[int, int]
    proper: bool
    single_hit_path: bool = False
    rankings: tuple[Sequence[RankedRegion], Sequence[RankedRegion]] | None = field(default=None, repr=False, compare=False)


def _infer_orientation(length: int, first: int, second: int) -> tuple[int, int]:
    opposite = (first >= length) != (second >= length)
    projected = 2 * length - 1 - second if opposite else second
    orientation = int(opposite) ^ (3 if projected <= first else 0)
    return orientation, abs(projected - first)


def _competitive_score(regions: Sequence[ChainRegion], min_seed_score: int) -> int:
    leader = regions[0].region
    for candidate in regions[1:]:
        region = candidate.region
        overlap = min(leader.query_end, region.query_end) - max(leader.query_start, region.query_start)
        span = min(leader.query_end - leader.query_start, region.query_end - region.query_start)
        if overlap > 0 and 2 * overlap >= span:
            return region.score
    return min_seed_score


def estimate_insert_sizes(pairs: Iterable[tuple[Sequence[ChainRegion], Sequence[ChainRegion]]],
                          reference_length: int, *, max_insert: int = 10_000,
                          min_seed_score: int = 19) -> tuple[InsertDistribution, ...]:
    """Estimate distributions in FF, FR, RF, RR order from sorted single-end regions."""
    summaries = ((summarize_end(first, min_seed_score), summarize_end(second, min_seed_score))
                 for first, second in pairs)
    return estimate_insert_summaries(summaries, reference_length, max_insert=max_insert)


def summarize_end(regions: Sequence[ChainRegion], min_seed_score: int = 19) -> tuple[int, int, int, int]:
    """Keep the single-end evidence needed by insert-distribution estimation."""
    if not regions:
        return -1, 0, 0, 0
    leader = regions[0]
    return leader.contig, leader.region.reference_start, leader.region.score, _competitive_score(regions, min_seed_score)


def estimate_insert_summaries(summaries: Iterable[tuple[tuple[int, int, int, int], tuple[int, int, int, int]]],
                              reference_length: int, *, max_insert: int = 10_000) -> tuple[InsertDistribution, ...]:
    """Fit the same four distributions from per-end evidence computed once per distinct read."""
    samples = [[], [], [], []]
    for (contig, start, score, sub), (mate_contig, mate_start, mate_score, mate_sub) in summaries:
        if contig < 0 or contig != mate_contig or sub > 0.8 * score or mate_sub > 0.8 * mate_score:
            continue
        orient, distance = _infer_orientation(reference_length, start, mate_start)
        if 0 < distance <= max_insert:
            samples[orient].append(distance)

    largest = max(map(len, samples))
    result = []
    for sizes in samples:
        count = len(sizes)
        if count < 10:
            result.append(InsertDistribution(count=count))
            continue
        sizes.sort()
        q1, q3 = (sizes[int(count * q + 0.499)] for q in (0.25, 0.75))
        spread = q3 - q1
        inliers = [value for value in sizes if max(1, q1 - 2 * spread) <= value <= q3 + 2 * spread]
        mean = sum(inliers) / len(inliers)
        deviation = sqrt(sum((value - mean) ** 2 for value in inliers) / len(inliers))
        lower = max(1, int(min(q1 - 3 * spread, mean - 4 * deviation) + 0.499))
        upper = int(max(q3 + 3 * spread, mean + 4 * deviation) + 0.499)
        result.append(InsertDistribution(count, lower, upper, mean, deviation, count >= 0.05 * largest))
    return tuple(result)


@dataclass(frozen=True, slots=True)
class _Hit:
    contig: int
    position: int
    reverse: bool
    read: int
    index: int
    score: int


def _pair_score(total_score: int, model: InsertDistribution, distance: int) -> int:
    if not model.deviation:
        return 0
    tail = erfc(abs((distance - model.mean) / model.deviation) * sqrt(0.5))
    return max(0, int(total_score + 0.721 * log(2 * tail) + 0.499)) if tail else 0


def _unique_pair_score(a: ChainRegion, b: ChainRegion, reference_length: int,
                       distributions: Sequence[InsertDistribution]) -> int | None:
    if a.contig != b.contig:
        return None
    first_position, second_position = a.region.reference_start, b.region.reference_start
    first_reverse, second_reverse = first_position >= reference_length, second_position >= reference_length
    first_coordinate = 2 * reference_length - 1 - first_position if first_reverse else first_position
    second_coordinate = 2 * reference_length - 1 - second_position if second_reverse else second_position
    if first_coordinate == second_coordinate:
        first_precedes = (a.region.score, first_reverse) <= (b.region.score, second_reverse)
    else:
        first_precedes = first_coordinate < second_coordinate
    orientation = 2 * first_reverse + second_reverse if first_precedes else 2 * second_reverse + first_reverse
    model = distributions[orientation]
    distance = abs(first_coordinate - second_coordinate)
    if not model.contains(distance):
        return None
    return _pair_score(a.region.score + b.region.score, model, distance)


def best_pair(first: Sequence[ChainRegion], second: Sequence[ChainRegion], reference_length: int,
              distributions: Sequence[InsertDistribution], pair_index: int) -> PairedHit | None:
    """Score all in-range pairs of ranked regions on the primary assembly."""
    if not first or not second:
        return None
    if len(first) == len(second) == 1:
        score = _unique_pair_score(first[0], second[0], reference_length, distributions)
        return PairedHit((0, 0), score, 0, 0) if score is not None else None
    hits = []
    for read, end in enumerate((first, second)):
        for index, item in enumerate(end):
            packed = item.region.reference_start
            reverse = packed >= reference_length
            coordinate = 2 * reference_length - 1 - packed if reverse else packed
            hits.append(_Hit(item.contig, coordinate, reverse, read, index, item.region.score))
    hits.sort(key=lambda hit: (hit.contig, hit.position, hit.score, hit.index, hit.reverse, hit.read))

    # The upstream tie-break uses a signed 32-bit shifted pair index.
    tie_seed = (pair_index << 8) & 0xFFFFFFFF
    if tie_seed & 0x80000000:
        tie_seed |= 0xFFFFFFFF00000000
    candidates = []
    previous: dict[tuple[int, bool], list[int]] = {}
    contig = None
    for right_index, right in enumerate(hits):
        if right.contig != contig:
            contig = right.contig
            previous.clear()
        for reverse in (False, True):
            model = distributions[2 * reverse + right.reverse]
            if not model.usable:
                continue
            for left_index in reversed(previous.get((1 - right.read, reverse), ())):
                left = hits[left_index]
                distance = right.position - left.position
                if distance > model.upper:
                    break
                if distance >= model.lower:
                    score = _pair_score(left.score + right.score, model, distance)
                    tie = alignment_hash(((left_index << 32) | right_index) ^ tie_seed) & 0xFFFFFFFF
                    candidates.append((score, tie, left_index, right_index))
        previous.setdefault((right.read, right.reverse), []).append(right_index)
    if not candidates:
        return None
    ordered = sorted(candidates)
    score, _, left, right = ordered[-1]
    a, b = hits[left], hits[right]
    indices = (a.index, b.index) if a.read == 0 else (b.index, a.index)
    runner_up = ordered[-2][0] if len(ordered) > 1 else 0
    close = sum(runner_up - candidate[0] <= 7 for candidate in ordered[:-1])
    return PairedHit(indices, score, runner_up, close)


def _usable_orientations(distributions: Sequence[InsertDistribution]) -> int:
    return sum(1 << i for i, model in enumerate(distributions) if model.usable)


def _rescue_windows(index: FmIndex, anchor: ChainRegion, query: str, existing: Sequence[ChainRegion],
                    distributions: Sequence[InsertDistribution], minimum: int,
                    needed: int, *, match_local=None) -> Iterable[ChainRegion | None]:
    start = anchor.region.reference_start
    length = index.length
    if not needed:
        return
    if needed in (2, 4):
        # A single opposite-strand model maps to one interval in packed coordinates.
        target = 2 * length - 1 - start
        if needed == 2:
            model = distributions[1]
            lower, upper = target - model.upper, target - max(1, model.lower)
        else:
            model = distributions[2]
            lower, upper = target + max(0, model.lower), target + model.upper
        if start < length:
            lower = max(length, lower)
        else:
            upper = min(length - 1, upper)
        for candidate in existing:
            if lower <= candidate.region.reference_start <= upper:
                return
    else:
        for candidate in existing:
            orientation, distance = _infer_orientation(length, start, candidate.region.reference_start)
            bit = 1 << orientation
            if needed & bit and distributions[orientation].contains(distance):
                needed ^= bit
                if not needed:
                    return

    query = query.upper()
    attempted = False
    for orientation, model in enumerate(distributions):
        if not needed & (1 << orientation):
            continue
        opposite = orientation in (1, 2)
        left, right = ((start + model.lower, start + model.upper) if orientation < 2
                       else (start - model.upper, start - model.lower))
        if opposite:
            left -= len(query)
        else:
            right += len(query)

        left, right = max(0, left), min(2 * length, right)
        if right <= left:
            if attempted:
                yield None
            continue
        reverse_reference = (left + right) // 2 >= length
        contig_start, contig_end = index.contig_bounds(anchor.contig, reverse_reference)
        if not contig_start <= (left + right) // 2 < contig_end:
            if attempted:
                yield None
            continue
        left, right = max(contig_start, left), min(contig_end, right)
        if right - left < minimum:
            if attempted:
                yield None
            continue

        attempted = True
        oriented = query.translate(_REVERSE_BASES)[::-1] if opposite else query
        scorer = local_match if match_local is None else match_local
        match = scorer(oriented, index.reference_slice(left, right), minimum=minimum)
        if match is None:
            yield None
            continue
        if opposite:
            q0, q1 = len(query) - match.query_end, len(query) - match.query_start
            r0, r1 = 2 * length - left - match.target_end, 2 * length - left - match.target_start
        else:
            q0, q1 = match.query_start, match.query_end
            r0, r1 = left + match.target_start, left + match.target_end
        region = Region(q0, q1, r0, r1, match.score, tandem_score=match.second_score)
        yield ChainRegion(region, anchor.contig, 0, 0, 0, min(q1 - q0, r1 - r0) // 2, alternate=anchor.alternate)


def rescue_mate(index: FmIndex, anchor: ChainRegion, query: str, existing: Sequence[ChainRegion],
                distributions: Sequence[InsertDistribution], *, minimum: int = 19) -> list[ChainRegion]:
    """Find candidate mate regions inside supported insert-size windows."""
    needed = _usable_orientations(distributions)
    return [region for region in _rescue_windows(index, anchor, query, existing, distributions, minimum, needed)
            if region is not None]


def rescue_pair(index: FmIndex, queries: tuple[str, str],
                regions: tuple[Sequence[ChainRegion], Sequence[ChainRegion]],
                distributions: Sequence[InsertDistribution], *, unpaired_penalty: int = 17,
                max_anchors: int = 50, match_local=None, reduce_large=None) -> tuple[list[ChainRegion], list[ChainRegion]]:
    """Try mate rescue from the original high-scoring anchors for both reads."""
    first, second = regions
    working = [list(first), list(second)]
    needed = _usable_orientations(distributions)
    if not needed:
        return working[0], working[1]
    if needed in (2, 4) and len(first) == len(second) == 1:
        start, mate_start = first[0].region.reference_start, second[0].region.reference_start
        orientation, distance = _infer_orientation(index.length, start, mate_start)
        # For opposite strands the orientation and distance are symmetric between mates.
        if needed == 1 << orientation and distributions[orientation].contains(distance):
            return working[0], working[1]
    # A failed rescue still triggers reduction. After observing a fixed
    # point, a second failed attempt on that exact immutable list of hits
    # cannot change either their order or any field. Keep this per mate,
    # and invalidate at every insertion, including a lower-ranked one.
    stable = [False, False]
    for read, anchors in enumerate(regions):
        if not anchors:
            continue
        mate = 1 - read
        threshold = anchors[0].region.score - unpaired_penalty
        for anchor in anchors[:max_anchors]:
            if anchor.region.score < threshold:
                break
            for rescued in _rescue_windows(index, anchor, queries[mate], working[mate], distributions, 19, needed,
                                           match_local=match_local):
                if rescued is None and stable[mate]:
                    continue
                if rescued is not None:
                    stable[mate] = False
                    score = rescued.region.score
                    position = next((i for i, hit in enumerate(working[mate]) if hit.region.score < score),
                                    len(working[mate]))
                    working[mate].insert(position, rescued)
                if len(working[mate]) > 1:
                    original = working[mate]
                    reducer = reduce_large if len(original) >= 32 and reduce_large is not None else reduce_regions
                    working[mate] = reducer(original)
                    stable[mate] = working[mate] == original
    return working[0], working[1]


def _paired_mapq(region: Region, single: int, paired: int) -> int:
    return min(max(single, min(paired, single + 40)), int(6.02 * (region.score - region.tandem_score) + 0.499))


def _decide_unique_pair(first: ChainRegion, second: ChainRegion, reference_length: int,
                        distributions: Sequence[InsertDistribution], min_output_score: int,
                        unpaired_penalty: int) -> PairDecision:
    a, b = first.region, second.region
    aq = mapping_quality(a, 0, a.close_hit_count)
    bq = mapping_quality(b, 0, b.close_hit_count)
    score = _unique_pair_score(first, second, reference_length, distributions)
    if score is not None and score > 0:
        solo = a.score + b.score - unpaired_penalty
        if score <= solo:
            return PairDecision((0, 0), (aq, bq), False, single_hit_path=True)
        quality = int(6.02 * (score - max(0, solo)) + 0.499)
        repeats = 0.5 * (a.repetitive_fraction + b.repetitive_fraction)
        quality = int(min(60, max(0, quality)) * (1 - repeats) + 0.499)
        return PairDecision((0, 0), (_paired_mapq(a, aq, quality), _paired_mapq(b, bq, quality)), True,
                            single_hit_path=True)

    a_passes, b_passes = a.score >= min_output_score, b.score >= min_output_score
    proper = False
    if a_passes and b_passes and first.contig == second.contig:
        orientation, distance = _infer_orientation(reference_length, a.reference_start, b.reference_start)
        proper = distributions[orientation].contains(distance)
    return PairDecision((0 if a_passes else None, 0 if b_passes else None),
                        (aq if a_passes else 0, bq if b_passes else 0), proper)


def decide_pair(first: Sequence[ChainRegion], second: Sequence[ChainRegion], reference_length: int,
                distributions: Sequence[InsertDistribution], pair_index: int, *,
                min_output_score: int = 30, unpaired_penalty: int = 17, keep_rankings: bool = False) -> PairDecision:
    """Choose the displayed pair using the primary assembly for the pairing search.

    Input is the final per-end candidate list after deduplication and optional mate rescue.
    Indices in the result refer to these input lists.
    Retain rankings when the record writer will use the same candidates and read indices.
    """
    if len(first) == len(second) == 1 and not (first[0].alternate or second[0].alternate):
        return _decide_unique_pair(first[0], second[0], reference_length, distributions,
                                   min_output_score, unpaired_penalty)
    ends = (first, second)
    rankings = tuple(rank_regions([item.region for item in end], 2 * pair_index + read,
                                  alternate=tuple(item.alternate for item in end))
                     for read, end in enumerate(ends))
    record_rankings = rankings if keep_rankings else None
    ordered = tuple([end[rank.input_index] for rank in ranked] for end, ranked in zip(ends, rankings, strict=True))
    counts = tuple(sum(not item.alternate for item in end) for end in ordered)
    candidate = best_pair(ordered[0][:counts[0]], ordered[1][:counts[1]], reference_length, distributions, pair_index)
    displayed = []
    for end, ranked, count in zip(ordered, rankings, counts, strict=True):
        if end and end[0].region.score >= min_output_score:
            displayed.append(ranked[0])
        elif 0 < count < len(end) and end[count].region.score >= min_output_score:
            displayed.append(ranked[count])
        else:
            displayed.append(None)
    pairable = candidate is not None and candidate.score > 0 and all(
        all(rank.secondary_to is not None or end[index].region.score < min_output_score
            for index, rank in enumerate(ranked[1:count], start=1))
        for end, ranked, count in zip(ordered, rankings, counts, strict=True))
    if pairable and candidate is not None:
        solo = sum(end[0].region.score for end in ordered) - unpaired_penalty
        if candidate.score > solo:
            quality = int(6.02 * (candidate.score - max(candidate.suboptimal_score, solo)) + 0.499)
            if candidate.close_alternatives:
                quality -= int(4.343 * log(candidate.close_alternatives + 1) + 0.499)
            repeats = 0.5 * sum(end[0].region.repetitive_fraction for end in ordered)
            quality = int(min(60, max(0, quality)) * (1 - repeats) + 0.499)
            picked = []
            for end, ranked, index in zip(ordered, rankings, candidate.indices, strict=True):
                rank = ranked[index]
                region = end[index].region
                competitor = (end[rank.secondary_to].region.score if rank.secondary_to is not None
                              else rank.suboptimal_score)
                single = mapping_quality(region, competitor, rank.close_hit_count)
                picked.append((rank.input_index, _paired_mapq(region, single, quality)))
            return PairDecision((picked[0][0], picked[1][0]), (picked[0][1], picked[1][1]), True,
                                single_hit_path=True, rankings=record_rankings)
        # A high-scoring candidate was found but pairing lost to the unpaired score.
        return PairDecision((rankings[0][0].input_index, rankings[1][0].input_index),
                            (rankings[0][0].mapq, rankings[1][0].mapq), False,
                            single_hit_path=True, rankings=record_rankings)

    proper = False
    if all(displayed) and first[displayed[0].input_index].contig == second[displayed[1].input_index].contig:
        orientation, distance = _infer_orientation(reference_length, ordered[0][0].region.reference_start,
                                                  ordered[1][0].region.reference_start)
        proper = distributions[orientation].contains(distance)
    return PairDecision(tuple(rank.input_index if rank is not None else None for rank in displayed),
                        tuple(rank.mapq if rank is not None else 0 for rank in displayed), proper, rankings=record_rankings)
