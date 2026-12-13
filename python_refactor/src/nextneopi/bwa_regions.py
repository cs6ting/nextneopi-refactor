"""Construct seed-anchored BWA-MEM alignment regions on the packed reference."""

from dataclasses import dataclass, replace
from struct import Struct

import numpy as np

from .bwa_chaining import Chain, ChainSeed, chain_seeds, filter_chains, sort_bwa_keys
from .bwa_extension import Extension, extend_seed, fixed_window_alignment
from .bwa_primary import Region
from .bwa_seeds import FmIndex, njit


_DEFAULT_BAND = 100


@dataclass(frozen=True, slots=True)
class ChainRegion:
    region: Region
    contig: int
    true_score: int
    bandwidth: int
    seed_length: int
    seed_coverage: int
    components: int = 0
    alternate: bool = False


REGION_RECORD = Struct("<iiqqiidiiiiiii?")


def encode_regions(regions: list[ChainRegion]) -> bytes:
    """Pack the candidate list used between alignment workers and pairing."""
    return b"".join(REGION_RECORD.pack(item.region.query_start, item.region.query_end,
                                        item.region.reference_start, item.region.reference_end,
                                        item.region.score, item.region.tandem_score, item.region.repetitive_fraction,
                                        item.region.close_hit_count, item.contig, item.true_score,
                                        item.bandwidth, item.seed_length, item.seed_coverage, item.components, item.alternate)
                    for item in regions)


def _maximum_gap(length: int, band: int) -> int:
    return min(max(1, length - 5), 2 * band)


def _fetch_bounds(index: FmIndex, chain: Chain, query_length: int, band: int) -> tuple[int, int]:
    start, stop = index.contig_bounds(chain.rid, chain.seeds[0].reference >= index.length)
    enough_left = (seed.reference - seed.query - _maximum_gap(seed.query, band) for seed in chain.seeds)
    enough_right = (seed.reference - seed.query + query_length + _maximum_gap(
        query_length - seed.query - seed.length, band) for seed in chain.seeds)
    return max(start, min(enough_left)), min(stop, max(enough_right))


def _contains(region: Region, seed: ChainSeed) -> bool:
    return (region.query_start <= seed.query and seed.query + seed.length <= region.query_end
            and region.reference_start <= seed.reference and seed.reference + seed.length <= region.reference_end)


def _redundant(seed: ChainSeed, extensions: list[ChainRegion], length: int, width: int) -> bool:
    q0, r0, seed_length = seed.query, seed.reference, seed.length
    q1, r1, score_slack = q0 + seed_length, r0 + seed_length, 0.1 * length
    for known in extensions:
        region = known.region
        if (not (region.query_start <= q0 and q1 <= region.query_end
                 and region.reference_start <= r0 and r1 <= region.reference_end)
                or seed_length - known.seed_length > score_slack):
            continue
        q, r = q0 - region.query_start, r0 - region.reference_start
        if abs(q - r) < min(known.bandwidth, _maximum_gap(min(q, r), width)):
            return True
        q, r = region.query_end - q1, region.reference_end - r1
        if abs(q - r) < min(known.bandwidth, _maximum_gap(min(q, r), width)):
            return True
    return False


def _competes(seed: ChainSeed, other: ChainSeed) -> bool:
    shared = min(seed.query + seed.length, other.query + other.length) - max(seed.query, other.query)
    return (other.length >= 0.95 * seed.length and shared >= seed.length >> 2
            and seed.query - other.query != seed.reference - other.reference)


def _extend_side(query: str, target: str, score: int, bandwidth: int) -> tuple[Extension, int]:
    result = extend_seed(query, target, score, band=bandwidth)
    retry = result.max_offset >= (bandwidth >> 1) + (bandwidth >> 2)
    if retry:
        return extend_seed(query, target, score, band=bandwidth * 2), bandwidth * 2
    return result, bandwidth


def _choose_end(result: Extension, query_length: int) -> tuple[int, int, int]:
    if result.end_to_end_score > 0 and result.end_to_end_score > result.score - 5:
        return query_length, result.end_to_end_target_end, result.end_to_end_score
    return result.query_end, result.target_end, result.score


def extend_chains(index: FmIndex, query: str, chains: list[Chain], *, band: int = _DEFAULT_BAND) -> list[ChainRegion]:
    """Extend the filtered chains. Input seeds use the reference's packed strand coordinates."""
    query = query.upper()
    alignments = []
    by_contig_strand = {}
    query_length = len(query)
    for chain in chains:
        reverse = chain.seeds[0].reference >= index.length
        extensions = by_contig_strand.setdefault((chain.rid, reverse), [])
        target = None
        accepted = []
        for _, seed in sorted(enumerate(chain.seeds), key=lambda item: (item[1].length, item[0]), reverse=True):
            if _redundant(seed, extensions, query_length, band) and not any(_competes(seed, other) for other in accepted):
                continue
            accepted.append(seed)
            q0, r0 = seed.query, seed.reference
            q1, r1 = q0 + seed.length, r0 + seed.length
            left_score = true_score = score = seed.length
            left_band = right_band = band
            if target is None and (q0 or q1 < query_length):
                start, stop = _fetch_bounds(index, chain, query_length, band)
                target = index.reference_slice(start, stop)
            if q0:
                result, left_band = _extend_side(query[:q0][::-1], target[:r0 - start][::-1], score, band)
                q_ext, r_ext, true_score = _choose_end(result, q0)
                left_score = score = result.score
                q0 -= q_ext
                r0 -= r_ext
            if q1 < query_length:
                result, right_band = _extend_side(query[q1:], target[r1 - start:], score, band)
                q_ext, r_ext, extension_score = _choose_end(result, query_length - q1)
                true_score += extension_score - left_score
                score = result.score
                q1 += q_ext
                r1 += r_ext
            region = Region(q0, q1, r0, r1, score, repetitive_fraction=chain.repetitive_fraction)
            coverage = sum(other.length for other in chain.seeds if _contains(region, other))
            aligned = ChainRegion(region, chain.rid, true_score, max(left_band, right_band), seed.length, coverage,
                                  alternate=chain.alternate)
            extensions.append(aligned)
            alignments.append(aligned)
    return alignments


def _region_lengths(region: Region) -> tuple[int, int]:
    return region.query_end - region.query_start, region.reference_end - region.reference_start


def _join_regions(index: FmIndex, query: str, left: ChainRegion, right: ChainRegion,
                  band: int) -> ChainRegion | None:
    a, b = left.region, right.region
    if (not a.reference_start < b.reference_start < b.reference_end or a.reference_end >= b.reference_end
            or not a.query_start < b.query_start < b.query_end or a.query_end >= b.query_end):
        return None
    reverse = a.reference_start >= index.length
    if reverse != (b.reference_start >= index.length):
        return None
    query_overlap, reference_overlap = a.query_end - b.query_start, a.reference_end - b.reference_start
    q_size, r_size = b.query_end - a.query_start, b.reference_end - a.reference_start
    required = abs(query_overlap - reference_overlap)
    relative = abs(reference_overlap / r_size - query_overlap / q_size)
    overlap = min(query_overlap, reference_overlap) >= 0
    if required > (4 if overlap else 2) * band or relative >= (0.1 if overlap else 0.05):
        return None
    width = min(4 * band, required + left.bandwidth + right.bandwidth)
    query_span = query[a.query_start:b.query_end]
    reference_span = index.reference_slice(a.reference_start, b.reference_end)
    if reverse:
        query_span, reference_span = query_span[::-1], reference_span[::-1]
    score, _ = fixed_window_alignment(query_span, reference_span, width)
    qa, ra = _region_lengths(a)
    qb, rb = _region_lengths(b)
    original_score = a.score + b.score
    predicted = max(int(q_size / (qa + qb) * original_score + 0.499),
                    int(r_size / (ra + rb) * original_score + 0.499))
    if score <= 0 or score < 0.9 * predicted:
        return None
    region = replace(b, query_start=a.query_start, reference_start=a.reference_start, score=score,
                     tandem_score=max(a.tandem_score, b.tandem_score))
    return replace(right, region=region, true_score=score, bandwidth=width,
                   seed_coverage=max(left.seed_coverage, right.seed_coverage),
                   components=right.components + left.components + 1)


def _remove_overlaps(regions, max_gap):
    removed = np.zeros(len(regions), dtype=np.uint8)
    for current in range(1, len(regions)):
        b_query_start, b_query_end, b_ref_start, b_ref_end, contig, score = regions[current]
        b_query, b_reference = b_query_end - b_query_start, b_ref_end - b_ref_start
        for earlier in range(current - 1, -1, -1):
            a_query_start, a_query_end, a_ref_start, a_ref_end, other_contig, other_score = regions[earlier]
            if other_contig != contig or b_ref_start >= a_ref_end + max_gap:
                break
            if removed[earlier]:
                continue
            overlap = a_query_end - b_query_start if a_query_start < b_query_start else b_query_end - a_query_start
            if (overlap > 0.95 * min(a_query_end - a_query_start, b_query)
                    and a_ref_end - b_ref_start > 0.95 * min(a_ref_end - a_ref_start, b_reference)):
                if score < other_score:
                    removed[current] = 1
                    break
                removed[earlier] = 1
    return removed


_remove_packed_overlaps = njit(cache=True, nogil=True)(_remove_overlaps) if njit is not None else None


def reduce_regions(regions: list[ChainRegion], *, index: FmIndex | None = None, query: str = "",
                   band: int = _DEFAULT_BAND, max_gap: int = 10_000) -> list[ChainRegion]:
    """Remove redundant regions and join compatible splits when a reference is supplied."""
    if len(regions) < 2:
        return regions.copy()
    ordered = sort_bwa_keys(regions, lambda item: item.region.reference_end)
    for i, item in enumerate(ordered):
        if item.components != 1:
            ordered[i] = replace(item, components=1)
    if index is None and _remove_packed_overlaps is not None and len(ordered) >= 32:
        packed = np.asarray([(item.region.query_start, item.region.query_end, item.region.reference_start,
                              item.region.reference_end, item.contig, item.region.score)
                             for item in ordered], dtype=np.int64)
        removed = _remove_packed_overlaps(packed, max_gap)
    else:
        removed = _reduce_ordered(ordered, index, query, band, max_gap)
    key = lambda item: (-item.region.score, item.region.reference_start, item.region.query_start)
    ranked = sort_bwa_keys([item for i, item in enumerate(ordered) if not removed[i]], key)
    return [item for i, item in enumerate(ranked) if i == 0 or key(item) != key(ranked[i - 1])]


def _reduce_ordered(ordered: list[ChainRegion], index: FmIndex | None, query: str,
                    band: int, max_gap: int) -> bytearray:
    removed = bytearray(len(ordered))
    for current in range(1, len(ordered)):
        chosen = ordered[current]
        b = chosen.region
        b_query, b_reference = _region_lengths(b)
        for earlier in range(current - 1, -1, -1):
            other = ordered[earlier]
            a = other.region
            if other.contig != chosen.contig or b.reference_start >= a.reference_end + max_gap:
                break
            if removed[earlier]:
                continue
            q_overlap = (a.query_end - b.query_start if a.query_start < b.query_start
                         else b.query_end - a.query_start)
            r_overlap = a.reference_end - b.reference_start
            shorter_query = min(a.query_end - a.query_start, b_query)
            shorter_reference = min(a.reference_end - a.reference_start, b_reference)
            if q_overlap > 0.95 * shorter_query and r_overlap > 0.95 * shorter_reference:
                if b.score < a.score:
                    removed[current] = 1
                    break
                removed[earlier] = 1
            elif index is not None:
                merged = _join_regions(index, query, other, chosen, band)
                if merged is not None:
                    chosen = ordered[current] = merged
                    b = chosen.region
                    b_query, b_reference = _region_lengths(b)
                    removed[earlier] = 1

    return removed


def _full_seed_region(chain: Chain, query_length: int) -> ChainRegion | None:
    if not chain.seeds or not query_length:
        return None
    first = chain.seeds[0]
    start = first.reference - first.query
    full_seed = False
    coverage = 0
    for seed in chain.seeds:
        if (seed.reference != start + seed.query or seed.query < 0
                or seed.length <= 0 or seed.query + seed.length > query_length):
            return None
        full_seed |= seed.length == query_length
        coverage += seed.length
    if not full_seed:
        return None
    # The full seed is extended first. All other seeds are contained on its diagonal.
    region = Region(0, query_length, start, start + query_length, query_length,
                    repetitive_fraction=chain.repetitive_fraction)
    return ChainRegion(region, chain.rid, query_length, _DEFAULT_BAND, query_length, coverage,
                       alternate=chain.alternate)


def read_regions(index: FmIndex, query: str, *, seed_chains: list[Chain] | None = None) -> list[ChainRegion]:
    """Generate score-ordered candidate regions for a BC009 short read."""
    query = query.upper()
    raw = (chain_seeds(index, query, alt_contigs=getattr(index, "alt_contigs", frozenset()))
           if seed_chains is None else seed_chains)
    if len(raw) == 1:
        full = _full_seed_region(raw[0], len(query))
        if full is not None:
            return [full]
        # A single chain has nonnegative weight. Extension uses its seeds, not its filter status.
        chains = raw
    else:
        chains = filter_chains(raw)
    regions = extend_chains(index, query, chains)
    return reduce_regions(regions, index=index, query=query) if len(regions) > 1 else regions
