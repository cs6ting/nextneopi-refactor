"""Score Yara HLA mate placements once the single-end candidates are available."""

from bisect import bisect_left
from dataclasses import dataclass, replace
from itertools import groupby
from math import erfc, floor, log10

import numpy as np

try:
    from numba import njit
except ImportError:
    njit = None

_REVERSE = bytes.maketrans(b"ACGT", b"TGCA")


@dataclass(frozen=True)
class Placement:
    contig: int
    start: int
    end: int
    reverse: bool
    edits: int


@dataclass(frozen=True)
class Library:
    mean: int
    deviation: int


def proper_orientation(first: Placement, second: Placement) -> bool:
    forward, reverse = (second, first) if first.reverse else (first, second)
    return (forward.reverse != reverse.reverse
            and (forward.start <= reverse.start if first.reverse else forward.start < reverse.start))


def _fragment_length(first: Placement, second: Placement) -> int:
    return (second.end - first.start if second.end > first.start else first.end - second.start)


def estimate_library(pairs) -> Library | None:
    lengths = []
    for first, second in pairs:
        if len(first) == len(second) == 1:
            left, right = first[0], second[0]
            if left.contig == right.contig and proper_orientation(left, right):
                lengths.append(_fragment_length(left, right))
    if not lengths:
        return None
    median = sorted(lengths)[len(lengths) // 2]
    values = np.asarray([length for length in lengths if length <= 6 * median], dtype=np.float32)
    if not len(values):
        return None
    mean = max(np.mean(values, dtype=np.float32), 1)
    spread = max(np.float32(np.sqrt(np.mean((values - mean) ** 2, dtype=np.float32))), 1)
    return Library(int(mean), int(spread))


def _start_key(placement: Placement):
    return placement.contig, placement.reverse, placement.start, placement.edits


def _mate_window(anchor, mates, read_length, contig_sizes, library):
    near = max(0, library.mean - 6 * library.deviation - read_length)
    far = max(0, library.mean + 6 * library.deviation - read_length)
    span = anchor.end - anchor.start
    if anchor.reverse:
        start, end = max(0, anchor.start - far), max(0, anchor.start - near) + span
    else:
        length = contig_sizes[anchor.contig]
        start, end = min(anchor.start + near, length - span), min(anchor.end + far, length)
    side = anchor.contig, not anchor.reverse
    left = bisect_left(mates, (*side, start, 0), key=_start_key)
    # Candidates are sorted by start. Indels can put their ends in a
    # different order, so use the end as a filter, not a search key.
    right = bisect_left(mates, (*side, end, 0), key=_start_key)
    return (index for index in range(left, right) if mates[index].end <= end)


def _match_weight(rate, optimal):
    return (1 - rate) / 10 ** (300 * (rate - optimal))


def _residual_weight(optimal):
    probability = 10 ** min(2, 100 * optimal - 7)
    return probability / (1 - probability) if probability != 1 else float("inf")


def _mapq(probability: float) -> int:
    return floor(-10 * log10(1 - min(probability, 0.9999999)) + 0.5)


def single_end_mapq(edits: int, read_length: int, best_count: int, sub_count: int = 0) -> int:
    rate = float(np.float32(edits / read_length))
    weight = _match_weight(rate, rate)
    total = best_count * weight + sub_count * _match_weight(rate + 0.01, rate) + _residual_weight(rate)
    return _mapq(weight / total)


def _primary_one(first, second, first_length, second_length, contig_sizes, library, reported_counts):
    first_best = float(np.float32(min(match.edits for match in first) / first_length))
    second_best_edits = min(match.edits for match in second)
    second_best = float(np.float32(second_best_edits / second_length))
    if reported_counts is None:
        best_count = sum(match.edits == second_best_edits for match in second)
        sub_count = len(second) - best_count
    else:
        best_count, sub_count = reported_counts
    second_rates = [float(np.float32(match.edits / second_length)) for match in second]
    second_weights = [_match_weight(rate, second_best) for rate in second_rates]
    baseline = _residual_weight(second_best)
    best_weight, total = 0.0, 0.0
    primary = None
    for placement in first:
        mate_weight, remaining_best, remaining_sub = 0.0, best_count, sub_count
        for index in _mate_window(placement, second, second_length, contig_sizes, library):
            mate = second[index]
            deviation = abs(_fragment_length(placement, mate) - library.mean)
            frequency = (max(0.001, erfc(deviation / library.deviation / 1.41421356237))
                         if proper_orientation(placement, mate) and deviation < 6 * library.deviation else 0.0009)
            mate_weight += second_weights[index] * frequency
            remaining_best -= second_rates[index] == second_best
            remaining_sub -= second_rates[index] == second_best + 0.01
        mate_weight += 0.0009 * (remaining_best * _match_weight(second_best, second_best)
                                  + remaining_sub * _match_weight(second_best + 0.01, second_best) + baseline)
        weight = mate_weight * _match_weight(float(np.float32(placement.edits / first_length)), first_best)
        if weight > best_weight:
            primary, best_weight = placement, weight
        total += weight
    return primary, _mapq(best_weight / total if total else 0)


def pair_placements(first, second, first_length: int, second_length: int, contig_sizes, library: Library,
                    *, reported_counts=(None, None)):
    """Return the marginal primary alignment and MAPQ for each mapped end."""
    if not first or not second:
        raise ValueError("Yara mate scoring requires mapped candidates for both ends")
    left = sorted(first, key=_start_key)
    right = sorted(second, key=_start_key)
    first_counts, second_counts = reported_counts
    return (_primary_one(left, right, first_length, second_length, contig_sizes, library, second_counts),
            _primary_one(right, left, second_length, first_length, contig_sizes, library, first_counts))


def _affine_trace(query: bytes, reference: bytes, band: int):
    n = len(reference) + 1
    impossible = -10**9
    match = [0 if band < 0 or j <= band else impossible for j in range(n)]
    insertion, deletion = [impossible] * n, [impossible] * n
    traces = np.zeros((3, (len(query) + 1) * n), dtype=np.uint8)
    for i, base in enumerate(query, 1):
        offset = i * n
        next_match, next_insertion, next_deletion = [impossible] * n, [impossible] * n, [impossible] * n
        if band < 0 or i <= band:
            next_insertion[0] = -1001 - 999 * (i - 1)
            traces[1, offset] = int(i > 1)
        left, right = (1, n) if band < 0 else (max(1, i - band), min(n, i + band + 1))
        for j in range(left, right):
            index = offset + j
            best, state = match[j - 1], 0
            if insertion[j - 1] > best:
                best, state = insertion[j - 1], 1
            if deletion[j - 1] > best:
                best, state = deletion[j - 1], 2
            next_match[j] = best - 1000 * (base != reference[j - 1])
            traces[0, index] = state
            if insertion[j] - 999 >= match[j] - 1001:
                next_insertion[j] = insertion[j] - 999
                traces[1, index] = 1
            else:
                next_insertion[j] = match[j] - 1001
            if next_deletion[j - 1] - 999 >= next_match[j - 1] - 1001:
                next_deletion[j] = next_deletion[j - 1] - 999
                traces[2, index] = 2
            else:
                next_deletion[j] = next_match[j - 1] - 1001
        match, insertion, deletion = next_match, next_insertion, next_deletion

    last_row = match, insertion, deletion
    score, end, state = match[0], 0, 0
    for j in range(n):
        for candidate, scores in enumerate(last_row):
            if scores[j] > score:
                score, end, state = scores[j], j, candidate
    i, j = len(query), end
    opens, extensions, operators = 0, 0, []
    while i:
        operators.append(state)
        previous = traces[state, i * n + j]
        if state:
            opens += previous != state
            extensions += previous == state
        if state != 2:
            i -= 1
        if state != 1:
            j -= 1
        state = previous
    return j, end, -score // 999, opens, extensions, operators


_affine_kernel = njit(cache=False)(_affine_trace) if njit is not None else _affine_trace


def _affine_path(query: bytes, reference: bytes, band: int | None = None) -> tuple[int, int, int, int, int, str]:
    """Find an end-to-end query placement with free reference ends."""
    start, end, edits, opens, extensions, trace = _affine_kernel(query, reference, -1 if band is None else band)
    cigar = "".join(f"{sum(1 for _ in run)}{'MID'[operation]}" for operation, run in groupby(reversed(trace)))
    return start, end, edits, opens, extensions, cigar


def finalize_placement(placement: Placement, read: bytes, reference: bytes) -> tuple[Placement, str]:
    """Refine a chosen Yara placement and format its alignment operations."""
    span = placement.end - placement.start
    if not read or not 0 <= placement.start < placement.end <= len(reference) or abs(span - len(read)) > placement.edits:
        raise ValueError("Yara placement is outside the reference or its edit band")
    if placement.edits == 0 or (placement.edits == 1 and span == len(read)):
        return placement, f"{len(read)}M"
    query = read.upper()
    if placement.reverse:
        query = query.translate(_REVERSE)[::-1]
    left, right, _, _, _, cigar = _affine_path(query, reference[placement.start:placement.end], placement.edits)
    return replace(placement, start=placement.start + left, end=placement.start + right), cigar


def recover_mate(anchor: Placement, mate_sequence: bytes, reference: bytes, library: Library, *,
                 error_rate: int = 3, indel_rate: int = 25) -> Placement | None:
    """Verify a missing read inside the window implied by a unique anchor."""
    width = 3 * library.deviation
    if anchor.reverse:
        center = anchor.end - library.mean
        start = max(0, center - width)
        end = min(len(reference), center + width) if center + library.deviation > 0 else 0
        query = mate_sequence.upper()
    else:
        center = anchor.start + library.mean
        start, end = max(0, center - width), min(len(reference), center + width)
        query = mate_sequence.upper().translate(_REVERSE)[::-1]
    if start >= end or not query:
        return None
    left, right, edits, opens, extensions, _ = _affine_kernel(query, reference[start:end], -1)
    error_limit = min(127, len(query) * error_rate // 100)
    indel_limit = min(127, len(query) * indel_rate // 100)
    # Yara's verifier counts every gapped base and adds the gap opens separately.
    gap_bases = opens + extensions
    if edits + opens - gap_bases > error_limit or opens + gap_bases > indel_limit or left >= right:
        return None
    return Placement(anchor.contig, start + left, start + right, not anchor.reverse, edits)
