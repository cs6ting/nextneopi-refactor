"""Seed-anchored affine-gap extension using the BWA-MEM default scores."""

from dataclasses import dataclass
from itertools import groupby

import numpy as np

try:
    from numba import njit
    from numba.extending import overload, register_jitable
except ImportError:
    njit = register_jitable = None


def _substitution(query_base, target_base):
    if query_base not in "ACGT" or target_base not in "ACGT":
        return -1
    return 1 if target_base == query_base else -4


def _numeric_substitution(query_base, target_base):
    if query_base not in (65, 67, 71, 84) or target_base not in (65, 67, 71, 84):
        return -1
    return 1 if target_base == query_base else -4


if register_jitable is not None:
    _numeric_substitution = register_jitable(inline="always")(_numeric_substitution)


@dataclass(frozen=True)
class Extension:
    score: int
    query_end: int
    target_end: int
    end_to_end_target_end: int
    end_to_end_score: int
    max_offset: int


@dataclass(frozen=True, slots=True)
class LocalMatch:
    score: int
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    second_score: int


def _scalar_stripe_step(previous, current, deletions, insertions, substitutions, row_max, start, size, lanes):
    diagonal_start = start - lanes if start else size - lanes - 1
    for lane in range(lanes):
        col = start + lane
        diagonal = previous[diagonal_start + lane] if start or lane else 0
        score = max(diagonal + substitutions[col], deletions[col], insertions[lane], 0)
        current[col] = score
        gap = score - 7
        deletions[col] = max(deletions[col] - 1, gap, 0)
        insertions[lane] = max(insertions[lane] - 1, gap, 0)
        row_max[lane] = max(row_max[lane], score)


def _scalar_gap_step(current, insertions, start, lanes):
    active = False
    for lane in range(lanes):
        col = start + lane
        score = max(current[col], insertions[lane])
        current[col] = score
        insertions[lane] = max(0, insertions[lane] - 1)
        active |= insertions[lane] > max(0, score - 7)
    return active


def _stripe_step(previous, current, deletions, insertions, substitutions, row_max, start, size, lanes):
    _scalar_stripe_step(previous, current, deletions, insertions, substitutions, row_max, start, size, lanes)


def _propagate_gap(current, insertions, start, lanes):
    return _scalar_gap_step(current, insertions, start, lanes)


if njit is not None:
    from .bwa_striped_simd import propagate_8, propagate_16, update_8, update_16

    _scalar_stripe_step = register_jitable(_scalar_stripe_step)
    _scalar_gap_step = register_jitable(_scalar_gap_step)

    @overload(_stripe_step)
    def _compiled_stripe_step(previous, current, deletions, insertions, substitutions, row_max, start, size, lanes):
        def run(previous, current, deletions, insertions, substitutions, row_max, start, size, lanes):
            if lanes == 16:
                update_16(previous, current, deletions, insertions, substitutions, row_max, start, size)
            elif lanes == 8:
                update_8(previous, current, deletions, insertions, substitutions, row_max, start, size)
            else:
                _scalar_stripe_step(previous, current, deletions, insertions, substitutions, row_max, start, size, lanes)

        return run

    @overload(_propagate_gap)
    def _compiled_gap_step(current, insertions, start, lanes):
        def run(current, insertions, start, lanes):
            if lanes == 16:
                return propagate_16(current, insertions, start)
            if lanes == 8:
                return propagate_8(current, insertions, start)
            return _scalar_gap_step(current, insertions, start, lanes)

        return run


def _local_end_scores(query: bytes, target: bytes, cutoff: int, track_above: int, lanes: int):
    stripe_length = (len(query) + lanes - 1) // lanes
    size = stripe_length * lanes
    # Pack corresponding steps of each stripe contiguously so a lane update
    # reads and writes a contiguous row of scores.
    previous = np.zeros(size, dtype=np.int32)
    current = np.zeros(size, dtype=np.int32)
    deletions = np.zeros(size, dtype=np.int32)
    insertions = np.zeros(lanes, dtype=np.int32)
    row_max = np.zeros(lanes, dtype=np.int32)
    best = 0
    best_query = best_target = 0
    peaks = []
    base_index = np.full(256, 4, dtype=np.int8)
    profile = np.zeros((5, size), dtype=np.int32)
    for index, base in enumerate((65, 67, 71, 84, 78)):
        base_index[base] = index
        for col, letter in enumerate(query):
            lane, step = divmod(col, stripe_length)
            profile[index, step * lanes + lane] = _numeric_substitution(letter, base)
    for row, base in enumerate(target, 1):
        substitutions = profile[base_index[base]]
        insertions[:] = 0
        row_max[:] = 0
        for start in range(0, size, lanes):
            _stripe_step(previous, current, deletions, insertions, substitutions, row_max, start, size, lanes)
        row_score = np.max(row_max)
        # KSW propagates insertions across stripes after measuring the row maximum.
        # These deferred gaps change the matrix used by later rows, but never reopen a deletion.
        for _ in range(lanes):
            for lane in range(lanes - 1, 0, -1):
                insertions[lane] = insertions[lane - 1]
            insertions[0] = 0
            for start in range(0, size, lanes):
                active = _propagate_gap(current, insertions, start, lanes)
                if not active:
                    break
            if not active:
                break
        if track_above >= 0 and row_score >= track_above:
            if not peaks or peaks[-1][0] != row - 1:
                peaks.append((row, row_score))
            elif row_score > peaks[-1][1]:
                peaks[-1] = row, row_score
        if row_score > best:
            best, best_target = row_score, row
            found = False
            for lane in range(lanes):
                for step in range(stripe_length):
                    if current[step * lanes + lane] == row_score:
                        best_query = lane * stripe_length + step + 1
                        found = True
                        break
                if found:
                    break
            if cutoff >= 0 and best >= cutoff:
                break
        previous, current = current, previous
    return best, best_query, best_target, peaks


def _local_end(query: str, target: str, lanes: int, *, cutoff: int | None = None,
               track_above: int | None = None) -> tuple[int, int, int, list[tuple[int, int]]]:
    return _local_end_scores(query.encode("ascii", "replace"), target.encode("ascii", "replace"),
                             -1 if cutoff is None else cutoff, -1 if track_above is None else track_above, lanes)


def local_match(query: str, target: str, *, minimum: int = 19) -> LocalMatch | None:
    """Return a local affine-gap hit and its best separated target peak."""
    if minimum < 1:
        raise ValueError("The minimum local alignment score must be positive")
    query, target = query.upper(), target.upper()
    if not query or not target:
        return None
    lanes = 16 if len(query) < 250 else 8
    score, query_end, target_end, peaks = _local_end(query, target, lanes, track_above=minimum)
    if score < minimum:
        return None
    reverse_target = target[:target_end][::-1] + target[target_end:]
    reverse_score, q_span, t_span, _ = _local_end(query[:query_end][::-1], reverse_target, lanes, cutoff=score)
    if reverse_score != score:
        return None
    second = max((peak for at, peak in peaks if abs(at - target_end) > score), default=-1)
    return LocalMatch(score, query_end - q_span, query_end, target_end - t_span, target_end, second)


def _extension_rows(width: int, seed_score: int):
    diagonal = [max(0, seed_score - 6 - i) for i in range(width + 1)]
    diagonal[0] = seed_score
    return diagonal, [0] * (width + 1)


if njit is not None:
    @overload(_extension_rows)
    def _overload_extension_rows(width, seed_score):
        def allocate(width, seed_score):
            diagonal = np.empty(width + 1, dtype=np.int64)
            diagonal[0] = seed_score
            for col in range(1, width + 1):
                diagonal[col] = max(0, seed_score - 6 - col)
            return diagonal, np.zeros(width + 1, dtype=np.int64)

        return allocate


def _extend_scores(query: bytes, target: bytes, seed_score: int, band: int):
    width = len(query)
    # Match +1, mismatch -4, ambiguous -1, first gap base -7.
    # End bonus 5 and gap opening 6 bound the useful band.
    band = min(band, width)
    diagonal, deletion = _extension_rows(width, seed_score)
    best = seed_score
    best_row = best_col = full_row = -1
    full_score = -1
    max_offset = 0
    begin, end = 0, width
    for row, target_base in enumerate(target):
        begin, end = max(begin, row - band), min(end, row + band + 1)
        if begin > end:
            break
        left = max(0, seed_score - 7 - row) if begin == 0 else 0
        insertion = row_best = 0
        row_col = -1
        for col in range(begin, end):
            match = diagonal[col] + _numeric_substitution(query[col], target_base) if diagonal[col] else 0
            score = max(match, deletion[col], insertion)
            diagonal[col], left = left, score
            deletion[col] = max(0, match - 7, deletion[col] - 1)
            insertion = max(0, match - 7, insertion - 1)
            if score >= row_best:
                row_best, row_col = score, col
        diagonal[end], deletion[end] = left, 0
        if end == width and left >= full_score:
            full_score, full_row = left, row
        if not row_best:
            break
        if row_best > best:
            best, best_row, best_col = row_best, row, row_col
            max_offset = max(max_offset, abs(row_col - row))
        elif best - row_best - abs((row - best_row) - (row_col - best_col)) > 100:
            break
        while begin < end and not (diagonal[begin] or deletion[begin]):
            begin += 1
        while end >= begin and not (diagonal[end] or deletion[end]):
            end -= 1
        end = min(end + 2, width)
    return best, best_col + 1, best_row + 1, full_row + 1, full_score, max_offset


def extend_seed(query: str, target: str, seed_score: int, *, band: int = 100) -> Extension:
    """Extend one side of a seed. End offsets count bases beyond the seed."""
    if seed_score <= 0 or band < 0 or not query:
        raise ValueError("expected a positive seed score, a nonnegative band and a nonempty query")
    query = query.upper().encode("ascii", "replace")
    target = target.upper().encode("ascii", "replace")
    # A gap-free canonical prefix attains the score bound at every diagonal cell.
    if target.startswith(query) and not query.strip(b"ACGT"):
        length = len(query)
        return Extension(seed_score + length, length, length, length, seed_score + length, 0)
    return Extension(*_extend_scores(query, target, seed_score, band))


def _global_trace(query: bytes, target: bytes, band: int):
    width = len(query)
    # BWA opens a new gap from the diagonal state, not from the winning
    # score of the cell. This rules out adjacent insertions and deletions.
    unreachable = -(1 << 30)
    diagonal = [-6 - i if i <= band else unreachable for i in range(width + 1)]
    diagonal[0] = 0
    deletion = [unreachable] * (width + 1)
    trace = []
    for row, target_base in enumerate(target):
        begin, end = max(0, row - band), min(width, row + band + 1)
        directions = [0] * (end - begin)
        trace.append((begin, directions))
        left = -7 - row if begin == 0 else unreachable
        insertion = unreachable
        for col in range(begin, end):
            match = diagonal[col] + _numeric_substitution(query[col], target_base)
            score, direction = match, 0
            if deletion[col] > score:
                score, direction = deletion[col], 1
            if insertion > score:
                score, direction = insertion, 2
            diagonal[col], left = left, score
            opening = match - 7
            if deletion[col] - 1 > opening:
                direction |= 4
            if insertion - 1 > opening:
                direction |= 32
            directions[col - begin] = direction
            deletion[col] = max(deletion[col] - 1, opening)
            insertion = max(insertion - 1, opening)
        diagonal[end], deletion[end] = left, unreachable

    operations = []
    row, col, state = len(target) - 1, width - 1, 0
    while row >= 0 and col >= 0:
        begin, directions = trace[row]
        state = directions[col - begin] >> (2 * state) & 3
        operations.append(state)
        row -= state != 2
        col -= state != 1
    operations.extend([1] * (row + 1))
    operations.extend([2] * (col + 1))
    return diagonal[width], operations


if njit is not None:
    _local_end_scores = njit(cache=True, nogil=True)(_local_end_scores)
    _extend_scores = njit(cache=True, nogil=True)(_extend_scores)
    _global_trace = njit(cache=True, nogil=True)(_global_trace)


def global_cigar(query: str, target: str, *, band: int = 100) -> tuple[int, str]:
    """Trace a pair of fixed alignment windows with default BWA gap and tie rules."""
    query, target = query.upper(), target.upper()
    if not query or not target or band < abs(len(query) - len(target)):
        raise ValueError("expected nonempty windows whose length difference fits the band")
    score, operations = _global_trace(query.encode("ascii", "replace"), target.encode("ascii", "replace"), band)
    cigar = "".join(f"{sum(1 for _ in group)}{'MDI'[op]}" for op, group in groupby(reversed(operations)))
    return score, cigar


def fixed_window_alignment(query: str, target: str, band: int) -> tuple[int, str]:
    """Apply BWA's effective width for a known pair of alignment windows."""
    difference = abs(len(query) - len(target))
    if difference == band == 0:
        if query == target:
            canonical = sum(query.count(base) for base in "ACGT")
            score = 2 * canonical - len(query)
        else:
            score = sum(_substitution(left, right) for left, right in zip(query, target, strict=True))
        return score, f"{len(query)}M"
    gap_limit = max(1, (len(query) + 1) // 2 - 5)
    typical_width = (gap_limit + difference + 1) // 2
    return global_cigar(query, target, band=max(difference + 3, min(band, typical_width)))
