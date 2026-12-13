"""Align assembled Manta contigs to one reference segment."""

from dataclasses import dataclass

import numpy as np

from .haplotype_alignment import Cigar, compact

try:
    from numba import njit
except ImportError:
    njit = None


@dataclass(frozen=True)
class AlignmentScores:
    match: int = 2
    mismatch: int = -8
    opening: int = -24
    extension: int = -1
    off_edge: int = -1
    edge_insertions: bool = False


@dataclass(frozen=True)
class ContigAlignment:
    start: int
    cigar: Cigar
    score: int
    jumped: bool = False


@dataclass(frozen=True)
class JunctionAlignment:
    score: int
    first_start: int
    first_cigar: Cigar
    second_start: int
    second_cigar: Cigar
    inserted: str
    homology: int


def _fill(query, reference, match, mismatch, opening, extension, off_edge, edge_insertions, long_gap,
          split_at, jump_score):
    query_size, ref_size = len(query), len(reference)
    unavailable = -10_000
    states = 4 if split_at else (3 if long_gap is None else 5)
    current = np.full((query_size + 1, states), unavailable, dtype=np.int32)
    previous = np.empty_like(current)
    pointers = np.zeros((ref_size + 1, query_size + 1, states), dtype=np.uint8)
    for index in range(query_size + 1):
        current[index, 0] = index * off_edge
        current[index, 1] = unavailable
        current[index, 2] = opening + index * extension if edge_insertions else unavailable
        pointers[0, index, 2] = 2 if edge_insertions else 0
    end_ref, end_query, end_state = 0, query_size, 0
    best = -(1 << 60)
    for ref_index in range(1, ref_size + 1):
        second_segment = bool(split_at and ref_index > split_at)
        if split_at and ref_index == split_at + 1:
            for query_index in range(query_size + 1):
                current[query_index, 0] = query_index * off_edge
                current[query_index, 1:3] = unavailable
        previous, current = current, previous
        current[0, 0] = 0
        current[0, 1:] = unavailable
        for query_index in range(1, query_size + 1):
            diagonal = previous[query_index - 1]
            state = 0
            match_states = 3 if split_at and not second_segment else states
            for candidate in range(1, match_states):
                if diagonal[candidate] > diagonal[state]:
                    state = candidate
            pointers[ref_index, query_index, 0] = state
            substitution = match if query[query_index - 1] == reference[ref_index - 1] else mismatch
            current[query_index, 0] = diagonal[state] + substitution

            left = previous[query_index]
            state, score = 0, left[0] + opening
            if left[1] > score:
                state, score = 1, left[1]
            if left[2] > score:
                state, score = 2, left[2]
            if long_gap is not None:
                if unavailable > score:
                    state, score = 3, unavailable
                if left[4] > score:
                    state, score = 4, left[4]
            pointers[ref_index, query_index, 1] = state
            current[query_index, 1] = score + extension if query_index > 1 or second_segment else unavailable

            upper = current[query_index - 1]
            state, score = 0, upper[0] + opening
            if unavailable > score:
                state, score = 1, unavailable
            if upper[2] > score:
                state, score = 2, upper[2]
            if second_segment and upper[3] > score:
                state, score = 3, upper[3]
            pointers[ref_index, query_index, 2] = state
            current[query_index, 2] = score + extension if query_index > 1 or second_segment else unavailable
            if split_at:
                state, score = 3, left[3]
                if not second_segment:
                    state, score = 0, current[query_index, 0] + jump_score
                    if unavailable > score:
                        state, score = 1, unavailable
                    insertion = current[query_index, 2] + jump_score
                    if insertion > score:
                        state, score = 2, insertion
                    if left[3] > score:
                        state, score = 3, left[3]
                current[query_index, 3] = score
                pointers[ref_index, query_index, 3] = state
            if long_gap is not None:
                state, score = 0, left[0] + long_gap
                if unavailable > score:
                    state, score = 1, unavailable
                short_insertion = left[2] + long_gap - opening
                if short_insertion > score:
                    state, score = 2, short_insertion
                if left[3] > score:
                    state, score = 3, left[3]
                long_insertion = left[4] + long_gap
                if long_insertion > score:
                    state, score = 4, long_insertion
                pointers[ref_index, query_index, 3] = state
                current[query_index, 3] = score if query_index > 1 else unavailable

                state, score = 0, upper[0] + long_gap
                if unavailable > score:
                    state, score = 1, unavailable
                if upper[4] > score:
                    state, score = 4, upper[4]
                pointers[ref_index, query_index, 4] = state
                current[query_index, 4] = score if query_index > 1 else unavailable
        if current[query_size, 0] > best:
            best, end_ref, end_query = current[query_size, 0], ref_index, query_size
        if ref_index == split_at:
            for query_index in range(query_size):
                score = current[query_index, 0] + (query_size - query_index) * off_edge
                if score > best:
                    best, end_ref, end_query = score, ref_index, query_index
    if edge_insertions and current[query_size, 2] > best:
        best, end_ref, end_state = current[query_size, 2], ref_size, 2
    for query_index in range(query_size):
        score = current[query_index, 0] + (query_size - query_index) * off_edge
        if score > best:
            best, end_ref, end_query, end_state = score, ref_size, query_index, 0
    return pointers, int(best), end_ref, end_query, end_state


_matrix = njit(cache=True, nogil=True)(_fill) if njit is not None else _fill


def _bases(sequence: str):
    return np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)


def align_contig(query: str, reference: str, scores: AlignmentScores = AlignmentScores(), *,
                 long_gap: int | None = None) -> ContigAlignment:
    """Align the entire contig, allowing clips only at reference boundaries."""
    if not query or not reference:
        raise ValueError("The contig and reference must both be nonempty")
    query_size = len(query)
    if (scores.match > 0 and scores.mismatch <= scores.match and scores.opening <= 0 and scores.extension <= 0
            and scores.off_edge <= 0 and (long_gap is None or long_gap <= scores.opening)
            and (offset := reference.find(query)) >= 0):
        return ContigAlignment(offset, (("=", query_size),), query_size * scores.match)
    pointers, score, ref_index, query_index, state = _matrix(
        _bases(query), _bases(reference),
        scores.match, scores.mismatch, scores.opening, scores.extension, scores.off_edge, scores.edge_insertions,
        long_gap, 0, 0,
    )
    reversed_path = [("S", query_size - query_index)]
    jumped = False
    while True:
        previous = pointers[ref_index, query_index, state]
        if state == 0:
            if not (ref_index and query_index):
                break
            ref_index -= 1
            query_index -= 1
            operation = "=" if query[query_index] == reference[ref_index] else "X"
        elif state in (1, 3):
            if not ref_index:
                break
            ref_index -= 1
            operation = "D"
        else:
            if not query_index:
                break
            query_index -= 1
            operation = "I"
        reversed_path.append((operation, 1))
        jumped |= bool(state >= 3)
        state = previous
    reversed_path.append(("S", query_index))
    return ContigAlignment(ref_index, compact(reversed(reversed_path)), score, jumped)


def align_junction(query: str, first: str, second: str, scores: AlignmentScores = AlignmentScores(opening=-12),
                   jump_score: int = -100) -> JunctionAlignment:
    """Align a contig to two oriented arms with at most one reference transition."""
    if not (query and first and second):
        raise ValueError("The contig and both reference arms must be nonempty")
    ref = first + second
    boundary = len(first)
    pointers, score, r, q, state = _matrix(
        _bases(query), _bases(ref), scores.match, scores.mismatch, scores.opening, scores.extension,
        scores.off_edge, False, None, boundary, jump_score,
    )
    paths = [[], []]
    starts = [0, 0]
    pending = ("S", len(query) - q) if q < len(query) else None
    inserted = ""
    stop_second = False
    while q and r and not stop_second:
        arm = int(r > boundary)
        next_state = pointers[r, q, state]
        if state == 3:
            if pending is not None:
                starts[1] = r - boundary
                op, length = pending
                if op == "I":
                    inserted = query[q:q + length]
                else:
                    paths[1].append(pending)
                pending = None
            elif next_state == 3:
                r -= 1
            state = next_state
            continue
        if state == 0:
            stop_second = r == boundary + 1 and next_state == 0
            q -= 1
            r -= 1
            operation = "=" if query[q] == ref[r] else "X"
        elif state == 1:
            r -= 1
            operation = "D"
        else:
            q -= 1
            operation = "I"
        if pending is not None and pending[0] == operation:
            pending = operation, pending[1] + 1
        else:
            if pending is not None:
                paths[arm].append(pending)
            pending = operation, 1
        state = next_state

    arm = int(r >= boundary)
    starts[arm] = r - (boundary if arm else 0)
    if pending is not None:
        paths[arm].append(pending)
    if q:
        paths[arm].append(("S", q))
    first_cigar, second_cigar = (compact(reversed(path)) for path in paths)
    homology = 0
    if first_cigar and second_cigar:
        next_base = starts[0] + sum(n for op, n in first_cigar if op in ("=", "X", "D"))
        for left, right in zip(first[next_base:], inserted + second[starts[1]:]):
            if left != right:
                break
            homology += 1
    return JunctionAlignment(score, starts[0], first_cigar, starts[1], second_cigar, inserted, homology)
