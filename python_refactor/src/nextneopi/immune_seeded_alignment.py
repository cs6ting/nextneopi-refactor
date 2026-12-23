# SPDX-License-Identifier: Apache-2.0
# Python adaptation of the seed alignment methods in MiLib 2.3.0.
# Copyright (c) 2022 MiLaboratories Inc.
"""Seeded V/J alignment for the standard exome profile."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from functools import lru_cache
from itertools import groupby, pairwise
from struct import pack, unpack

from .immune_reference import Segment
from .immune_seed_sampling import REVERSAL, Well19937c, mapper_seed_positions, merged_read_seed


def float32(x):
    return unpack("f", pack("f", x))[0]


def offset_cluster(candidates):
    """Choose the earliest highest-scoring cluster in descending offset order."""
    # A cluster spans at most three offset values. Track its mode in
    # descending order, preferring the smaller offset at equal frequency.
    high = previous = center = candidates[-1][0]
    size = largest = mode_count = count = 0
    for offset, _ in reversed(candidates):
        if high - offset > 2:
            high = offset
            size = mode_count = 0
        count = count + 1 if previous == offset else 1
        previous = offset
        if count >= mode_count:
            mode_count = count
            mode = offset
        size += 1
        if size > largest:
            largest = size
            center = mode
    return center


@dataclass(frozen=True, slots=True)
class _Candidate:
    offset: int
    ref_id: int
    score: float
    anchors: tuple[tuple[int, int], ...]


def score_offsets(pairs, query_seeds, ref_length, query_begin, query_length, *, floats_left):
    if len(pairs) < 2:
        return None
    center = offset_cluster(pairs)
    # Pairs are already sorted by offset, then seed index.
    lo = bisect_left(pairs, (center - 2,))
    hi = bisect_left(pairs, (center + 3,), lo)
    if hi - lo < 2:
        return None
    first = bisect_left(query_seeds, max(center, query_begin))
    limit = bisect_right(query_seeds, min(center + ref_length, query_length) - 5)
    offsets = [None] * (limit - first)
    filled = 0
    for offset, seed_index in reversed(pairs[lo:hi]):
        if first <= seed_index < limit:
            old = offsets[seed_index - first]
            if old is None:
                filled += 1
            if old is None or abs(old - center) > abs(offset - center):
                offsets[seed_index - first] = offset

    # With at most one occupied position there is no flank adjustment
    # and the score cannot exceed 1.0 (the acceptance floor is 1.5).
    if filled < 2:
        return None
    following = previous = None
    for i in reversed(range(len(offsets))):
        current_offset = offsets[i]
        if current_offset is None:
            continue
        if following is not None:
            prior_offset = offsets[previous]
            next_offset = offsets[following]
            if (
                next_offset != prior_offset
                and prior_offset != current_offset
                and (next_offset < prior_offset) != (prior_offset < current_offset)
            ):
                offsets[previous] = None
                following, previous = None, i
                continue
        following, previous = previous, i

    missing = float32(-0.1)
    shift = float32(-0.3)
    score = 0.0
    for offset in offsets:
        score = float32(score + (missing if offset is None else 1.0))

    # The V search floats its right boundary, and J floats its left.
    # The published scorer continues the right-boundary loop after reward.
    positions = range(len(offsets)) if floats_left else reversed(range(len(offsets)))
    prior = None
    for i in positions:
        offset = offsets[i]
        if offset is None:
            continue
        if prior is None:
            prior = i
            continue
        distance = abs(i - prior) - 1
        displacement = abs(offset - offsets[prior])
        gain = float32(float32(1 + float32(displacement * shift)) + float32(distance * missing))
        if gain <= 0:
            offsets[prior] = None
            prior = i
            continue
        flank = prior if floats_left else len(offsets) - 1 - prior
        score = float32(score - float32(flank * missing))
        if floats_left:
            break

    prior = None
    for i in reversed(range(len(offsets))):
        offset = offsets[i]
        if offset is None:
            continue
        if prior is not None:
            prior_ref = query_seeds[first + prior] - offsets[prior]
            current_ref = query_seeds[first + i] - offset
            if prior_ref <= current_ref:
                offsets[i] = None
                continue
            score = float32(score + float32(abs(offset - offsets[prior]) * shift))
        prior = i
    anchors = tuple(
        (query_seeds[first + i] - off, query_seeds[first + i])
        for i, off in enumerate(offsets)
        if off is not None
    )
    return (center, score, anchors) if score >= 1.5 else None


class _CandidateMapper:
    """Index and score the public KMapper1 pre-alignment candidates."""

    def __init__(self, references, gene_kind):
        self.sequences = references
        self.floats_left = gene_kind == "J"
        self.relative_cutoff = float32(0.75 if self.floats_left else 0.7)
        self.index = defaultdict(list)
        for ref, text in enumerate(references):
            assert set(text) <= {"A", "C", "G", "T"}
            for i in range(len(text) - 4):
                word = text[i : i + 5]
                if i == 0 or any(left != right for left, right in pairwise(word)):
                    self.index[word].append((ref, i))

    def map(self, target, query_seeds, query_begin, allowed=None):
        candidates = defaultdict(list)
        for i, q in enumerate(query_seeds):
            for ref, r in self.index[target[q : q + 5]]:
                if allowed is None or ref in allowed:
                    candidates[ref].append((q - r, i))
        retained = []
        for ref_id in sorted(candidates, reverse=True):
            pairs = candidates[ref_id]
            if len(pairs) < 2:
                continue
            pairs.sort()
            if hit := score_offsets(
                pairs,
                query_seeds,
                len(self.sequences[ref_id]),
                query_begin,
                len(target),
                floats_left=self.floats_left,
            ):
                retained.append(_Candidate(hit[0], ref_id, hit[1], hit[2]))
        threshold = max((hit.score for hit in retained), default=0.0) * self.relative_cutoff
        return [hit for hit in retained if hit.score >= threshold]


GAP = -21
WORD = 5
WIDTH = 2
WILDCARDS = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "N": "ACGT",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
}


@lru_cache(maxsize=225)
def scoring(ref, query):
    first, second = WILDCARDS[ref], WILDCARDS[query]
    pairs = len(first) * len(second)
    return int((16 * len(set(first).intersection(second)) - 11 * pairs) / pairs)


@dataclass(frozen=True, slots=True)
class Alignment:
    r0: int
    r1: int
    q0: int
    q1: int
    path: str
    score: int

    @property
    def cigar(self):
        return "".join(f"{len(list(ops))}{op}" for op, ops in groupby(self.path))


@lru_cache(maxsize=2048)
def _align_band(ref, query, *, free_ref=(0, 0), free_query=(0, 0), local_end=False):
    """Align an anchored piece. Local end chooses the first positive maximum."""
    nr, nq = len(ref), len(query)
    width_ref = max(WIDTH + 1 + max(0, nr - nq), max(free_ref) + 1)
    width_query = max(WIDTH + 1 + max(0, nq - nr), max(free_query) + 1)
    # Only the preceding score row is needed. Retain one operation per
    # in-band cell and reconstruct free ends only along the winning path.
    previous, current = [0] * (nq + 1), [0] * (nq + 1)
    paths = []
    best, ultimate = 0, (0, 0)
    for r in range(nr + 1):
        largest = -(2**31)
        start = max(0, r - width_ref + 1)
        stop = min(r + width_query, nq + 1)
        row = []
        paths.append(row)
        for q in range(start, stop):
            if r == q == 0:
                row.append(None)
                continue
            # Diagonal always belongs to the previous band. Use strict
            # comparisons for the existing diagonal, deletion, insertion tie order.
            if r and q:
                score = previous[q - 1] + scoring(ref[r - 1], query[q - 1])
                op = "=" if ref[r - 1] == query[q - 1] else "X"
            if r and q < r - 1 + width_query:
                free = (q == 0 and r <= free_ref[0]) or (q == nq and r > nr - free_ref[1])
                deletion = previous[q] + (0 if free else GAP)
                if not q or deletion > score:
                    score, op = deletion, "D"
            if q > start:
                free = (r == 0 and q <= free_query[0]) or (r == nr and q > nq - free_query[1])
                insertion = current[q - 1] + (0 if free else GAP)
                if not r or insertion > score:
                    score, op = insertion, "I"
            current[q] = score
            row.append(op)
            if r and q and score > largest:
                largest = score
                if score > best:
                    best, ultimate = score, (r, q)
        previous, current = current, previous
        if local_end and r and largest - (r - 1) * 5 < -1000:
            break

    r, q = ultimate if local_end else (nr, nq)
    r0 = q0 = 0
    r1, q1 = r, q
    if not local_end:
        best = previous[nq]
    result = []
    while r or q:
        op = paths[r][q - max(0, r - width_ref + 1)]
        left_free = right_free = False
        if op == "D":
            left_free = q == 0 and r <= free_ref[0]
            right_free = q == nq and r > nr - free_ref[1]
            r -= 1
            r0 += left_free
            r1 -= right_free
        elif op == "I":
            left_free = r == 0 and q <= free_query[0]
            right_free = r == nr and q > nq - free_query[1]
            q -= 1
            q0 += left_free
            q1 -= right_free
        else:
            r -= 1
            q -= 1
        if not (left_free or right_free):
            result.append(op)
    return Alignment(r0, r1, q0, q1, "".join(reversed(result)), best)


_selected_band = ContextVar("selected_alignment_band", default=None)


@lru_cache(maxsize=1)
def _compiled_band():
    from .immune_band_fast import make_align_band

    return make_align_band(_align_band)


@contextmanager
def accelerated_bands():
    """Use the compiled recurrence solely in the caller's alignment context."""
    token = _selected_band.set(_compiled_band())
    try:
        yield
    finally:
        _selected_band.reset(token)


def _align_piece(ref, query, rs, re, qs, qe, *, added=(), semifloating=""):
    band = _selected_band.get() or _align_band
    if semifloating == "left":
        part = band(ref[rs:re][::-1], query[qs:qe][::-1], local_end=True)
        return Alignment(re - part.r1, re - part.r0, qe - part.q1, qe - part.q0, part.path[::-1], part.score)
    options = {}
    if added:
        a, b, side = added
        options.update(
            free_ref=(a, 0) if side == "left" else (0, a), free_query=(b, 0) if side == "left" else (0, b)
        )
    part = band(ref[rs:re], query[qs:qe], local_end=semifloating == "right", **options)
    return Alignment(rs + part.r0, rs + part.r1, qs + part.q0, qs + part.q1, part.path, part.score)


def _absolute_steps(alignment):
    r, q = alignment.r0, alignment.q0
    for op in alignment.path:
        yield r, q, op
        r += op != "I"
        q += op != "D"


def _join_seeded_path(blocks, r0, r1, q0, q1):
    mutations = [
        (ref_pos, op) for block in blocks for ref_pos, query_pos, op in _absolute_steps(block) if op != "="
    ]
    current = r0
    path = []
    for ref_pos, op in mutations:
        if ref_pos < current:
            raise ValueError("Overlapping non-matching seed steps")
        path.extend("=" * (ref_pos - current))
        path.append(op)
        current = ref_pos + (op != "I")
    path.extend("=" * (r1 - current))
    if sum(op != "I" for op in path) != r1 - r0 or sum(op != "D" for op in path) != q1 - q0:
        raise ValueError("Inconsistent anchored path length")
    return Alignment(r0, r1, q0, q1, "".join(path), 0)


def _trim_floating(alignment, ref, query, *, left):
    steps = list(_absolute_steps(alignment))
    scan = steps if left else list(reversed(steps))
    scores = [GAP if op in "DI" else scoring(ref[r], query[q]) for r, q, op in scan]
    cumulative = 0
    minimum = 1
    count = 0
    for i, step in enumerate(scores, 1):
        cumulative += step
        if cumulative <= 0 and cumulative <= minimum:
            count, minimum = i, cumulative
    if not count:
        return Alignment(alignment.r0, alignment.r1, alignment.q0, alignment.q1, alignment.path, cumulative)
    removed = scan[:count]
    rspan = sum(op != "I" for _, _, op in removed)
    qspan = sum(op != "D" for _, _, op in removed)
    if left:
        return Alignment(
            alignment.r0 + rspan,
            alignment.r1,
            alignment.q0 + qspan,
            alignment.q1,
            alignment.path[count:],
            cumulative - minimum,
        )
    return Alignment(
        alignment.r0,
        alignment.r1 - rspan,
        alignment.q0,
        alignment.q1 - qspan,
        alignment.path[:-count],
        cumulative - minimum,
    )


def align_from_seeds(ref, query, anchors, *, query_begin, gene_kind):
    """Align from exact seed endpoints using the public V and J edge modes."""
    rf, qf = anchors[0]
    bias = qf - rf
    rs = max(query_begin - bias - WIDTH, 0)
    qs = max(bias - WIDTH, query_begin)
    added_ref = max(0, min(2 * WIDTH + 1 + min(0, query_begin - bias - WIDTH), rf - rs))
    added_query = max(0, min(2 * WIDTH + 1 + min(0, bias - WIDTH - query_begin), qf - qs))
    floats_left = gene_kind == "J"
    left = _align_piece(
        ref,
        query,
        rs,
        rf,
        qs,
        qf,
        semifloating="left" if floats_left else "",
        added=() if floats_left else (added_ref, added_query, "left"),
    )
    pieces = [left]
    for (prev_r, prev_q), (r, q) in pairwise(anchors):
        rs, qs = prev_r + WORD, prev_q + WORD
        if r < rs or q < qs:
            rs, qs = prev_r, prev_q
        if r > rs or q > qs:
            pieces.append(_align_piece(ref, query, rs, r, qs, q))
    rs, qs = (i + WORD for i in anchors[-1])
    re = min(len(ref), rs + len(query) - qs + WIDTH)
    qe = min(len(query), qs + len(ref) - rs + WIDTH)
    if floats_left:
        added_ref = max(0, min(2 * WIDTH + 1 + min(0, len(ref) - (rs + len(query) - qs + WIDTH)), re - rs))
        added_query = max(0, min(2 * WIDTH + 1 + min(0, len(query) - (qs + len(ref) - rs + WIDTH)), qe - qs))
        right = _align_piece(ref, query, rs, re, qs, qe, added=(added_ref, added_query, "right"))
    else:
        right = _align_piece(ref, query, rs, re, qs, qe, semifloating="right")
    pieces.append(right)
    alignment = _join_seeded_path(pieces, left.r0, right.r1, left.q0, right.q1)
    return _trim_floating(alignment, ref, query, left=floats_left)


def _query_position(alignment: Alignment, reference_position: int) -> int | None:
    for ref, query, operation in _absolute_steps(alignment):
        if ref == reference_position and operation in "=X":
            return query
    return alignment.q1 if reference_position == alignment.r1 else None


@lru_cache(maxsize=64)
def _terminal_joining_mapper(segments):
    return _CandidateMapper(tuple(segment.sequence for segment in segments), "J")


def seeded_terminal_joining(segments, target, start):
    """Confirm J evidence with the standard seeded, fixed-right aligner."""
    ordered = tuple(sorted((segment for segment in segments if "N" not in segment.sequence),
                           key=lambda segment: segment.name))
    if not ordered:
        return ()
    random = Well19937c(merged_read_seed(target))
    seeds = mapper_seed_positions(target, start, random, 4, 8)
    mapped = _terminal_joining_mapper(ordered).map(target, seeds, start)
    hits = [
        (ordered[candidate.ref_id], align_from_seeds(
            ordered[candidate.ref_id].sequence, target, candidate.anchors,
            query_begin=start, gene_kind="J",
        ))
        for candidate in mapped
    ]
    hits.sort(key=lambda pair: -pair[1].score)
    if not hits:
        return ()
    strongest = hits[0][1].score
    fine_floor = max(50, strongest * float32(0.87))
    if len(hits) > 7:
        fine_floor = max(fine_floor, hits[6][1].score)
    outer_floor = max(60, strongest * float32(0.97))
    return tuple((segment, hit) for segment, hit in hits[:5] if hit.score >= max(fine_floor, outer_floor))


class SeededDnaJunctionValidator:
    """Check a complete junction on an already merged standard-exome target."""

    def __init__(self, segments):
        ordered = sorted(
            (segment for segment in segments if segment.kind in ("V", "J") and "N" not in segment.sequence),
            key=lambda segment: (segment.chain, segment.name),
        )
        self.segments: dict[str, tuple[Segment, ...]] = {
            kind: tuple(segment for segment in ordered if segment.kind == kind) for kind in "VJ"
        }
        self.mappers = {
            kind: _CandidateMapper(tuple(segment.sequence for segment in self.segments[kind]), kind)
            for kind in self.segments
        }
        self._sampled_hits = lru_cache(maxsize=256)(self._align_sampled)
        self.joining_by_chain = defaultdict(set)
        for index, segment in enumerate(self.segments["J"]):
            self.joining_by_chain[segment.chain].add(index)

    def _align(self, kind, target, start, random, allowed=None):
        positions = mapper_seed_positions(target, start, random, 4, 10 if kind == "V" else 8)
        # Consume the seed stream even on a cache hit. Each validator owns
        # one fixed reference. Share immutable results, never a caller's list.
        scope = None if allowed is None else frozenset(allowed)
        return list(self._sampled_hits(kind, target, start, tuple(positions), scope))

    def _align_sampled(self, kind, target, start, positions, allowed):
        candidates = self.mappers[kind].map(target, positions, start, allowed)
        alignments = [
            (
                self.segments[kind][candidate.ref_id],
                align_from_seeds(
                    self.segments[kind][candidate.ref_id].sequence,
                    target,
                    candidate.anchors,
                    query_begin=start,
                    gene_kind=kind,
                ),
            )
            for candidate in candidates
        ]
        alignments.sort(key=lambda hit: -hit[1].score)
        if not alignments:
            return ()
        relative = float32(0.70 if kind == "V" else 0.97)
        floor = max(60, alignments[0][1].score * relative)
        if len(alignments) > 7:
            floor = max(floor, alignments[6][1].score)
        return tuple(hit for hit in alignments if hit[1].score >= floor)

    def _orientation_hits(self, target, random):
        variable = self._align("V", target, 0, random)
        begin = max(0, variable[0][1].q1 - 3) if variable else 0
        allowed = set().union(*(self.joining_by_chain[segment.chain] for segment, _ in variable))
        # Partial mode still runs J without a V, consuming the positions that
        # precede alignment of the reverse orientation.
        return variable, self._align("J", target, begin, random, allowed or None)

    def variable_on_observed_target(self, sequence, *, reverse_merged=False, prefix="", suffix=""):
        """Select V hits with the seed stream of the original merged orientation."""
        target = prefix + sequence + suffix
        original = target.translate(REVERSAL)[::-1] if reverse_merged else target
        random = Well19937c(merged_read_seed(original))
        if reverse_merged:
            self._orientation_hits(original, random)
        hits = self._align("V", target, 0, random)
        if not prefix and not suffix:
            return hits
        start, stop = len(prefix), len(target) - len(suffix)
        clipped = []
        for segment, hit in hits:
            left, right = max(0, start - hit.q0), max(0, hit.q1 - stop)
            end = len(hit.path) - right
            if left >= end or any(op != "=" for op in hit.path[:left] + hit.path[end:]):
                continue
            # A trimmed matching tip has one query and one reference base per
            # retained step. The caller still checks the resulting path by DP.
            projected = Alignment(hit.r0 + left, hit.r1 - right, hit.q0 + left - start,
                                  hit.q1 - right - start, hit.path[left:end], hit.score - 5 * (left + right))
            clipped.append((segment, projected))
        return sorted(clipped, key=lambda item: -item[1].score)

    def supports_variable(self, sequence: str, chain: str) -> bool:
        """An unmerged mate may carry V support upstream of the observed junction."""
        random = Well19937c(merged_read_seed(sequence))
        for target in (sequence, sequence.translate(REVERSAL)[::-1]):
            variable, _ = self._orientation_hits(target, random)
            if any(segment.chain == chain for segment, _ in variable):
                return True
        return False

    def supports(self, sequence: str, chain: str, cdr3: str) -> bool:
        random = Well19937c(merged_read_seed(sequence))
        for target in (sequence, sequence.translate(REVERSAL)[::-1]):
            variable, joining = self._orientation_hits(target, random)
            for v_segment, v_hit in variable:
                if v_segment.chain != chain:
                    continue
                start = _query_position(v_hit, v_segment.anchor)
                if start is None:
                    continue
                for j_segment, j_hit in joining:
                    if j_segment.chain != chain:
                        continue
                    stop = _query_position(j_hit, j_segment.anchor + 3)
                    if stop is not None and target[start:stop] == cdr3:
                        return True
        return False
