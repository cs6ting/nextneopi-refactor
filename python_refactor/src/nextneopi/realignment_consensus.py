"""Score and project single-indel consensuses within one local realignment window."""

from array import array
from dataclasses import dataclass

import numpy as np

from .dna_native import native_scores

try:
    from numba import njit
    from numba.extending import register_jitable
except ImportError:
    njit = None
    register_jitable = None


BASES = frozenset(b"ACGT")
BASE_CODES = tuple(b"ACGT")
MATCH = (0, 7, 8)
CLIP = (4, 5, 6)


@dataclass(frozen=True)
class Indel:
    position: int
    deleted: int = 0
    inserted: bytes = b""

    def apply(self, reference: bytes) -> bytes:
        return reference[:self.position] + self.inserted + reference[self.position + self.deleted:]

    def left_align(self, reference: bytes, limit: int = 0):
        pos, insertion = self.position, self.inserted
        while pos > limit:
            previous = reference[pos - 1]
            if self.deleted:
                if reference[pos + self.deleted - 1] != previous:
                    break
            else:
                if insertion[-1] != previous:
                    break
                insertion = bytes((previous,)) + insertion[:-1]
            pos -= 1
        return Indel(pos, self.deleted, insertion)


@dataclass(frozen=True)
class LocalRead:
    position: int
    sequence: bytes
    qualities: tuple[int, ...] | bytes
    cigar: tuple[tuple[int, int], ...]
    duplicate: bool = False


@dataclass(frozen=True)
class Placement:
    position: int
    cigar: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class WindowDecision:
    indel: Indel | None
    original_score: int
    chosen_score: int
    placements: dict[int, Placement]


def _unclip(read: LocalRead) -> tuple[LocalRead, tuple, tuple]:
    first, last = 0, len(read.cigar)
    while first < last and read.cigar[first][0] in CLIP:
        first += 1
    while last > first and read.cigar[last - 1][0] in CLIP:
        last -= 1
    leading, trailing = read.cigar[:first], read.cigar[last:]
    prefix = sum(length for op, length in leading if op == 4)
    suffix = sum(length for op, length in trailing if op == 4)
    end = len(read.sequence) - suffix
    core = LocalRead(read.position, read.sequence[prefix:end], read.qualities[prefix:end],
                     read.cigar[first:last], read.duplicate)
    return core, leading, trailing


def _ungapped(sequence, qualities, reference, position, cutoff):
    score = 0
    for i, base in enumerate(sequence):
        index = position + i
        if not 0 <= index < len(reference):
            score += 99
        else:
            expected = reference[index]
            if base != expected and base in BASE_CODES and expected in BASE_CODES:
                score += qualities[i]
        if score > cutoff:
            break
    return score


if register_jitable is not None:
    _ungapped = register_jitable(_ungapped)


def _best_offset(sequence, qualities, alternate, original):
    best = original
    score = _ungapped(sequence, qualities, alternate, best, 2**31 - 1)
    if score == 0:
        return best, score
    for pos in range(min(0, original + 1), max(original, len(alternate) - len(sequence) + 1)):
        if pos == original:
            continue
        value = _ungapped(sequence, qualities, alternate, pos, score)
        if value < score:
            best, score = pos, value
            if score == 0:
                break
    return best, score


_compiled_offset = njit(cache=True, nogil=True)(_best_offset) if njit is not None else None


def best_offset(read: LocalRead, alternate: bytes) -> tuple[int, int]:
    if isinstance(read.qualities, bytes):
        native = native_scores()
        if native is not None:
            return native.best(alternate, read.sequence, read.qualities, read.position)
        return _best_offset(read.sequence, read.qualities, alternate, read.position)
    if _compiled_offset is not None:
        return _compiled_offset(read.sequence, np.asarray(read.qualities, dtype=np.int64), alternate, read.position)
    return _best_offset(read.sequence, read.qualities, alternate, read.position)


def _matched_bases(read: LocalRead, placement: Placement):
    offset, pos = 0, placement.position
    for op, size in placement.cigar:
        if op in MATCH:
            for i in range(size):
                yield pos + i, read.sequence[offset + i], read.qualities[offset + i]
            offset += size
            pos += size
        elif op in (1, 4):
            offset += size
        elif op in (2, 3):
            pos += size


def _read_indel(read: LocalRead, reference: bytes, original_sequence: bytes | None = None) -> Indel | None:
    if sum(op in MATCH for op, _ in read.cigar) != 2 or sum(op in (1, 2) for op, _ in read.cigar) != 1:
        return None
    pos, offset = read.position, 0
    for op, size in read.cigar:
        if op in MATCH:
            pos += size
            offset += size
        elif op == 1:
            if pos >= len(reference):
                return None
            # Existing read CIGARs are normalized against the original bases, before the
            # unclipped bases are used to build the alternate reference for scoring.
            normalization_bases = read.sequence if original_sequence is None else original_sequence
            initial = normalization_bases[offset:offset + size]
            leftmost, previous = 0, offset
            for shift in range(offset - 1, -1, -1):
                if previous - shift > size:
                    break
                start = pos - (offset - shift)
                crossed = reference[start:pos]
                if normalization_bases[shift:shift + size] + crossed == crossed + initial:
                    leftmost = offset - shift
                    previous = shift
            seq = read.sequence[offset - leftmost:offset - leftmost + size]
            if len(seq) == size and set(seq) <= BASES:
                return Indel(pos - leftmost, inserted=seq)
            return None
        elif op == 2:
            if pos + size <= len(reference):
                return Indel(pos, deleted=size).left_align(reference, read.position)
            return None
        elif op == 3:
            pos += size


def _project(pos: int, length: int, indel: Indel, original_position: int | None = None) -> Placement | None:
    left = indel.position
    end = pos + length
    if end <= left or pos >= left + len(indel.inserted):
        return None
    left_match = max(0, left - pos)
    if indel.inserted:
        insertion = min(end, left + len(indel.inserted)) - max(pos, left)
        right_match = length - left_match - insertion
        cigar = tuple((op, size) for op, size in ((0, left_match), (1, insertion), (0, right_match)) if size)
        if not left_match and end < left + len(indel.inserted) and original_position is not None:
            return Placement(original_position, cigar)
    else:
        cigar = ((0, left_match), (2, indel.deleted), (0, length - left_match))
    return Placement(min(pos, left) if left_match else left, cigar)


def _entropy_reduced(reference: bytes, reads, improvements, threshold: float) -> bool:
    native = native_scores()
    if native is None:
        old_total, old_err, new_total, new_err = ([0] * len(reference) for _ in range(4))
    else:
        n = len(reference)
        totals = array("q", [0]) * (4 * n)
        old_total, old_err, new_total, new_err = (memoryview(totals)[i*n:(i+1)*n] for i in range(4))
    for i, read, *_ in reads:
        if sum(op in MATCH for op, _ in read.cigar) > 1:
            continue
        placement = improvements.get(i, Placement(read.position, read.cigar))
        if (native is not None and isinstance(read.qualities, bytes) and len(placement.cigar) == 1
                and placement.cigar[0][0] in MATCH and placement.cigar[0][1] == len(read.sequence)):
            native.accumulate(reference, read.sequence, read.qualities, read.position, placement.position, totals)
            continue
        for pos, (base, quality) in enumerate(zip(read.sequence, read.qualities, strict=True), read.position):
            if not 0 <= pos < len(reference):
                break
            old_total[pos] += quality
            old_err[pos] += quality if base != reference[pos] else 0
        for pos, base, quality in _matched_bases(read, placement):
            if 0 <= pos < len(reference):
                new_total[pos] += quality
                new_err[pos] += quality if base != reference[pos] else 0
    original = cleaned = 0
    for prev, coverage, after, updated in zip(old_err, old_total, new_err, new_total, strict=True):
        if prev == after:
            continue
        if prev > coverage * threshold:
            original += 1
            cleaned += bool(updated and after / updated > prev / coverage * 0.25)
        elif after > updated * threshold:
            cleaned += 1
    return not original or cleaned < original


def choose_realignment(reference: bytes, reads, known=(), *, lod=5.0, maximum_move=200, entropy=0.15,
                       known_only=False) -> WindowDecision:
    """Return the selected candidate and rewrites indexed by the input read order."""
    native = native_scores()
    candidates = {}
    for indel in known:
        if (0 <= indel.position < len(reference) and indel.deleted >= 0
                and indel.position + indel.deleted <= len(reference)
                and bool(indel.deleted) != bool(indel.inserted)):
            candidates.setdefault(indel.apply(reference), (indel, 0))
    mismatched = []
    clips = {}
    original = 0
    for index, read in enumerate(reads):
        if not read.cigar or len(read.sequence) != len(read.qualities) or read.position < 0:
            continue
        core, leading, trailing = _unclip(read)
        aligned = None
        if native is not None and isinstance(core.qualities, bytes):
            raw, simple = native.scores(reference, core.sequence, core.qualities, core.position)
            if len(core.cigar) == 1 and core.cigar[0][0] in MATCH and core.cigar[0][1] == len(core.sequence):
                aligned = simple
        else:
            raw = _ungapped(core.sequence, core.qualities, reference, core.position, 2**31 - 1)
        if not raw:
            continue
        if not core.duplicate:
            original += raw
        if aligned is None:
            aligned = sum(quality for pos, base, quality in _matched_bases(core, Placement(core.position, core.cigar))
                          if 0 <= pos < len(reference) and base != reference[pos])
        mismatched.append((index, core, raw, aligned))
        clips[index] = leading, trailing, read
        if not known_only and (indel := _read_indel(core, reference, read.sequence)) is not None:
            candidates.setdefault(indel.apply(reference), (indel, core.position))
    best = None
    best_score = original + 1
    rescored = {}
    for sequence, candidate in candidates.items():
        score = 0
        offsets = {}
        for index, read, raw, aligned in mismatched:
            pos, alternate_score = best_offset(read, sequence)
            if alternate_score >= raw or alternate_score > aligned:
                alternate_score = raw
            else:
                offsets[index] = pos
            if not read.duplicate:
                score += alternate_score
            if score > best_score:
                break
        if score < best_score:
            best_score, best, rescored = score, candidate, offsets
    if best is None or (original - best_score) / 10 < lod:
        return WindowDecision(None, original, original, {})
    indel, origin = best
    # Realignment compares truncated alternate strings at the window edge. A left
    # shift changes their length when a long insertion initially crosses that limit.
    if indel.position - origin + len(indel.inserted) <= len(reference):
        best = indel.left_align(reference, origin)
    else:
        best = indel
    core_placements = {
        index: placement for index, read, *_ in mismatched
        if index in rescored
        and (placement := _project(rescored[index], len(read.sequence), best, read.position)) is not None
    }
    if not known_only:
        entropy_placements = core_placements.copy()
        for index, read, *_ in mismatched:
            pos = rescored.get(index)
            if pos is not None and pos + len(read.sequence) <= best.position:
                # The entropy check sees the tentative start even when the CIGAR stays unchanged.
                entropy_placements[index] = Placement(pos, read.cigar)
        if not _entropy_reduced(reference, mismatched, entropy_placements, entropy):
            return WindowDecision(None, original, original, {})
    updates = {}
    for index, placement in core_placements.items():
        leading, trailing, read = clips[index]
        cigar = (*leading, *placement.cigar, *trailing)
        if (cigar != read.cigar and abs(placement.position - read.position) <= maximum_move
                and placement.position + sum(size for op, size in cigar if op in (*MATCH, 2, 3)) <= len(reference)):
            updates[index] = Placement(placement.position, cigar)
    return WindowDecision(best, original, best_score, updates)
