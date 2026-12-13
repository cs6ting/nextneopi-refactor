"""Affine-gap alignments for local-assembly candidates and dangling branches."""

from collections.abc import Iterable
from typing import Literal

import numpy as np

try:
    from numba import njit
except ImportError:
    njit = None


Cigar = tuple[tuple[str, int], ...]
Overhang = Literal["softclip", "indel", "leading_indel"]
HAPLOTYPE_SCORES = (200, -150, -260, -11)
DANGLING_SCORES = (25, -50, -110, -6)
_READ_TO_HAPLOTYPE_SCORES = (10, -15, -30, -5)
_PAD = b"N" * 10


def compact(operations: Iterable[tuple[str, int]]) -> Cigar:
    cigar: list[tuple[str, int]] = []
    for operation, length in operations:
        if not length:
            continue
        if cigar and cigar[-1][0] == operation:
            cigar[-1] = operation, cigar[-1][1] + length
        else:
            cigar.append((operation, length))
    return tuple(cigar)


def _alignment_matrix(reference: bytes, alternate: bytes, scores: tuple[int, int, int, int], penalize_start: bool):
    n, m = len(reference), len(alternate)
    match, mismatch, opening, extension = scores
    previous = [0] + [opening + (j - 1) * extension if penalize_start else 0 for j in range(1, m + 1)]
    vertical = [-10**9] * (m + 1)
    vertical_lengths = [0] * (m + 1)
    traceback = np.zeros((n + 1, m + 1), dtype=np.int32)
    best_row, best_score = 0, float("-inf")
    for row, ref_base in enumerate(reference, 1):
        current = [opening + (row - 1) * extension if penalize_start else 0] + [0] * m
        trace = traceback[row]
        horizontal, horizontal_length = -10**9, 0
        for column, alt_base in enumerate(alternate, 1):
            start_deletion = previous[column] + opening
            vertical[column] += extension
            if start_deletion > vertical[column]:
                vertical[column] = start_deletion
                vertical_lengths[column] = 1
            else:
                vertical_lengths[column] += 1

            start_insertion = current[column - 1] + opening
            horizontal += extension
            if start_insertion > horizontal:
                horizontal = start_insertion
                horizontal_length = 1
            else:
                horizontal_length += 1

            diagonal = previous[column - 1] + (match if ref_base == alt_base else mismatch)
            deletion = vertical[column]
            if diagonal >= max(deletion, horizontal):
                current[column] = max(-10**8, diagonal)
            elif horizontal >= deletion:
                current[column] = max(-10**8, horizontal)
                trace[column] = -horizontal_length
            else:
                current[column] = max(-10**8, deletion)
                trace[column] = vertical_lengths[column]
        previous = current
        if current[m] >= best_score:
            best_row, best_score = row, current[m]
    return traceback, previous, best_row, best_score


_traceback = njit(cache=True, nogil=True)(_alignment_matrix) if njit is not None else _alignment_matrix


def _single_mismatch_offset(reference: bytes, alternate: bytes) -> int:
    length = len(alternate)
    # A full-length match with one substitution loses 25 points. A gap
    # loses at least 30 points, but clipping up to two bases can win at an edge.
    if (length < 16 or len(reference) < length
            or reference.startswith((alternate[1:], alternate[2:]))
            or reference.endswith((alternate[:-1], alternate[:-2]))):
        return -1
    midpoint = length // 2
    query = int.from_bytes(alternate, "little")
    best = -1
    for begin, end in ((0, midpoint), (midpoint, length)):
        piece = alternate[begin:end]
        first = len(reference) - length + end
        while (at := reference.rfind(piece, begin, first)) >= 0:
            start = at - begin
            if start <= best:
                break
            different = query ^ int.from_bytes(reference[start:start + length], "little")
            if different:
                shift = ((different.bit_length() - 1) // 8) * 8
                if (different >> shift) << shift == different:
                    best = start
                    break
            first = at + len(piece) - 1
    return best


def affine_alignment(
    reference: bytes, alternate: bytes, scores: tuple[int, int, int, int], overhang: Overhang,
) -> tuple[Cigar, int]:
    """Return operations and reference offset with GATK's transition and endpoint ties."""
    n, m = len(reference), len(alternate)
    if not n or not m:
        raise ValueError("Both alignment sequences must be nonempty")
    if overhang == "softclip":
        if (offset := reference.rfind(alternate)) != -1:
            return (("M", m),), offset
        if scores == _READ_TO_HAPLOTYPE_SCORES and (offset := _single_mismatch_offset(reference, alternate)) >= 0:
            return (("M", m),), offset
    traceback, previous, best_row, best_score = _traceback(reference, alternate, scores, overhang != "softclip")

    row, column = (n if overhang == "indel" else best_row), m
    if overhang == "softclip":
        for right in range(1, m + 1):
            score = previous[right]
            if score > best_score or (score == best_score and abs(n - right) < abs(row - column)):
                row, column, best_score = n, right, score
    reverse = [("S", m - column)] if column < m else []
    while row and column:
        step = int(traceback[row, column])
        if step > 0:
            reverse.append(("D", step))
            row -= step
        elif step < 0:
            reverse.append(("I", -step))
            column += step
        else:
            reverse.append(("M", 1))
            row -= 1
            column -= 1
    if overhang == "softclip":
        reverse.append(("S", column))
        return compact(reversed(reverse)), row
    reverse.extend((("D", row), ("I", column)))
    return compact(reversed(reverse)), 0


def ordered_indels(operations: Iterable[tuple[str, int]]) -> Cigar:
    """Represent adjoining deletions and insertions in the same order."""
    result = []
    deleted = inserted = 0
    for operation, length in operations:
        if operation == "D":
            deleted += length
        elif operation == "I":
            inserted += length
        elif length:
            result.extend((("D", deleted), ("I", inserted), (operation, length)))
            deleted = inserted = 0
    result.extend((("D", deleted), ("I", inserted)))
    return compact(result)


def terminal_deletions(cigar: Cigar) -> tuple[Cigar, int, int]:
    ops = list(cigar)
    leading = ops.pop(0)[1] if ops and ops[0][0] == "D" else 0
    last = len(ops) - 1
    if last >= 0 and ops[last][0] == "I":
        last -= 1
    trailing = ops.pop(last)[1] if last >= 0 and ops[last][0] == "D" else 0
    return tuple(ops), leading, trailing


def clip_padding(cigar: Cigar, start: int, end: int) -> tuple[Cigar, int, int]:
    offset = 0
    retained = []
    for operation, length in cigar:
        if operation == "D":
            if start <= offset <= end:
                retained.append((operation, length))
        else:
            overlap = max(0, min(end, offset + length) - max(start, offset))
            retained.append((operation, overlap))
            offset += length
    return terminal_deletions(ordered_indels(retained))


_CIGAR_TRANSITIONS = {
    ("M", "M"): ("M", 1, 1), ("M", "I"): ("I", 1, 1), ("M", "D"): ("D", 0, 1),
    ("D", "M"): ("D", 1, 1), ("D", "I"): (None, 1, 1), ("D", "D"): ("D", 0, 1),
    ("I", "M"): ("I", 1, 0), ("I", "I"): ("I", 1, 0), ("I", "D"): ("I", 1, 0),
}
_CANONICAL_OPERATOR = {"M": "M", "=": "M", "X": "M", "I": "I", "S": "I", "D": "D"}


def compose_cigars(query_to_haplotype: Cigar, haplotype_to_reference: Cigar) -> Cigar:
    """Project an aligned read onto the reference through the haplotype CIGAR."""
    if not query_to_haplotype or not haplotype_to_reference:
        return ()
    left = iter(query_to_haplotype)
    right = iter(haplotype_to_reference)
    op1, rem1 = next(left)
    op2, rem2 = next(right)
    result = []
    while rem1 and rem2:
        operation, consume1, consume2 = _CIGAR_TRANSITIONS[_CANONICAL_OPERATOR[op1], _CANONICAL_OPERATOR[op2]]
        length = min(rem1, rem2) if consume1 and consume2 else (rem1 if consume1 else rem2)
        if operation is not None:
            result.append((operation, length))
        rem1 -= length * consume1
        rem2 -= length * consume2
        if not rem1:
            op1, rem1 = next(left, ("", 0))
        if not rem2:
            op2, rem2 = next(right, ("", 0))
    return terminal_deletions(ordered_indels(result))[0]


def left_align_indels(
    cigar: Cigar, reference: bytes, alternate: bytes, reference_start: int,
) -> tuple[Cigar, int, int]:
    if not any(operation in ("I", "D") for operation, _ in cigar):
        return cigar, 0, 0
    ref_end = ref_left = reference_start + sum(size for operation, size in cigar if operation != "I")
    alt_end = alt_left = len(alternate)
    if ref_end > len(reference):
        raise ValueError("CIGAR extends beyond reference")

    reverse = []
    for index in range(len(cigar) - 1, -1, -1):
        operation, length = cigar[index]
        if operation == "I":
            alt_left -= length
            continue
        if operation == "D":
            ref_left -= length
            continue
        if ref_left == ref_end and alt_left == alt_end:
            reverse.append(("M", length))
            ref_left -= length
            ref_end -= length
            alt_left -= length
            alt_end -= length
            continue

        right_matches = 0
        while min(ref_end - ref_left, alt_end - alt_left) > 0 and reference[ref_end - 1] == alternate[alt_end - 1]:
            ref_end -= 1
            alt_end -= 1
            right_matches += 1
        shift = 0
        while min(ref_end - ref_left, alt_end - alt_left) > 0 and reference[ref_left] == alternate[alt_left]:
            ref_left += 1
            alt_left += 1
            shift -= 1
        while (shift < length and reference[ref_left - 1] == alternate[alt_left - 1]
               and reference[ref_end - 1] == alternate[alt_end - 1]):
            ref_left -= 1
            alt_left -= 1
            ref_end -= 1
            alt_end -= 1
            shift += 1
            right_matches += 1

        reverse.append(("M", right_matches))
        extra_left = max(0, -shift)
        remaining = length - max(0, shift)
        if index == 0 or shift < length:
            reverse.extend((("D", ref_end - ref_left), ("I", alt_end - alt_left)))
            ref_left -= extra_left + remaining
            alt_left -= extra_left + remaining
            ref_end, alt_end = ref_left, alt_left
        reverse.extend((("M", extra_left), ("M", remaining)))

    reverse.extend((("D", ref_end - ref_left), ("I", alt_end - alt_left)))
    return terminal_deletions(ordered_indels(reversed(reverse)))


def project_read(query: bytes, haplotype: bytes, haplotype_cigar: Cigar, reference: bytes) -> tuple[int, Cigar]:
    """Align a trimmed read to a haplotype and return its reference-relative placement."""
    read_cigar, offset = affine_alignment(haplotype, query, _READ_TO_HAPLOTYPE_SCORES, "softclip")
    reference_start = 0
    remaining = offset
    for operation, length in haplotype_cigar:
        if not remaining:
            break
        if operation == "D":
            reference_start += length
            continue
        consumed = min(remaining, length)
        if operation == "M":
            reference_start += consumed
        remaining -= consumed
    padded = compact((*haplotype_cigar, ("M", 1000)))
    tail, _, _ = clip_padding(padded, offset, len(haplotype) + 1000)
    projected = compose_cigars(read_cigar, tail)
    if reference_start + sum(length for op, length in projected if op != "I") > len(reference):
        return reference_start, ()
    aligned, removed, _ = left_align_indels(projected, reference, query, reference_start)
    return reference_start + removed, aligned


def haplotype_cigar(reference: bytes, alternate: bytes, overhang: Overhang = "softclip") -> Cigar | None:
    """Align a candidate across its full padded-reference interval."""
    if reference == alternate:
        return compact((("M", len(reference)),))
    if not alternate:
        return (("D", len(reference)),)
    padded, offset = affine_alignment(_PAD + reference + _PAD, _PAD + alternate + _PAD, HAPLOTYPE_SCORES, overhang)
    if offset != 0 or any(operation == "S" for operation, _ in padded):
        return None
    trimmed, lead, trail = clip_padding(padded, len(_PAD), len(_PAD) + len(alternate))
    if trail:
        trimmed += (("D", trail),)
    if lead + sum(size for operation, size in trimmed if operation != "I") != len(reference):
        return None
    aligned, removed_lead, removed_trail = left_align_indels(trimmed, reference, alternate, lead)
    return compact((("D", lead + removed_lead), *aligned, ("D", removed_trail)))


def format_cigar(cigar: Cigar | None) -> str | None:
    return None if cigar is None else "".join(f"{length}{operation}" for operation, length in cigar)
