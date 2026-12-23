"""Strelka somatic indel path scoring and read-level probabilities."""

from dataclasses import dataclass, replace
from functools import lru_cache
from math import exp, log, log1p
import sys

import numpy as np
from scipy.special import bdtrc, gammainc, gammaincinv

try:
    from numba import njit
except ImportError:
    njit = None

_BASES = frozenset(b"ACGT")
_CANONICAL = bytes(int(base in _BASES) for base in range(256))
_MISMATCH = tuple(-q * log(10) / 10 - log(3) for q in range(94))
_MATCH = (float("-inf"), *(log1p(-10 ** (-q / 10)) for q in range(1, 94)))
_MISMATCH_DELTA = tuple(mismatch - match for mismatch, match in zip(_MISMATCH, _MATCH, strict=True))
_MAPPING_PRIOR = log(1.7e-10)
_CANDIDATE_ALPHA = 1e-9
_MAX_POISSON_MEAN = gammaincinv(18, _CANDIDATE_ALPHA)


@dataclass(frozen=True)
class IndelPath:
    score: float
    start: int
    end: int
    overlap: int
    # Query offset of the chosen alignment start and its haplotype coordinate.
    projection: tuple[int, int, int, int, int] | None = None
    background: tuple["IndelEdit", ...] = ()
    cigar: tuple[tuple[int, int], ...] | None = None

    def query_offset(self, point: int) -> int:
        if not self.start <= point < self.end:
            return -1
        for edit in self.background:
            if edit.start <= point < edit.end:
                return -1
            point = edit.project(point)
        if self.projection is None:
            return (point - self.start if self.cigar is None
                    else cigar_query_offset(self.start, self.cigar, point))
        query, start, breakpoint, deleted, inserted = self.projection
        if breakpoint <= point < breakpoint + deleted:
            return -1
        shift = inserted - deleted if point >= breakpoint + deleted else 0
        return query + point + shift - start

    def read_position(self, point: int, length: int, reverse: bool) -> int:
        offset = self.query_offset(point)
        if not 0 <= offset < length:
            return 0
        return length - offset - 1 if reverse else offset


def cigar_query_offset(start: int, cigar: tuple[tuple[int, int], ...], point: int) -> int:
    query = 0
    for op, length in cigar:
        if op in (0, 7, 8) and start <= point < start + length:
            return query + point - start
        if op in (0, 1, 4, 7, 8):
            query += length
        if op in (0, 2, 3, 7, 8):
            start += length
    return -1


def cigar_breakpoint_overlap(start: int, cigar: tuple[tuple[int, int], ...], left: int, right: int) -> int:
    """Measure breakpoint flanks in aligned query bases, excluding clips and deletions."""
    query = 0
    left_offset = right_offset = None
    for operation, length in cigar:
        stop = start + length if operation in (0, 2, 3, 7, 8) else start
        if left_offset is None and left <= stop:
            left_offset = query + left - start
        if right_offset is None and right < stop:
            right_offset = query + right - start
        if operation in (0, 1, 7, 8):
            query += length
        start = stop
    left_overlap = min(left_offset, query - left_offset) if left_offset is not None else 0
    right_overlap = min(right_offset, query - right_offset) if right_offset is not None else 0
    return max(0, left_overlap, right_overlap)


def pileup_covers(point: int, best: IndelPath, placements: list[IndelPath]) -> bool:
    """Drop ambiguous ends shared by paths within tenfold of the best likelihood."""
    if best.query_offset(point) < 0:
        return False
    near_best = tuple(path for path in placements if path.score >= best.score - log(10))

    def common_base(position: int) -> bool:
        offset = best.query_offset(position)
        return offset >= 0 and all(path.query_offset(position) == offset for path in near_best)

    if common_base(point):
        return True
    left = any(common_base(position) for position in range(point - 1, best.start - 1, -1))
    right = any(common_base(position) for position in range(point + 1, best.end))
    # An entirely ambiguous alignment keeps its original placement. An
    # internal conflict stays in the pileup when flanked by shared bases.
    return left == right


@dataclass(frozen=True, order=True)
class IndelEdit:
    start: int
    deleted: int
    inserted: bytes

    @property
    def end(self) -> int:
        return self.start + self.deleted

    def conflicts(self, other: "IndelEdit") -> bool:
        return self.start <= other.end and other.start <= self.end

    def project(self, point: int) -> int:
        if point >= self.end:
            return point + len(self.inserted) - self.deleted
        return min(point, self.start)

    def unproject(self, point: int) -> int:
        if point >= self.start + len(self.inserted):
            return point + self.deleted - len(self.inserted)
        return min(point, self.start)

    def apply(self, sequence: bytes) -> bytes:
        return sequence[:self.start] + self.inserted + sequence[self.end:]

    def left_normalize(self, reference: bytes, offset: int) -> "IndelEdit":
        start, inserted = self.start - offset, self.inserted
        if self.deleted and inserted:
            return self
        while start > 0:
            tail = reference[start + self.deleted - 1] if self.deleted else inserted[-1]
            if reference[start - 1] != tail or tail not in _BASES:
                break
            start -= 1
            if inserted:
                inserted = inserted[-1:] + inserted[:-1]
        return IndelEdit(start + offset, self.deleted, inserted)


def cigar_indel_observations(start: int, cigar, bases: bytes, maximum_size: int = 49, *,
                            keep_ambiguous: bool = False):
    """Extract internal indel edits and their anchor offsets on the read."""
    accepted_bases = _BASES | {ord("N")} if keep_ambiguous else _BASES
    query = index = 0
    match_indices = [i for i, (op, _) in enumerate(cigar) if op in (0, 7, 8)]
    if not match_indices:
        return
    while index < len(cigar):
        op, length = cigar[index]
        if op in (1, 2) and match_indices[0] < index < match_indices[-1]:
            left, inserted, deleted = query, 0, 0
            while index < len(cigar) and cigar[index][0] in (1, 2):
                kind, size = cigar[index]
                inserted += size if kind == 1 else 0
                deleted += size if kind == 2 else 0
                index += 1
            alternative = bases[left:left + inserted]
            if max(inserted, deleted) <= maximum_size and all(base in accepted_bases for base in alternative):
                yield IndelEdit(start, deleted, alternative), left
            query += inserted
            start += deleted
            continue
        if op in (0, 1, 4, 7, 8):
            query += length
        if op in (0, 2, 3, 7, 8):
            start += length
        index += 1


def cigar_indel_edits(start: int, cigar, bases: bytes, maximum_size: int = 49, *, keep_ambiguous: bool = False):
    for edit, _ in cigar_indel_observations(start, cigar, bases, maximum_size, keep_ambiguous=keep_ambiguous):
        yield edit


def _clean_cigar(cigar):
    cleaned = []
    for op, length in cigar:
        if not length:
            continue
        if op in (7, 8):
            op = 0
        if cleaned and cleaned[-1][0] == op:
            cleaned[-1] = op, cleaned[-1][1] + length
        else:
            cleaned.append((op, length))
    return cleaned


def _normalize_internal_indels(cigar, bases, reference, start, collapse):
    normalized = []
    query, mapped, i = 0, start, 0
    changed = False
    while i < len(cigar):
        op, length = cigar[i]
        if op in (1, 2):
            inserted = deleted = 0
            j = i
            while j < len(cigar) and cigar[j][0] in (1, 2):
                kind, size = cigar[j]
                if kind == 1:
                    inserted += size
                else:
                    deleted += size
                j += 1
            if normalized and normalized[-1][0] == 0 and j < len(cigar) and cigar[j][0] == 0:
                left, right = 0, 0
                if collapse:
                    limit = min(deleted, inserted)
                    while right < limit and bases[query + inserted - right - 1] == reference[mapped + deleted - right - 1]:
                        right += 1
                    while left + right < limit and bases[query + left] == reference[mapped + left]:
                        left += 1
                else:
                    shift = 0
                    while shift < normalized[-1][1]:
                        q, r = query - shift - 1, mapped - shift - 1
                        if bases[q] == reference[r] and bases[q + inserted] != reference[r + deleted]:
                            break
                        shift += 1
                    left, right = -shift, shift
                if left or right:
                    changed = True
                    normalized[-1] = 0, normalized[-1][1] + left
                    remaining = left + right
                    normalized.extend(((2, deleted - remaining), (1, inserted - remaining),
                                       (0, cigar[j][1] + right)))
                    query += inserted + cigar[j][1]
                    mapped += deleted + cigar[j][1]
                    i = j + 1
                    continue
            normalized.extend(cigar[i:j])
            query += inserted
            mapped += deleted
            i = j
            continue
        normalized.append((op, length))
        if op in (0, 4):
            query += length
        if op in (0, 3):
            mapped += length
        i += 1
    return _clean_cigar(normalized), changed


def _normalize_edge_indels(cigar, bases, reference, start):
    matches = [i for i, (op, _) in enumerate(cigar) if op == 0]
    if not matches:
        return start, cigar
    left = matches[0]
    if left and cigar[left - 1][0] in (1, 2):
        begin = left - 1
        while begin and cigar[begin - 1][0] in (1, 2):
            begin -= 1
        query = sum(size for op, size in cigar[:left] if op in (1, 4))
        inserted = sum(size for op, size in cigar[begin:left] if op == 1)
        start += sum(size for op, size in cigar[begin:left] if op == 2)
        matched = 0
        while (matched < min(start, inserted)
               and bases[query - 1 - matched] == reference[start - 1 - matched]):
            matched += 1
        start -= matched
        cigar[begin:left + 1] = [(1, inserted - matched), (0, cigar[left][1] + matched)]
    right = next(i for i in range(len(cigar) - 1, -1, -1) if cigar[i][0] == 0)
    if right + 1 < len(cigar) and cigar[right + 1][0] in (1, 2):
        stop = right + 2
        while stop < len(cigar) and cigar[stop][0] in (1, 2):
            stop += 1
        if stop == len(cigar) or cigar[stop][0] in (4, 5):
            query = sum(size for op, size in cigar[:right + 1] if op in (0, 1, 4))
            mapped = start + sum(size for op, size in cigar[:right + 1] if op in (0, 2, 3))
            inserted = sum(size for op, size in cigar[right + 1:stop] if op == 1)
            matched = 0
            while (matched < min(inserted, len(reference) - mapped)
                   and bases[query + matched] == reference[mapped + matched]):
                matched += 1
            cigar[right:stop] = [(0, cigar[right][1] + matched), (1, inserted - matched)]
    return start, _clean_cigar(cigar)


def normalize_input_cigar(start: int, cigar, bases: bytes, reference: bytes, offset: int = 0):
    """Collapse matching I/D bases, left-shift gaps, then clean terminal indels."""
    if not any(op in (1, 2) for op, _ in cigar):
        return start, cigar
    mapped = start - offset
    end = mapped + sum(size for op, size in cigar if op in (0, 2, 3, 7, 8))
    if not 0 <= mapped <= end <= len(reference):
        return start, cigar
    cigar = _clean_cigar(cigar)
    while True:
        cigar, collapsed = _normalize_internal_indels(cigar, bases, reference, mapped, True)
        cigar, shifted = _normalize_internal_indels(cigar, bases, reference, mapped, False)
        if not (collapsed or shifted):
            break
    mapped, cigar = _normalize_edge_indels(cigar, bases, reference, mapped)
    return mapped + offset, cigar


def reliable_read_interval(bases: bytes, reference: bytes, offset: int, start: int, cigar) -> tuple[int, int]:
    """Exclude noisy read ends when counting evidence that promotes a CIGAR indel."""
    length = len(bases)
    forward, reverse = [0] * length, [0] * length
    ref, query = start - offset, 0
    for operation, size in cigar:
        if operation in (0, 7, 8):
            for i in range(size):
                observed = bases[query + i]
                target = reference[ref + i] if 0 <= ref + i < len(reference) else ord("N")
                if observed != ord("N") and target != ord("N"):
                    score = 2 if observed == target else -5
                    forward[query + i] += score
                    reverse[query + i] += score
        elif operation == 1:
            forward[query] -= 5
            reverse[query + size - 1] -= 5
        elif operation == 2:
            if query > 0:
                forward[query - 1] -= 5
            if query < length:
                reverse[query] -= 5
        if operation in (0, 1, 4, 7, 8):
            query += size
        if operation in (0, 2, 3, 7, 8):
            ref += size
    begin, end = 0, length
    fsum = rsum = 0
    fmin = rmin = -11
    for i, (fscore, rscore) in enumerate(zip(forward, reversed(reverse), strict=True)):
        fsum += fscore
        rsum += rscore
        if fsum <= fmin:
            fmin, begin = fsum, i + 1
        if rsum <= rmin:
            rmin, end = rsum, length - i - 1
    return (begin, end) if begin < end else (0, 0)


def mismatch_offsets(sequence: bytes, reference: bytes):
    """Yield the differing byte positions in equal-length aligned slices."""
    changes = int.from_bytes(sequence, "little") ^ int.from_bytes(reference, "little")
    while changes:
        offset = ((changes & -changes).bit_length() - 1) // 8
        yield offset
        changes &= ~(255 << (8 * offset))


def _matched_sum(bases, qualities):
    score = 0.0
    for i in range(len(bases)):
        if _CANONICAL[bases[i]]:
            score += _MATCH[min(93, qualities[i])]
    return score


# CPython 3.12 introduced compensated summation. Keep its native sum there.
_fast_match_sum = (njit(cache=True, nogil=True)(_matched_sum)
                   if njit is not None and sys.implementation.name == "cpython" and sys.version_info < (3, 12)
                   else None)


@lru_cache(maxsize=4096)
def _perfect_match_score(bases: bytes, qualities: bytes) -> float:
    if _fast_match_sum is not None and len(bases) == len(qualities):
        return _fast_match_sum(bases, qualities)
    return sum(_MATCH[min(93, quality)] for base, quality in zip(bases, qualities, strict=True) if base in _BASES)


def _mismatch_score(bases: bytes, qualities: bytes, target: bytes) -> float:
    total = 0.0
    for offset in range(len(bases)):
        base = bases[offset]
        if _CANONICAL[base] and base != target[offset]:
            total += _MISMATCH_DELTA[min(93, qualities[offset])]
    return total


_fast_mismatch_score = njit(cache=True, nogil=True)(_mismatch_score) if njit is not None else None


def _score(bases: bytes, qualities: bytes, target: bytes) -> float:
    if len(bases) != len(target):
        raise ValueError("Read and target path lengths differ")
    if 0 in qualities:
        return sum((_MATCH if base == expected else _MISMATCH)[min(93, quality)]
                   for base, quality, expected in zip(bases, qualities, target, strict=True) if base in _BASES)
    score = _perfect_match_score(bases, qualities)
    if bases != target:
        if _fast_mismatch_score is None:
            score += sum(_MISMATCH_DELTA[min(93, qualities[offset])] for offset in mismatch_offsets(bases, target)
                         if bases[offset] in _BASES)
        else:
            score += _fast_mismatch_score(bases, qualities, target)
    return score


def mapped_path_score(reference: bytes, start: int, cigar, bases: bytes, qualities: bytes) -> float:
    """Base likelihood along the input CIGAR, including the soft-clip prior."""
    score = 0.0
    query = 0
    for op, length in cigar:
        stop = query + length
        if op in (0, 7, 8):
            score += _score(bases[query:stop], qualities[query:stop], reference[start:start + length])
        elif op == 1:
            score += _score(bases[query:stop], qualities[query:stop], bases[query:stop])
        elif op == 4:
            score += length * log(0.25)
        if op in (0, 1, 4, 7, 8):
            query = stop
        if op in (0, 2, 3, 7, 8):
            start += length
    return score


def pinned_path(bases: bytes, qualities: bytes, haplotype: bytes, read_start: int, read_end: int,
                breakpoint: int, deleted: int, inserted: int, *, clip: tuple[int, int] = (0, 0),
                placements: list[IndelPath] | None = None, retain_input_clips: bool = True,
                other_anchors: tuple[tuple[int, int], ...] = (),
                scores: dict[bytes, float] | None = None,
                allow_terminal_deletion: bool = False, minimum_start: int = 0) -> IndelPath | None:
    """Evaluate placements obtained by pinning either mapped end to the haplotype."""
    shift = inserted - deleted
    right = breakpoint + inserted
    best = None
    left_clip, right_clip = clip
    clip_options = ((left_clip, right_clip), (0, right_clip), (left_clip, 0), (0, 0)) if retain_input_clips else ((0, 0),)
    for retain_left, retain_right in dict.fromkeys(clip_options):
        stop = len(bases) - retain_right
        query, quality = bases[retain_left:stop], qualities[retain_left:stop]
        left = read_start - (left_clip - retain_left)
        end = read_end + (right_clip - retain_right)
        starts = []
        if left <= breakpoint:
            starts.append(left)
        if end >= breakpoint + deleted:
            starts.append(end + shift - len(query))
        for other_left, other_end in other_anchors:
            left = other_left - (left_clip - retain_left)
            end = other_end + (right_clip - retain_right)
            if left <= breakpoint:
                starts.append(left)
            if end >= breakpoint + deleted:
                starts.append(end + shift - len(query))
        cache = scores if not (retain_left or retain_right) else None
        for start in dict.fromkeys(starts):
            end = start + len(query)
            if start < minimum_start or end > len(haplotype):
                continue
            overlap = max(min(point - start, end - point) for point in (breakpoint, right))
            terminal_deletion = allow_terminal_deletion and deleted and not inserted and end == breakpoint
            if overlap <= 0 and not terminal_deletion:
                continue
            target = haplotype[start:end]
            if cache is not None and target in cache:
                score = cache[target]
            else:
                score = _score(query, quality, target)
                if cache is not None:
                    cache[target] = score
            score += (retain_left + retain_right) * log(0.25)
            if start >= right:
                reference_start = start - shift
            else:
                reference_start = min(start, breakpoint)
            candidate = IndelPath(score, reference_start, end - shift if end >= right else breakpoint, overlap,
                                  (retain_left, start, breakpoint, deleted, inserted))
            if placements is not None:
                placements.append(candidate)
            if best is None or (candidate.score, candidate.overlap) > (best.score, best.overlap):
                best = candidate
    return best


def paths_with_background(bases: bytes, qualities: bytes, reference: bytes, start: int, end: int,
                          target: IndelEdit, background: IndelEdit, clip: tuple[int, int],
                          penalty: float, *, retain_input_clips: bool = True) -> tuple[IndelPath | None, IndelPath | None]:
    """Pin both hypotheses on the same read while retaining a compatible input-CIGAR edit."""
    backbone = background.apply(reference)
    left, right = background.project(start), background.project(end)
    cut = background.project(target.start)
    edit = replace(target, start=cut)
    ref = pinned_path(bases, qualities, backbone, left, right, cut, 0, 0, clip=clip,
                      retain_input_clips=retain_input_clips)
    if target.deleted:
        right_ref = pinned_path(bases, qualities, backbone, left, right, edit.end, 0, 0, clip=clip,
                                retain_input_clips=retain_input_clips)
        if right_ref is not None and (ref is None or right_ref.score > ref.score):
            ref = right_ref
    alt = pinned_path(bases, qualities, edit.apply(backbone), left, right, cut, edit.deleted,
                      len(edit.inserted), clip=clip, retain_input_clips=retain_input_clips)

    def restore(path):
        if path is None:
            return None
        return replace(path, score=path.score + penalty, start=background.unproject(path.start),
                       end=background.unproject(path.end), background=(background,))

    return restore(ref), restore(alt)


def joint_alt_paths(bases: bytes, qualities: bytes, reference: bytes, start: int, end: int,
                    target: IndelEdit, background: IndelEdit, *,
                    require_intersection: bool = False) -> tuple[IndelPath, ...]:
    """Toggle a second candidate using both endpoints of the first candidate's alignments."""
    backbone = background.apply(reference)
    parents = []
    pinned_path(bases, qualities, backbone, start, end, background.start, background.deleted,
                len(background.inserted), placements=parents)
    edit = replace(target, start=background.project(target.start))
    haplotype = edit.apply(backbone)
    placements = []
    for parent in parents:
        if require_intersection and not any(
            parent.start < point < parent.end for point in (target.start, target.end)
        ):
            continue
        # A read end may land inside the parent's insertion. Projecting the
        # reference cutoff back into the haplotype loses its offset there.
        _, parent_start, _, _, _ = parent.projection
        pinned_path(bases, qualities, haplotype, parent_start, parent_start + len(bases),
                    edit.start, edit.deleted, len(edit.inserted), placements=placements)
    return tuple(replace(path, start=background.unproject(path.start), end=background.unproject(path.end),
                         background=(background,)) for path in placements)


@lru_cache(maxsize=4096)
def _compound_haplotype(reference: bytes, edits: tuple[IndelEdit, ...]):
    backbone = reference
    backgrounds = []
    shift = 0
    for edit in edits[:-1]:
        local = replace(edit, start=edit.start + shift)
        backbone = local.apply(backbone)
        backgrounds.append(local)
        shift += len(edit.inserted) - edit.deleted
    target = replace(edits[-1], start=edits[-1].start + shift)
    return target.apply(backbone), tuple(backgrounds), target


def compound_alt_paths(bases: bytes, qualities: bytes, reference: bytes, start: int, end: int,
                       edits: tuple[IndelEdit, ...], penalty: float, *,
                       other_anchors: tuple[tuple[int, int], ...] = (),
                       scores: dict[bytes, float] | None = None,
                       allow_terminal_deletion: bool = False) -> tuple[IndelPath, ...]:
    """Score a compatible edit set while keeping either input reference end pinned."""
    haplotype, backgrounds, target = _compound_haplotype(reference, edits)
    for edit in backgrounds:
        start, end = edit.project(start), edit.project(end)
        other_anchors = tuple((edit.project(left), edit.project(right)) for left, right in other_anchors)
    placements = []
    pinned_path(bases, qualities, haplotype, start, end, target.start, target.deleted,
                len(target.inserted), placements=placements, other_anchors=other_anchors, scores=scores,
                allow_terminal_deletion=allow_terminal_deletion)
    paths = []
    for path in placements:
        left, right = path.start, path.end
        for edit in reversed(backgrounds):
            left, right = edit.unproject(left), edit.unproject(right)
        restored = replace(path, score=path.score + penalty, start=left, end=right, background=backgrounds)
        for edit in edits:
            if left < edit.end and edit.start < right:
                continue
            if edit.deleted:
                break
            # Only a breakpoint at an edge needs query-coordinate checks.
            if edit.start == left and restored.query_offset(left) > 0:
                continue
            if edit.start == right and 0 <= restored.query_offset(right - 1) < len(bases) - 1:
                continue
            break
        else:
            paths.append(restored)
    return tuple(paths)


def error_rates(reference: bytes, breakpoint: int, deletion: bytes, insertion: bytes) -> tuple[float, float]:
    """Return the default log-linear model's ref-to-indel and indel-to-ref rates."""
    changed = deletion or insertion
    if not changed or (deletion and insertion) or len(set(changed)) != 1:
        return 5e-5, 5e-5
    base = changed[0]
    left, right = breakpoint, breakpoint + len(deletion)
    while left > 0 and reference[left - 1] == base:
        left -= 1
    while right < len(reference) and reference[right] == base:
        right += 1
    context = right - left - len(deletion)

    def rate(length: int) -> float:
        return 5e-5 * 6 ** (min(15, max(0, context + length - 1)) / 15)

    return rate(len(deletion)), rate(len(insertion))


def is_candidate_support(read_count: int, depth: int, error_rate: float) -> bool:
    depth = max(depth, read_count)
    if depth < 2 or not read_count:
        return False
    mean = depth * error_rate
    if error_rate / (1 - error_rate) <= .01 and mean < _MAX_POISSON_MEAN:
        return gammainc(min(read_count, 18), mean) < _CANDIDATE_ALPHA
    return bdtrc(read_count - 1, depth, error_rate) < _CANDIDATE_ALPHA


def allele_scores(ref: float, alt: float, ref_error: float, alt_error: float) -> tuple[float, float]:
    return max(ref, alt + log(ref_error)), max(alt, ref + log(alt_error))


def noncandidate_conflict_scores(path_score: float, observed_error: float, target_error: float) -> tuple[float, float]:
    """A conflicting non-candidate edit can be a sequencing error on either allele."""
    return path_score + log(observed_error), path_score + log(target_error)


def allele_posteriors(scores: tuple[float, ...], called_bases: int, tier2: bool) -> tuple[float, ...]:
    """Normalize allele support alongside the random-mapping hypothesis."""
    wrong_mapping = called_bases * log(0.25 if tier2 else 0.5)
    mapped = tuple(value + _MAPPING_PRIOR - log(len(scores)) for value in scores)
    total = float(np.logaddexp.reduce((*mapped, wrong_mapping)))
    return tuple(exp(value - total) for value in mapped)


def classify_support(probabilities: tuple[float, ...]) -> int:
    if probabilities[0] >= 0.51:
        return 0
    if probabilities[1] >= 0.51:
        return 1
    if any(value >= 0.51 for value in probabilities[2:]):
        return 3
    return 2


def support_class(scores: tuple[float, ...], called_bases: int, tier2: bool) -> int:
    return classify_support(allele_posteriors(scores, called_bases, tier2))


def _log_weights(fractions, opportunity, deleted, inserted):
    alt = fractions
    if opportunity:
        ref_weight = (1 - fractions) * (opportunity + min(deleted, opportunity))
        alt_weight = fractions * (opportunity + min(inserted, opportunity))
        alt = alt_weight / (ref_weight + alt_weight)
    with np.errstate(divide="ignore"):
        return np.log1p(-alt), np.log(alt)


@lru_cache(maxsize=2048)
def _grid_weights(encoded, opportunity, deleted, inserted):
    return _log_weights(np.frombuffer(encoded, dtype=np.float64), opportunity, deleted, inserted)


def read_grid(scores: tuple[float, float], fractions: np.ndarray, read_length: int,
              called_bases: int, flank: int, deleted: int, inserted: int, tier2: bool) -> np.ndarray:
    """Marginalize allele and mapping state, with the breakpoint opportunity correction."""
    opportunity = max(0, read_length + 1 - 2 * flank)
    if fractions.ndim == 1 and fractions.dtype == np.float64 and len(fractions) <= 64:
        ref_log, alt_log = _grid_weights(fractions.tobytes(), opportunity, deleted, inserted)
    else:
        ref_log, alt_log = _log_weights(fractions, opportunity, deleted, inserted)
    evidence = np.logaddexp(scores[0] + ref_log, scores[1] + alt_log)
    result = np.logaddexp(evidence + _MAPPING_PRIOR, called_bases * log(0.25 if tier2 else 0.5))
    return result - result.max()
