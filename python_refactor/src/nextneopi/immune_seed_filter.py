"""Conservative V/J candidate filtering for the native clonotype aligner."""

from collections import Counter, defaultdict
from functools import lru_cache
from math import ceil

import numpy as np

try:
    from numba import njit
except ImportError:
    njit = None

try:
    import parasail
except (ImportError, OSError):
    parasail = None


READ_SCORING = (5, -11, -21, None)
_EXACT_WORD = 3
_BASES = frozenset("ACGT")
_COUNT_LANE_BYTES = 2
_COUNT_GUARD = 1 << 15
_MAX_PACKED_WORD_COPIES = 256


def _seeds(sequence, width):
    for index in range(len(sequence) - width + 1):
        yield sequence[index:index + width]


def _shared_count_planes(words, reference_counts, candidates):
    planes = []
    for word, count in words.items():
        for mask in reference_counts.get(word, ())[:count]:
            carry = mask & candidates
            for index, plane in enumerate(planes):
                if not carry:
                    break
                planes[index] ^= carry
                carry &= plane
            if carry:
                planes.append(carry)
    return planes


def _at_least(planes, count, candidates):
    above = 0
    tied = candidates
    for bit in reversed(range(max(len(planes), count.bit_length()))):
        plane = planes[bit] if bit < len(planes) else 0
        if count & (1 << bit):
            tied &= plane
        else:
            above |= tied & plane
            tied &= ~plane
    return above | tied


class _SharedWordIndex:
    """Sum exact capped word counts in independent 16-bit reference lanes."""

    def __init__(self, counts, segments):
        self.segments = segments
        self.words = {}
        self.unit = int.from_bytes(b"\x01\x00" * segments, "little")
        mask_bytes = (segments + 7) // 8
        for word, support in counts.items():
            total = np.zeros(segments, dtype="<u2")
            prefixes = []
            for mask in support[:_MAX_PACKED_WORD_COPIES]:
                values = np.frombuffer(mask.to_bytes(mask_bytes, "little"), dtype=np.uint8)
                total += np.unpackbits(values, bitorder="little", count=segments)
                prefixes.append(int.from_bytes(total.tobytes(), "little"))
            self.words[word] = prefixes

    def overlap(self, query_words):
        # A lane cannot exceed the number of query words, so reserving its
        # high bit prevents carries during addition and borrows during test.
        if sum(query_words.values()) >= _COUNT_GUARD:
            return None
        score = 0
        for word, count in query_words.items():
            if word not in self.words:
                continue
            if count > _MAX_PACKED_WORD_COPIES:
                return None
            values = self.words[word]
            score += values[min(count, len(values)) - 1]
        return score

    def at_least(self, score, count):
        guarded = score + self.unit * (_COUNT_GUARD - count)
        bits = np.frombuffer(guarded.to_bytes(self.segments * _COUNT_LANE_BYTES, "little"), dtype="<u2")
        return int.from_bytes(np.packbits(bits >= _COUNT_GUARD, bitorder="little").tobytes(), "little")


def _word_code(word):
    code = 0
    for base in word:
        code = 4 * code + "ACGT".index(base)
    return code


class _SeedTable:
    """Exact lookup tables for the optional 5-mer mapper and 3-mer count pass."""

    @classmethod
    def create(cls, index, library):
        if (library is None or index.mapper_lengths != (5,) or _EXACT_WORD != 3
                or not 0 < len(index.segments) <= 1024
                or any(s.kind not in {"V", "J"} or set(s.sequence) - _BASES - {"N"} for s in index.segments)
                # Preserve the scalar subtraction's rounding at fractional cutoffs.
                or any(rule.scoring != READ_SCORING or not 10 < rule.minimum_score <= 255
                       or rule.minimum_score != int(rule.minimum_score)
                       for _, rule, _, _ in index.groups)):
            return None
        return cls(index, library.immune_seed_candidates)

    def __init__(self, index, kernel):
        self.kernel = kernel
        size = len(index.segments)
        self.lanes = (size + 63) // 64 * 64
        self.mapper = np.zeros((1024, self.lanes // 8), dtype=np.uint8)
        for word, mask in index.mapper.items():
            self.mapper[_word_code(word)] = np.frombuffer(mask.to_bytes(self.lanes // 8, "little"), dtype=np.uint8)
        self.counts = np.zeros((64, self.lanes), dtype=np.uint8)
        for word, counts in index.shared_words.words.items():
            # Even the largest supported threshold is 49 occurrences. Extra
            # copies above 255 cannot change whether this test passes.
            totals = np.frombuffer(counts[-1].to_bytes(2 * size, "little"), dtype="<u2")
            self.counts[_word_code(word), :size] = np.minimum(totals, 255)
        self.minimum = np.full((64, self.lanes), 65535, dtype=np.uint16)
        self.threshold = np.zeros(self.lanes, dtype=np.uint8)
        for mask, rule, distances, extension in index.groups:
            # Segments are sorted by chain and kind. The distance condition
            # applies to the entire group, not to the allele with the seed.
            group = slice((mask & -mask).bit_length() - 1, mask.bit_length())
            self.threshold[group] = ceil((rule.minimum_score - 10) / 5)
            for word, distance in distances.items():
                # d <= n + floor((5*n - score)/21) + extension iff
                # 26*n >= 21*(d - extension) + ceil(score).
                bound = (21 * (distance - extension) + ceil(rule.minimum_score) + 25) // 26
                required = max(ceil(rule.minimum_length), ceil(rule.minimum_score / 5), bound)
                self.minimum[_word_code(word), group] = min(65535, required)

    def candidates(self, sequence):
        if not sequence.isascii() or len(sequence) >= 65535:
            return None
        result = np.empty(self.lanes // 64, dtype=np.uint64)
        if self.kernel(sequence.encode("ascii"), len(sequence), self.lanes, self.mapper.ctypes.data,
                       self.counts.ctypes.data, self.minimum.ctypes.data, self.threshold.ctypes.data,
                       result.ctypes.data):
            return int.from_bytes(result.tobytes(), "little")
        return None


class ReceptorSeedIndex:
    """Use the existing mapper words, then safe count and boundary bounds."""

    def __init__(self, segments, rules, extend_tcr):
        self.segments = tuple(sorted(segments, key=lambda s: (s.chain, s.kind, s.name, s.sequence)))
        self.mapper = defaultdict(int)
        self.mapper_lengths = tuple(sorted({rules[kind].seed_length for kind in "VJ"}))
        groups = defaultdict(int)
        reference_counts = defaultdict(list)
        boundaries = defaultdict(dict)
        extensions = defaultdict(int)
        for index, segment in enumerate(self.segments):
            bit = 1 << index
            key = segment.chain, segment.kind
            groups[key] |= bit
            rule = rules[segment.kind]
            if extend_tcr and segment.chain.startswith("TR") and segment.anchor is not None:
                extensions[key] = max(extensions[key], segment.anchor + 3 if segment.kind == "J" else 7)
            for seed in set(_seeds(segment.sequence, rule.seed_length)):
                if "N" not in seed:
                    self.mapper[seed] |= bit
            if rule.scoring != READ_SCORING or not rule.minimum_score > 10 or segment.anchor is None:
                continue
            words = Counter()
            distances = boundaries[key]
            for offset, seed in enumerate(_seeds(segment.sequence, _EXACT_WORD)):
                if "N" in seed:
                    continue
                words[seed] += 1
                distance = abs(offset - segment.anchor)
                distances[seed] = min(distances.get(seed, distance), distance)
            for seed, count in words.items():
                support = reference_counts[seed]
                support.extend([0] * (count - len(support)))
                for level in range(count):
                    support[level] |= bit
        self.reference_counts = dict(reference_counts)
        self.shared_words = _SharedWordIndex(self.reference_counts, len(self.segments))
        self.groups = tuple(
            (mask, rules[kind], boundaries.get((chain, kind), {}), extensions[chain, kind])
            for (chain, kind), mask in groups.items()
        )

    def select(self, sequence, table=None):
        if table is not None and (selected := table.candidates(sequence)) is not None:
            return selected
        return self.eligible_candidates(sequence, self.mapper_candidates(sequence))

    def batch_table(self, library):
        return _SeedTable.create(self, library)

    def mapper_candidates(self, sequence):
        mask = 0
        for length in self.mapper_lengths:
            for seed in _seeds(sequence, length):
                mask |= self.mapper.get(seed, 0)
        return mask

    def eligible_candidates(self, sequence, candidates):
        if not candidates:
            return 0
        words = Counter(_seeds(sequence, _EXACT_WORD))
        score_room = len(sequence) * READ_SCORING[0]
        retained = 0
        planes = None
        overlap = None
        counted = False
        thresholds = {}
        for mask, rule, distances, extension in self.groups:
            available = candidates & mask
            if not available or len(sequence) < rule.minimum_length:
                continue
            if rule.scoring != READ_SCORING or not rule.minimum_score > 10:
                retained |= available
                continue
            if score_room < rule.minimum_score:
                continue
            # A hit can traverse at most len(read) reference diagonals plus the
            # deletions its remaining score can pay for. The anchor can also
            # sit beyond an extendable TCR hit.
            radius = len(sequence) + int((score_room - rule.minimum_score) // 21) + extension
            # Drop only a whole group here. Unanchored hits in any group
            # that survives can still affect its relative score and ranking.
            if not any(distances.get(word, radius + 1) <= radius for word in words):
                continue
            # Each exact run contributes at most two matches plus one per
            # overlapping 3-mer. Separating runs costs at least 11, which
            # exceeds the 10 points from two matches. Shared occurrence
            # counts can only overestimate the 3-mers on the alignment.
            count = ceil((rule.minimum_score - 10) / 5)
            if not counted:
                overlap = self.shared_words.overlap(words)
                counted = True
            if overlap is None:
                if planes is None:
                    planes = _shared_count_planes(words, self.reference_counts, candidates)
                retained |= _at_least(planes, count, available)
            else:
                if count not in thresholds:
                    thresholds[count] = self.shared_words.at_least(overlap, count)
                retained |= thresholds[count] & available
        return retained

    def iter_segments(self, mask):
        while mask:
            lowest = mask & -mask
            yield self.segments[lowest.bit_length() - 1]
            mask ^= lowest


def _linear_score_reaches(query, reference, cutoff):
    rows = np.zeros((2, len(reference) + 1), dtype=np.int32)
    previous, current = rows
    for base in query:
        for index, letter in enumerate(reference, 1):
            substitution = 5 if base == letter and base != 78 else -11
            score = max(0, previous[index - 1] + substitution, previous[index] - 21, current[index - 1] - 21)
            if score >= cutoff:
                return True
            current[index] = score
        previous, current = current, previous
    return False


_compiled_score_reaches = njit(cache=True, nogil=True)(_linear_score_reaches) if njit is not None else None


@lru_cache(maxsize=1)
def _substitution_matrix():
    matrix = parasail.matrix_create("ACGTN", 5, -11)
    unknown = int(matrix.mapper[ord("N")])
    matrix.set_value(unknown, unknown, -11)
    return matrix


class ReadScoreFilter:
    """Reject subthreshold default V/J hits before allocating a traceback."""

    def __init__(self, sequence):
        self.profile = None
        self.query = None
        if not sequence:
            return
        if parasail is not None and set(sequence) <= _BASES | {"N"}:
            self.profile = parasail.profile_create_16(sequence, _substitution_matrix())
        elif _compiled_score_reaches is not None and sequence.isascii():
            self.query = sequence.encode("ascii")

    def screen(self, reference, scoring, cutoff):
        """Return candidate eligibility and the exact score when available."""
        if scoring != READ_SCORING or not cutoff > 0:
            return True, None
        if len(reference) * 5 < cutoff:
            return False, None
        if self.profile is not None:
            # Gap open and extension are equal, giving the original linear
            # recurrence. Saturation leaves the full-precision path in charge.
            result = parasail.sw_scan_profile_16(self.profile, reference, 21, 21)
            if not result.saturated:
                return result.score >= cutoff, result.score
        if self.query is not None:
            return bool(_compiled_score_reaches(self.query, reference.encode("ascii"), cutoff)), None
        return True, None
