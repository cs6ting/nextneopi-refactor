"""Optional conservative anchor screening for the native V/J read aligner."""

from collections import defaultdict
from ctypes import CDLL, c_size_t, c_uint, c_uint64, c_void_p
from dataclasses import dataclass
from functools import lru_cache
from math import ceil
import os
from pathlib import Path
from shutil import which
from subprocess import CalledProcessError, run
from tempfile import TemporaryDirectory

import numpy as np

from .immune_batch_score import _library as _batch_library
from .immune_seed_filter import READ_SCORING


_LANES = 64
_CODE = str.maketrans(dict(zip("ACGTN", "\x01\x02\x04\x08\x00", strict=True)))
_ALPHABET = frozenset("ACGTN")

# Align each lane to a union of bases at the same allele coordinates. A path
# that projects reference anchor r crosses column r+1. The forward and reversed
# local scores at that split bound its score, including paths with gaps.
_KERNEL = r"""
#include <immintrin.h>
#include <stdint.h>
#include <stddef.h>
#include <string.h>

/* A tile has 64 references. Each column is a mask of possible A/C/G/T. */
static inline __attribute__((always_inline,target("avx512f,avx512bw"))) __m512i
step(__m512i query, const uint8_t *ref, __m512i above, __m512i left, __m512i diagonal)
{
    const __m512i reward = _mm512_set1_epi8(5);
    const __m512i mismatch = _mm512_set1_epi8(11);
    const __m512i gap = _mm512_set1_epi8(21);
    __mmask64 match = _mm512_test_epi8_mask(query, _mm512_loadu_si512(ref));
    __m512i sub = _mm512_mask_adds_epu8(_mm512_subs_epu8(diagonal, mismatch), match, diagonal, reward);
    return _mm512_max_epu8(sub, _mm512_subs_epu8(_mm512_max_epu8(above, left), gap));
}

__attribute__((target("avx512f,avx512bw"))) uint64_t
immune_anchor_upper(const uint8_t *query, size_t n, const uint8_t *prefix, size_t n_prefix,
                    const uint8_t *suffix, size_t n_suffix, size_t prefix_anchor,
                    size_t suffix_anchor, unsigned cutoff, uint64_t active, uint64_t extend,
                    unsigned kind, unsigned project_j, uint8_t *row, uint8_t *boundary)
{
    __m512i zero = _mm512_setzero_si512();
    __m512i limit = _mm512_set1_epi8((unsigned char)cutoff);
    uint64_t keep = 0;
    /* A clipped intermediate could decay before the anchor. Such a lane
       always falls back to exact scoring, even if its boundary is low. */
    __m512i largest = zero;
    memset(row, 0, n_prefix * 64);
    _mm512_storeu_si512(boundary, zero);
    for (size_t i = 0; i < n; ++i) {
        __m512i base = _mm512_set1_epi8(query[i]);
        __m512i diagonal = zero, left = zero;
        for (size_t col = 0; col < n_prefix; ++col) {
            size_t j = 64 * col;
            __m512i above = _mm512_loadu_si512(row + j);
            left = step(base, prefix + j, above, left, diagonal);
            _mm512_storeu_si512(row + j, left);
            largest = _mm512_max_epu8(largest, left);
            diagonal = above;
        }
        _mm512_storeu_si512(boundary + (i + 1) * 64,
                           _mm512_loadu_si512(row + (prefix_anchor - 1) * 64));
    }
    /* A J extension starts where the read ends before the end of the anchor
       codon. Its entire score is in the prefix sweep. */
    if (kind == 'J' && extend) {
        size_t stop = prefix_anchor + 1 < n_prefix ? prefix_anchor + 1 : n_prefix;
        for (size_t j = 1; j <= stop; ++j) {
            __m512i score = _mm512_loadu_si512(row + (j - 1) * 64);
            keep |= extend & _mm512_cmp_epu8_mask(score, limit, _MM_CMPINT_GE);
        }
    }
    keep |= active & _mm512_cmp_epu8_mask(_mm512_loadu_si512(boundary+n*64),limit,_MM_CMPINT_GE);
    memset(row, 0, n_suffix * 64);
    for (size_t i = 0; i < n; ++i) {
        __m512i base = _mm512_set1_epi8(query[n-1-i]);
        __m512i diagonal = zero, left = zero;
        for (size_t col = 0; col < n_suffix; ++col) {
            size_t j = 64 * col;
            __m512i above = _mm512_loadu_si512(row + j);
            left = step(base, suffix + j, above, left, diagonal);
            _mm512_storeu_si512(row + j, left);
            largest = _mm512_max_epu8(largest, left);
            diagonal = above;
        }
        __m512i a = _mm512_loadu_si512(boundary + (n-1-i) * 64);
        __m512i b = _mm512_loadu_si512(row + (suffix_anchor - 1) * 64);
        keep |= active & _mm512_cmp_epu8_mask(_mm512_adds_epu8(a,b),limit,_MM_CMPINT_GE);
        if (kind == 'J' && project_j) {
            /* J may begin within the unaligned anchor codon on the forward read. */
            size_t start = suffix_anchor > 3 ? suffix_anchor - 3 : 0;
            for (size_t j = start; j < suffix_anchor; ++j) {
                __m512i score = _mm512_loadu_si512(row + j * 64);
                keep |= active & _mm512_cmp_epu8_mask(score, limit, _MM_CMPINT_GE);
            }
        }
    }
    /* A V extension starts at the start of the read, up to seven bases past
       the anchor. Its entire score is in the reversed suffix sweep. */
    if (kind == 'V' && extend) {
        size_t start = suffix_anchor > 6 ? suffix_anchor - 6 : 1;
        for (size_t j = start; j <= suffix_anchor; ++j) {
            __m512i score = _mm512_loadu_si512(row + (j - 1) * 64);
            keep |= extend & _mm512_cmp_epu8_mask(score, limit, _MM_CMPINT_GE);
        }
    }
    keep |= _mm512_cmpeq_epi8_mask(largest, _mm512_set1_epi8(-1));
    return active & keep;
}
"""


@lru_cache(maxsize=1)
def _library():
    # The exact scorer already checks the OS, compiler and CPU instruction set.
    if _batch_library() is None or (compiler := which("cc")) is None:
        return None
    image = None
    try:
        with TemporaryDirectory(prefix="nextneopi-immune-anchor-") as directory:
            output = Path(directory) / "immune_anchor.so"
            run([compiler, "-O3", "-std=c11", "-shared", "-fPIC", "-x", "c", "-", "-o", str(output)],
                input=_KERNEL, text=True, capture_output=True, check=True)
            binary = output.read_bytes()
        image = os.fdopen(os.memfd_create("nextneopi-immune-anchor"), "wb")
        image.write(binary)
        image.flush()
        library = CDLL(f"/proc/self/fd/{image.fileno()}")
    except (OSError, CalledProcessError):
        if image is not None:
            image.close()
        return None
    library._memory_image = image
    library.immune_anchor_upper.argtypes = [
        c_void_p, c_size_t, c_void_p, c_size_t, c_void_p, c_size_t, c_size_t, c_size_t,
        c_uint, c_uint64, c_uint64, c_uint, c_uint, c_void_p, c_void_p,
    ]
    library.immune_anchor_upper.restype = c_uint64
    return library


def _encode(sequence):
    return sequence.translate(_CODE).encode("ascii")


@dataclass(frozen=True, slots=True)
class _AlleleGroup:
    anchor_column: int
    bases: np.ndarray
    candidates: int
    chain_kind: int


@dataclass(frozen=True, slots=True)
class _Tile:
    prefix: np.ndarray
    suffix: np.ndarray
    prefix_anchor: int
    suffix_anchor: int
    cutoff: int
    kind: int
    extend: bool
    chain_lanes: tuple[tuple[int, int], ...]
    candidates: int
    lane_candidates: tuple[int, ...]


def _pack(groups, kind, cutoff, extend):
    groups = sorted(groups, key=lambda group: (len(group.bases), group.anchor_column))
    for start in range(0, len(groups), _LANES):
        lanes = groups[start:start + _LANES]
        prefix_anchor = max(group.anchor_column for group in lanes)
        suffix_anchor = max(len(group.bases) - group.anchor_column for group in lanes)
        prefix_extra = int(extend and kind == "J")
        prefix = np.zeros((prefix_anchor + prefix_extra, _LANES), dtype=np.uint8)
        suffix = np.zeros((suffix_anchor, _LANES), dtype=np.uint8)
        chain_lanes = defaultdict(int)
        candidates = 0
        for lane, group in enumerate(lanes):
            left = group.bases[:group.anchor_column + prefix_extra]
            start_column = prefix_anchor - group.anchor_column
            prefix[start_column:start_column + len(left), lane] = left
            right = group.bases[group.anchor_column:][::-1]
            suffix[suffix_anchor - len(right):, lane] = right
            chain_lanes[group.chain_kind] |= 1 << lane
            candidates |= group.candidates
        yield _Tile(prefix, suffix, prefix_anchor, suffix_anchor, cutoff, ord(kind), extend,
                    tuple(chain_lanes.items()), candidates, tuple(group.candidates for group in lanes))


class AnchorScoreScreen:
    """Bound the possibility of a one-sided or same-chain paired V/J hit."""

    @classmethod
    def create(cls, segments, rules, extend_tcr, *, project_j=False):
        library = _library()
        if library is None:
            return None
        return cls(library.immune_anchor_upper, segments, rules, extend_tcr, project_j=project_j)

    def __init__(self, upper, segments, rules, extend_tcr, *, project_j=False):
        self._upper = upper
        self._project_j = project_j
        self._unhandled = 0
        chains = sorted({segment.chain for segment in segments})
        flags = {(chain, kind): 1 << (2 * index + side)
                 for index, chain in enumerate(chains) for side, kind in enumerate("VJ")}
        self._v_flags = sum(flag for (_, kind), flag in flags.items() if kind == "V")
        self._all_flags = sum(flags.values())
        self._candidate_masks = defaultdict(int)
        profiles = defaultdict(lambda: defaultdict(list))
        for index, segment in enumerate(segments):
            self._candidate_masks[flags[segment.chain, segment.kind]] |= 1 << index
            rule = rules[segment.kind]
            if (rule.scoring != READ_SCORING or not 0 < rule.minimum_score <= 255
                    or segment.anchor is None or not 0 <= segment.anchor <= len(segment.sequence) - 3
                    or set(segment.sequence) - _ALPHABET):
                self._unhandled |= 1 << index
                continue
            extend = extend_tcr and segment.chain.startswith("TR")
            gene = segment.chain, segment.name.partition("*")[0], len(segment.sequence), segment.anchor
            profiles[segment.kind, ceil(rule.minimum_score), extend][gene].append((index, segment))

        self._j_tiles = []
        self._v_tiles = []
        self._v_by_chain = defaultdict(list)
        for (kind, cutoff, extend), genes in profiles.items():
            allele_groups = []
            for (chain, _, length, anchor), members in genes.items():
                bases = np.zeros(length, dtype=np.uint8)
                candidates = 0
                for index, segment in members:
                    bases |= np.frombuffer(_encode(segment.sequence), dtype=np.uint8)
                    candidates |= 1 << index
                allele_groups.append(_AlleleGroup(anchor + 1, bases, candidates, flags[chain, kind]))
            tiles = _pack(allele_groups, kind, cutoff, extend)
            if kind == "J":
                self._j_tiles.extend(tiles)
                continue
            self._v_tiles.extend(tiles)
            by_chain = defaultdict(list)
            for group in allele_groups:
                by_chain[group.chain_kind].append(group)
            for flag, groups in by_chain.items():
                self._v_by_chain[flag].extend(_pack(groups, kind, cutoff, extend))

        tiles = (*self._j_tiles, *self._v_tiles)
        self._max_columns = max((max(len(tile.prefix), len(tile.suffix)) for tile in tiles), default=0)

    def can_pair(self, flags):
        return bool(flags & (flags >> 1) & self._v_flags)

    def candidate_mask(self, flags):
        """Expand a group flag to every allele of that chain and segment kind."""
        return sum(mask for flag, mask in self._candidate_masks.items() if flag & flags)

    def j_flags(self, sequence, candidates):
        """Find each possible J group, or defer to exact scoring for unsupported input."""
        if not candidates:
            return 0
        if candidates & self._unhandled or set(sequence) - _ALPHABET:
            return None
        query = _encode(sequence)
        row = np.empty(self._max_columns * _LANES, dtype=np.uint8)
        boundary = np.empty((len(query) + 1) * _LANES, dtype=np.uint8)
        return self._scan(self._j_tiles, query, candidates, row, boundary, first=False)

    def scope_flags(self, sequence, candidates, j_flags, *, paired):
        """Keep every plausible one-sided group or both groups of each plausible pair."""
        if not candidates:
            return 0
        if j_flags is None:
            if not paired:
                return self._all_flags
            v = self._all_flags & (self._all_flags >> 1) & self._v_flags
            return v | (v << 1)
        if paired and not j_flags:
            return 0
        query = _encode(sequence)
        row = np.empty(self._max_columns * _LANES, dtype=np.uint8)
        boundary = np.empty((len(query) + 1) * _LANES, dtype=np.uint8)
        if not paired:
            return j_flags | self._scan(self._v_tiles, query, candidates, row, boundary, first=False)
        v_flags = 0
        for flag, tiles in self._v_by_chain.items():
            if flag & (j_flags >> 1):
                v_flags |= self._scan(tiles, query, candidates, row, boundary, first=True)
        return v_flags | (v_flags << 1)

    def flags(self, sequence, candidates):
        # Only emptiness and same-chain pairing are meaningful to callers.
        # Once J can contribute, only V hits on those chains can form a pair.
        if not candidates:
            return 0
        if candidates & self._unhandled or set(sequence) - _ALPHABET:
            return self._all_flags
        query = _encode(sequence)
        row = np.empty(self._max_columns * _LANES, dtype=np.uint8)
        boundary = np.empty((len(query) + 1) * _LANES, dtype=np.uint8)
        j_flags = self._scan(self._j_tiles, query, candidates, row, boundary, first=False)
        if not j_flags:
            return self._scan(self._v_tiles, query, candidates, row, boundary, first=True)
        for flag, tiles in self._v_by_chain.items():
            if flag & (j_flags >> 1):
                v_flags = self._scan(tiles, query, candidates, row, boundary, first=True)
                if v_flags:
                    return j_flags | v_flags
        return j_flags

    def _scan(self, tiles, query, candidates, row, boundary, *, first):
        flags = 0
        for tile in tiles:
            if not candidates & tile.candidates:
                continue
            query_length = len(query)
            prefix_offset = 0
            if tile.kind == ord("V") and 5 * query_length >= tile.cutoff:
                # A hit scoring at least the cutoff has at most query_length
                # diagonal steps, and each extra reference step costs 21.
                # No reportable anchor path begins before this reference window.
                radius = query_length + (5 * query_length - tile.cutoff) // 21
                prefix_offset = max(0, tile.prefix_anchor - radius)
            lanes = sum(1 << lane for lane, members in enumerate(tile.lane_candidates) if candidates & members)
            keep = self._upper(query, query_length, tile.prefix.ctypes.data + prefix_offset * _LANES,
                               len(tile.prefix) - prefix_offset, tile.suffix.ctypes.data,
                               len(tile.suffix), tile.prefix_anchor - prefix_offset,
                               tile.suffix_anchor, tile.cutoff, lanes, lanes if tile.extend else 0,
                               tile.kind, self._project_j, row.ctypes.data, boundary.ctypes.data)
            for flag, group_lanes in tile.chain_lanes:
                if keep & group_lanes:
                    flags |= flag
                    if first:
                        return flags
        return flags
