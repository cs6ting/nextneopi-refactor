"""Optional exact AVX-512 batch scoring for linear human V/J read alignment."""

from ctypes import CDLL, c_int, c_size_t, c_void_p
from dataclasses import dataclass
from functools import lru_cache
from math import ceil
import os
from pathlib import Path
from platform import machine, system
from shutil import which
from subprocess import CalledProcessError, run
from tempfile import TemporaryDirectory

import numpy as np

from .immune_seed_filter import READ_SCORING


_LANES = 64
_SATURATED = 255
_DNA = frozenset("ACGTN")

# A tile is transposed so each vector contains the same reference column from
# 64 independent alignments. Byte saturation is observable in each lane and
# the caller rescans those lanes at full precision. No sequence is compiled.
_KERNEL = r"""
#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

int immune_batch_available(void) {
    return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw");
}

__attribute__((target("avx512f,avx512bw")))
void immune_batch_scores(const uint8_t *query, size_t query_length,
                         const uint8_t *references, const size_t *widths,
                         size_t tiles, const uint8_t *endpoint_floors, uint8_t *row, uint8_t *output,
                         uint16_t *query_ends, uint16_t *ref_ends) {
    const __m512i zero = _mm512_setzero_si512();
    const __m512i reward = _mm512_set1_epi8(5);
    const __m512i mismatch = _mm512_set1_epi8(11);
    const __m512i gap = _mm512_set1_epi8(21);
    for (size_t tile = 0; tile < tiles; ++tile) {
        const size_t width = widths[tile];
        const size_t width_bytes = width * 64;
        const __m512i floor = endpoint_floors == NULL ? zero : _mm512_loadu_si512(endpoint_floors + tile * 64);
        memset(row, 0, width_bytes);
        __m512i best = zero;
        __m512i query_end_lo = zero, query_end_hi = zero;
        __m512i ref_end_lo = zero, ref_end_hi = zero;
        for (size_t i = 0; i < query_length; ++i) {
            /* The sentinel matches neither a reference nucleotide nor padding. */
            const __m512i query_base = _mm512_set1_epi8(query[i] == 'N' ? -1 : (char)query[i]);
            __m512i diagonal = zero;
            __m512i left = zero;
            __m512i row_best = best;
            size_t j = 0;
            for (; j + 4 * 64 <= width_bytes; j += 4 * 64) {
                /* Compute four diagonal scores before walking the chain of
                   left-dependent indel scores in the original column order. */
                __m512i above[4], substitute[4];
                for (size_t k = 0; k < 4; ++k) {
                    const size_t column = j + k * 64;
                    const __m512i ref = _mm512_loadu_si512(references + column);
                    above[k] = _mm512_loadu_si512(row + column);
                    const __mmask64 equal = _mm512_cmpeq_epi8_mask(query_base, ref);
                    substitute[k] = _mm512_mask_adds_epu8(
                        _mm512_subs_epu8(diagonal, mismatch), equal, diagonal, reward);
                    diagonal = above[k];
                }
                for (size_t k = 0; k < 4; ++k) {
                    const __m512i indel = _mm512_subs_epu8(_mm512_max_epu8(above[k], left), gap);
                    left = _mm512_max_epu8(substitute[k], indel);
                    _mm512_storeu_si512(row + j + k * 64, left);
                    row_best = _mm512_max_epu8(row_best, left);
                }
            }
            for (; j < width_bytes; j += 64) {
                const __m512i ref = _mm512_loadu_si512(references + j);
                const __m512i above = _mm512_loadu_si512(row + j);
                const __mmask64 equal = _mm512_cmpeq_epi8_mask(query_base, ref);
                const __m512i substitute = _mm512_mask_adds_epu8(
                    _mm512_subs_epu8(diagonal, mismatch), equal, diagonal, reward);
                const __m512i indel = _mm512_subs_epu8(_mm512_max_epu8(above, left), gap);
                left = _mm512_max_epu8(substitute, indel);
                _mm512_storeu_si512(row + j, left);
                row_best = _mm512_max_epu8(row_best, left);
                diagonal = above;
            }
            const __mmask64 improves = _mm512_cmp_epu8_mask(row_best, best, _MM_CMPINT_GT);
            __mmask64 remaining = improves & _mm512_cmp_epu8_mask(row_best, floor, _MM_CMPINT_GE);
            if (remaining) {
                /* Only an improving row can change the earliest maximum.
                   Scan complete scores left to right and take its first hit. */
                const __m512i query_end = _mm512_set1_epi16((uint16_t)(i + 1));
                query_end_lo = _mm512_mask_mov_epi16(query_end_lo, (__mmask32)remaining, query_end);
                query_end_hi = _mm512_mask_mov_epi16(query_end_hi, (__mmask32)(remaining >> 32), query_end);
                for (size_t j = 0; j < width_bytes && remaining; j += 64) {
                    const __m512i scores = _mm512_loadu_si512(row + j);
                    const __mmask64 first = _mm512_mask_cmpeq_epi8_mask(remaining, scores, row_best);
                    if (first) {
                        const __m512i ref_end = _mm512_set1_epi16((uint16_t)(j / 64 + 1));
                        ref_end_lo = _mm512_mask_mov_epi16(ref_end_lo, (__mmask32)first, ref_end);
                        ref_end_hi = _mm512_mask_mov_epi16(ref_end_hi, (__mmask32)(first >> 32), ref_end);
                        remaining &= ~first;
                    }
                }
            }
            best = row_best;
        }
        _mm512_storeu_si512(output + tile * 64, best);
        _mm512_storeu_si512(query_ends + tile * 64, query_end_lo);
        _mm512_storeu_si512(query_ends + tile * 64 + 32, query_end_hi);
        _mm512_storeu_si512(ref_ends + tile * 64, ref_end_lo);
        _mm512_storeu_si512(ref_ends + tile * 64 + 32, ref_end_hi);
        references += width_bytes;
    }
}

/* Keep the scalar loop alignment independent of the batch scorer's size. */
__attribute__((aligned(64)))
int immune_read_trace(const uint8_t *query, size_t query_length,
                      const uint8_t *reference, size_t reference_length,
                      int peak, uint8_t *trace, size_t *bounds, int32_t *projection) {
    const size_t width = reference_length + 1;
    int *row = calloc(width, sizeof(*row));
    if (row == NULL) {
        return 0;
    }
    for (size_t i = 1; i <= query_length; ++i) {
        int diagonal = 0;
        int left = 0;
        for (size_t j = 1; j < width; ++j) {
            const int above = row[j];
            const int match = query[i - 1] == reference[j - 1] && query[i - 1] != 'N';
            const int substitute = diagonal + (match ? 5 : -11);
            const int insertion = above - 21;
            const int deletion = left - 21;
            int score = substitute;
            uint8_t step = 1;
            if (insertion > score) {
                score = insertion;
                step = 2;
            }
            if (deletion > score) {
                score = deletion;
                step = 3;
            }
            if (score <= 0) {
                score = 0;
                step = 0;
            }
            trace[i * width + j] = step;
            if (score == peak) {
                bounds[0] = i;
                bounds[1] = j;
                if (projection != NULL) {
                    size_t q = i;
                    size_t r = j;
                    while (q > 0 && r > 0 && (step = trace[q * width + r]) != 0) {
                        if (step == 1) {
                            --q;
                            --r;
                            projection[r] = (int32_t)q;
                        } else if (step == 2) {
                            --q;
                        } else {
                            --r;
                        }
                    }
                    bounds[2] = q;
                    bounds[3] = r;
                }
                free(row);
                return 1;
            }
            row[j] = score;
            left = score;
            diagonal = above;
        }
    }
    free(row);
    return 0;
}
"""


@lru_cache(maxsize=1)
def _library():
    if (system() != "Linux" or machine() != "x86_64" or not hasattr(os, "memfd_create")
            or (compiler := which("cc")) is None):
        return None
    image = None
    try:
        with TemporaryDirectory(prefix="nextneopi-immune-score-") as directory:
            output = Path(directory) / "immune_batch.so"
            run(
                [compiler, "-O3", "-std=c11", "-shared", "-fPIC", "-x", "c", "-", "-o", str(output)],
                input=_KERNEL,
                text=True,
                capture_output=True,
                check=True,
            )
            binary = output.read_bytes()
        # Keep the loaded image off shared filesystems, which can hold an
        # unlinked library open and prevent the build directory from closing.
        image = os.fdopen(os.memfd_create("nextneopi-immune-score"), "wb")
        image.write(binary)
        image.flush()
        library = CDLL(f"/proc/self/fd/{image.fileno()}")
    except (OSError, CalledProcessError):
        if image is not None:
            image.close()
        return None
    library.immune_batch_available.argtypes = []
    library.immune_batch_available.restype = c_int
    if not library.immune_batch_available():
        image.close()
        return None
    library._memory_image = image
    library.immune_batch_scores.argtypes = [
        c_void_p, c_size_t, c_void_p, c_void_p, c_size_t, c_void_p, c_void_p, c_void_p, c_void_p, c_void_p,
    ]
    library.immune_batch_scores.restype = None
    library.immune_read_trace.argtypes = [
        c_void_p, c_size_t, c_void_p, c_size_t, c_int, c_void_p, c_void_p, c_void_p,
    ]
    library.immune_read_trace.restype = c_int
    return library


@dataclass(frozen=True, slots=True)
class _ScoreBatch:
    values: np.ndarray
    query_ends: np.ndarray
    ref_ends: np.ndarray


class BatchReadScores:
    def __init__(self, segments, rules, *, compact: bool = False, surviving_endpoints_only: bool = False):
        self.library = _library()
        self.compact = compact
        self.endpoint_floors = None
        if self.library is None:
            return
        groups = {}
        if compact:
            for segment in segments:
                if rules[segment.kind].scoring == READ_SCORING:
                    groups.setdefault(segment.sequence, set()).add((segment.chain, segment.kind))
            self.references = tuple(sorted(
                groups, key=lambda sequence: (tuple(sorted(groups[sequence])), len(sequence), sequence),
            ))
        else:
            self.references = tuple(sorted(
                {s.sequence for s in segments if rules[s.kind].scoring == READ_SCORING},
                key=lambda sequence: (len(sequence), sequence),
            ))
        self.indices = {reference: index for index, reference in enumerate(self.references)}
        if not self.references:
            self.library = None
            return
        tiles = []
        for first in range(0, len(self.references), _LANES):
            subjects = self.references[first:first + _LANES]
            block = np.zeros((max(map(len, subjects)), _LANES), dtype=np.uint8)
            for lane, reference in enumerate(subjects):
                block[:len(reference), lane] = np.frombuffer(reference.encode("ascii"), dtype=np.uint8)
            tiles.append(block)
        self.widths = np.array([len(tile) for tile in tiles], dtype=np.uintp)
        self.packed = np.concatenate(tiles)
        self.max_width = int(max(self.widths))
        if compact:
            self.tile_masks = [0] * len(tiles)
            self.tile_offsets = [0]
            for index, segment in enumerate(segments):
                if rules[segment.kind].scoring == READ_SCORING:
                    self.tile_masks[self.indices[segment.sequence] // _LANES] |= 1 << index
            for width in self.widths:
                self.tile_offsets.append(self.tile_offsets[-1] + int(width))
        self.segment_indices = np.array([self.indices.get(s.sequence, 0) for s in segments], dtype=np.intp)
        self.thresholds = np.array([
            rules[s.kind].minimum_score if rules[s.kind].scoring == READ_SCORING else -1
            for s in segments
        ])
        if surviving_endpoints_only:
            # All scores are retained. Only unsaturated lanes that can reach
            # a segment's threshold need their endpoint for traceback.
            self.endpoint_floors = np.full(len(tiles) * _LANES, _SATURATED, dtype=np.uint8)
            for segment in segments:
                rule = rules[segment.kind]
                if rule.scoring == READ_SCORING:
                    index = self.indices[segment.sequence]
                    floor = ceil(min(_SATURATED, max(0, rule.minimum_score)))
                    self.endpoint_floors[index] = min(self.endpoint_floors[index], floor)

    def scores(self, sequence, candidates, *, full_candidates=None):
        """Return lane scores and a candidate mask, or defer to the scalar path."""
        # Keep the same SIMD-versus-scalar decision after pruning whole groups.
        full_candidates = candidates if full_candidates is None else full_candidates
        if (self.library is None or not sequence or full_candidates.bit_count() < max(1, len(self.references) // 4)
                or max(len(sequence), self.max_width) > np.iinfo(np.uint16).max or set(sequence) - _DNA):
            return None, candidates
        data = sequence.encode("ascii")
        row = np.empty((self.max_width, _LANES), dtype=np.uint8)
        allocate = np.zeros if self.compact else np.empty
        scores = allocate(len(self.widths) * _LANES, dtype=np.uint8)
        query_ends = allocate(len(scores), dtype=np.uint16)
        ref_ends = allocate(len(scores), dtype=np.uint16)
        if self.compact:
            start = None
            for index, mask in enumerate((*self.tile_masks, 0)):
                if mask & candidates:
                    if start is None:
                        start = index
                elif start is not None:
                    self._tile_run(data, start, index, row, scores, query_ends, ref_ends)
                    start = None
        else:
            self._tile_run(data, 0, len(self.widths), row, scores, query_ends, ref_ends)
        by_segment = scores[self.segment_indices]
        keep = (by_segment == _SATURATED) | (by_segment >= self.thresholds)
        return (_ScoreBatch(scores, query_ends, ref_ends),
                candidates & int.from_bytes(np.packbits(keep, bitorder="little").tobytes(), "little"))

    def _tile_run(self, data, start, stop, row, scores, query_ends, ref_ends):
        columns = self.tile_offsets[start] if self.compact else 0
        offset = start * _LANES
        self.library.immune_batch_scores(
            data, len(data), self.packed.ctypes.data + columns * _LANES,
            self.widths.ctypes.data + start * self.widths.itemsize, stop - start,
            None if self.endpoint_floors is None else self.endpoint_floors.ctypes.data + offset,
            row.ctypes.data, scores.ctypes.data + offset,
            query_ends.ctypes.data + offset * query_ends.itemsize, ref_ends.ctypes.data + offset * ref_ends.itemsize,
        )

    def score(self, scores, reference, scoring):
        if scores is None or scoring != READ_SCORING:
            return None
        score = int(scores.values[self.indices[reference]])
        return None if score == _SATURATED else score

    def ending(self, scores, reference):
        index = self.indices[reference]
        return int(scores.query_ends[index]), int(scores.ref_ends[index])


def _trace_to_peak(sequence, reference, peak, projection=None, ending=None):
    library = _library()
    if library is None:
        return None
    query, target = sequence.encode("ascii"), reference.encode("ascii")
    query_limit, reference_limit = len(query), len(target)
    if ending is not None:
        query_limit, reference_limit = ending
        if not (0 < query_limit <= len(query) and 0 < reference_limit <= len(target)):
            return None
    # Every predecessor of an endpoint is inside its prefix rectangle.
    # The native geometry walk stops at its edges and reads only filled cells.
    allocate = np.empty if projection is not None else np.zeros
    trace = allocate((query_limit + 1) * (reference_limit + 1), dtype=np.uint8)
    bounds = np.empty(4 if projection is not None else 2, dtype=np.uintp)
    if library.immune_read_trace(
        query, query_limit, target, reference_limit, peak, trace.ctypes.data, bounds.ctypes.data,
        projection.ctypes.data if projection is not None else None,
    ):
        positions = tuple(map(int, bounds))
        if ending is None or positions[:2] == ending:
            return positions, trace
    return None


def exact_read_trace(sequence, reference, peak):
    """Fill the original linear traceback up to its first exact maximum."""
    if (result := _trace_to_peak(sequence, reference, peak)) is not None:
        (stop, ref_stop), trace = result
        return stop, ref_stop, memoryview(trace)
    return None


def exact_read_geometry(sequence, reference, peak, ending=None):
    """Project every reference position once for read-level allele calls."""
    projection = np.full(len(reference), -1, dtype=np.int32)
    if (result := _trace_to_peak(sequence, reference, peak, projection, ending)) is not None:
        bounds, _ = result
        return bounds, projection
    return None
