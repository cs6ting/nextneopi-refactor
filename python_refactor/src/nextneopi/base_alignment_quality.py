"""Banded glocal alignment and extended BAQ for short-read pileup."""

from array import array
from itertools import accumulate
from math import log1p

try:
    from ._baq_array import adjusted_qualities as _array_adjusted_qualities
except ImportError:
    _array_adjusted_qualities = None


MATCH_OPS = (0, 7, 8)
ERROR_PROBABILITY = array("f", (10 ** (-quality / 10) for quality in range(256)))
GAP_OPEN, GAP_EXTEND = array("f", (0.001, 0.1))
NO_STATE = (0.0, 0.0, 0.0)


def _posterior(reference: str, sequence: str, qualities: list[int], band: int):
    """Find the most probable reference column and state for each query base."""
    nr, nq = len(reference), len(sequence)
    band = max(abs(nr - nq), min(band, max(nr, nq)))
    stop = 1 / (2 * nq + 2)
    gap_open, gap_extend = GAP_OPEN, GAP_EXTEND
    mm = (1 - 2 * gap_open) * (1 - stop)
    mi = md = gap_open * (1 - stop)
    im, ii = (1 - gap_extend) * (1 - stop), gap_extend * (1 - stop)
    dm, dd = 1 - gap_extend, gap_extend
    starts = [(max(1, i - band), min(nr, i + band)) for i in range(1, nq + 1)]
    emissions = []
    for (start, end), base, quality in zip(starts, sequence, qualities, strict=True):
        error = ERROR_PROBABILITY[quality]
        emissions.append({
            k: 1.0 if base not in "ACGT" or reference[k - 1] not in "ACGT"
            else 1 - error if reference[k - 1] == base else error * 0.33333333333
            for k in range(start, end + 1)
        })

    # Forward states are scaled by the sum of each row to retain precision.
    match_start = (1 - gap_open) / nr
    insert_start = 0.25 * gap_open / nr
    forward = [{k: (value * match_start, insert_start, 0.0) for k, value in emissions[0].items()}]
    scales = [sum(m + ins for m, ins, _ in forward[0].values())]
    for emission in emissions[1:]:
        previous = forward[-1]
        scale = scales[-1]
        inv = 1 / scale if scale else 0.0
        mm_scaled, im_scaled, dm_scaled = mm * inv, im * inv, dm * inv
        mi_scaled, ii_scaled = 0.25 * mi * inv, 0.25 * ii * inv
        row = {}
        left_m = left_d = total = 0.0
        for k, value in emission.items():
            prev_m, prev_i, prev_d = previous.get(k - 1, NO_STATE)
            above_m, above_i, _ = previous.get(k, NO_STATE)
            match = value * (mm_scaled * prev_m + im_scaled * prev_i + dm_scaled * prev_d)
            insertion = mi_scaled * above_m + ii_scaled * above_i
            deletion = md * left_m + dd * left_d
            row[k] = match, insertion, deletion
            left_m, left_d = match, deletion
            total += match + insertion + deletion
        forward.append(row)
        scales.append(total)

    if not all(scales):
        return [(-1, 0, 0)] * nq
    last_scale = scales[-1]
    end_probability = sum((match / last_scale) * stop + (ins / last_scale) * stop
                          for match, ins, _ in forward[-1].values())
    if not end_probability:
        return [(-1, 0, 0)] * nq
    final = stop / last_scale / end_probability
    backward = {k: (final, final, 0.0) for k in forward[-1]}
    best = [(-1, 0, 0)] * nq
    for i in range(nq - 1, -1, -1):
        inv = 1 / scales[i]
        maximum = denominator = 0.0
        column, state = -1, 0
        for k, (match, insertion, _) in forward[i].items():
            bm, bi, _ = backward[k]
            match, insertion = inv * match * bm, inv * insertion * bi
            denominator += match + insertion
            if insertion > match:
                candidate, candidate_state = insertion, 1
            else:
                candidate, candidate_state = match, 0
            if candidate > maximum:
                maximum, column, state = candidate, k - 1, candidate_state
        if denominator:
            probability = min(1.0, maximum / denominator)
            phred = int(-4.343 * log1p(-probability) + 0.499) if probability < 1 else 99
            best[i] = column, state, 99 if phred > 100 else phred

        if i == 0:
            break
        updated = {}
        unscaled_right_del = 0.0
        inv_previous = 1 / scales[i - 1]
        for k in reversed(forward[i - 1]):
            next_match = emissions[i].get(k + 1, 0.0) * backward.get(k + 1, NO_STATE)[0]
            next_insert = 0.25 * backward.get(k, NO_STATE)[1]
            match = mm * next_match + mi * next_insert + md * unscaled_right_del
            insertion = im * next_match + ii * next_insert
            deletion = (dm * next_match + dd * unscaled_right_del) if i > 1 else 0.0
            updated[k] = match * inv_previous, insertion * inv_previous, deletion * inv_previous
            unscaled_right_del = deletion
        backward = updated
    return best


def _matching_blocks(read):
    blocks = []
    x, y = read.reference_start, 0
    previous = -1
    for op, length in read.cigartuples or ():
        if op in MATCH_OPS:
            if previous in MATCH_OPS:
                begin, offset, size = blocks.pop()
                blocks.append((begin, offset, size + length))
            else:
                blocks.append((x, y, length))
            x, y = x + length, y + length
        elif op in (1, 4):
            y += length
        elif op == 2:
            x += length
        elif op == 3:
            return []
        previous = op
    return blocks


def extended_baq(read, reference: str, qualities: list[int], *, redo: bool = False) -> list[int]:
    """Apply extended BAQ using uppercase full-contig reference bases."""
    sequence = read.query_sequence
    if not sequence or not qualities or qualities[0] == 255 or not reference:
        return qualities
    bq = read.get_tag("BQ") if not redo and read.has_tag("BQ") else None
    if isinstance(bq, str) and len(bq) == len(qualities):
        return [max(0, value + 64 - ord(delta)) for value, delta in zip(qualities, bq, strict=True)]
    if read.has_tag("ZQ"):
        zq = read.get_tag("ZQ")
        if isinstance(zq, str) and len(zq) == len(qualities) and (redo or bq is None):
            return qualities

    blocks = _matching_blocks(read)
    if not blocks:
        return qualities
    ref_begin, query_begin, _ = blocks[0]
    ref_final, query_final, length = blocks[-1]
    ref_end, query_end = ref_final + length, query_final + length
    delta = abs((ref_end - ref_begin) - (query_end - query_begin))
    band = delta + 3 if delta > 7 else 7
    begin = max(0, ref_begin - query_begin - band // 2)
    end = ref_end + len(sequence) - query_end + band // 2
    excess = end - begin - len(sequence) - band
    if excess > 0:
        begin += excess // 2
        end -= (excess - excess // 2) // 2
    window = reference[begin:end]
    if not window:
        return qualities
    if len(sequence) > 1000:
        raise ValueError("Native BAQ supports short reads up to 1000 bases")
    sequence = sequence.upper()
    if _array_adjusted_qualities is not None:
        return _array_adjusted_qualities(window, sequence, qualities, band, ERROR_PROBABILITY,
                                         GAP_OPEN, GAP_EXTEND, blocks, begin)
    states = _posterior(window, sequence, qualities, band)
    result = qualities.copy()
    for x, y, length in blocks:
        end = min(y + length, len(result))
        aligned = [
            score if state == 0 and ref_pos == x - begin + j - y else 0
            for j, (ref_pos, state, score) in enumerate(states[y:end], y)
        ]
        left = list(accumulate(aligned, max))
        right = list(accumulate(reversed(aligned), max))
        for j, (before, after) in enumerate(zip(left, reversed(right), strict=True), y):
            result[j] = min(result[j], before, after)
    return result
