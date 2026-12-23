"""Numeric evaluation of STAR's packed exact seed lookup."""

import numpy as np
from numba import njit
from numba.extending import register_jitable

from .star_seed_search import longest_interval


@njit(cache=True, nogil=True)
def _value(data, index, bits, origin):
    byte, shift = divmod(index * bits, 8)
    word = np.uint64(0)
    nbytes = (bits + shift + 7) // 8
    for i in range(nbytes):
        if origin + byte + i < len(data):
            word |= np.uint64(data[origin + byte + i]) << np.uint64(i * 8)
    return (word >> np.uint64(shift)) & ((np.uint64(1) << np.uint64(bits)) - np.uint64(1))


@njit(cache=True, nogil=True)
def _region_flags(prefix, starts, query, size, strand, suffix_count):
    code = 0
    for i in range(size):
        code = code * 4 + int(query[i])
    cell = starts[size - 1] + code
    bits = strand + 3
    origin = 8 * (len(starts) + 1)
    low = _value(prefix, cell, bits, origin)
    if low & (np.uint64(1) << np.uint64(strand + 2)):
        return 0, 0, False
    base_mask = (np.uint64(1) << np.uint64(strand + 1)) - np.uint64(1)
    high = suffix_count
    if cell + 1 < starts[size]:
        high = np.int64(_value(prefix, cell + 1, bits, origin) & base_mask)
    marked = (low & (np.uint64(1) << np.uint64(strand + 1))) != 0
    return np.int64(low & base_mask), high, marked


@njit(cache=True, nogil=True)
def _region(prefix, starts, query, size, strand, suffix_count):
    first, last, _ = _region_flags(prefix, starts, query, size, strand, suffix_count)
    return first, last


# longest_interval takes this comparator as an argument. A dispatcher there
# embeds a process-local pointer and prevents caching the entire seed search.
@register_jitable
def _compare(genome, suffixes, query, size, index, strand, known=0):
    flag = np.uint64(1) << np.uint64(strand)
    packed = _value(suffixes, index, strand + 1, 0)
    reverse = (packed & flag) != 0
    begin = np.int64(packed & (flag - np.uint64(1)))
    if reverse:
        begin = len(genome) - 1 - begin
    for i in range(known, size):
        position = begin - i if reverse else begin + i
        base = int(genome[position]) if 0 <= position < len(genome) else 5
        if reverse and base < 4:
            base = 3 - base
        if base < query[i]:
            return -1, i
        if base > query[i]:
            return 1, i
    return 0, size


@njit(cache=True, nogil=True)
def _bound(genome, suffixes, query, size, strand, low, high, upper, known=0):
    while low < high:
        mid = (low + high) // 2
        order, _ = _compare(genome, suffixes, query, size, mid, strand, known)
        if order < 0 or (upper and order == 0):
            low = mid + 1
        else:
            high = mid
    return low


@njit(cache=True, nogil=True)
def exact_range(genome, suffixes, index, starts, query, strand, total):
    width = min(len(starts) - 1, len(query))
    first, last = _region(index, starts, query, width, strand, total)
    lower = _bound(genome, suffixes, query, len(query), strand, first, last, False)
    upper = _bound(genome, suffixes, query, len(query), strand, lower, last, True)
    return lower, upper


@njit(cache=True, nogil=True)
def terminal_ranges(genome, suffixes, index, starts, query, leading, trailing, strand, total):
    """Look up ordered prefix lengths and selected suffix starts for one read."""
    ranges = np.empty((len(leading) + len(trailing), 2), dtype=np.int64)
    first = last = known = 0
    for i, width in enumerate(leading):
        if not i:
            first, last = exact_range(genome, suffixes, index, starts, query[:width], strand, total)
        elif first < last:
            # Increasing widths restrict the previous exact interval.
            # Every suffix still under consideration shares the known head.
            first = _bound(genome, suffixes, query, width, strand, first, last, False, known)
            last = _bound(genome, suffixes, query, width, strand, first, last, True, known)
        ranges[i, 0] = first
        ranges[i, 1] = last
        known = width
    for i, begin in enumerate(trailing, len(leading)):
        first, last = exact_range(genome, suffixes, index, starts, query[begin:], strand, total)
        ranges[i, 0] = first
        ranges[i, 1] = last
    return ranges


@njit(cache=True, nogil=True)
def forward_reference_hits(genome, suffixes, strand, first, last, pattern, reference_size):
    """Collect exact forward hits without crossing into the synthetic junction text."""
    sites = []
    flag = np.uint64(1) << np.uint64(strand)
    for i in range(first, last):
        packed = _value(suffixes, i, strand + 1, 0)
        if packed & flag or packed >= reference_size:
            continue
        pos = np.int64(packed)
        if pos + len(pattern) > len(genome):
            continue
        length = 0
        while length < len(pattern) and genome[pos + length] == pattern[length]:
            length += 1
        if length == len(pattern):
            sites.append(pos)
    return sites


@njit(cache=True, nogil=True)
def project_exact_hits(suffixes, genome_length, strand, first, last, width,
                       offsets, lengths, junctions, overhang, junction_length, minimum, forward_absolute=False):
    projected = np.empty((last - first, 6), dtype=np.int64)
    count = 0
    flag = np.uint64(1) << np.uint64(strand)
    for index in range(first, last):
        packed = _value(suffixes, index, strand + 1, 0)
        reverse = (packed & flag) != 0
        if forward_absolute and reverse:
            continue
        start = np.int64(packed & (flag - np.uint64(1)))
        if reverse:
            start = genome_length - start - width
        if start < 0 or start + width > genome_length:
            continue
        lo, hi, second, end = start, start + width, -1, start + width
        if start >= offsets[-1]:
            row, relative = divmod(start - offsets[-1], junction_length)
            left = overhang - relative
            if min(left, width - left) < minimum or relative + width >= junction_length:
                continue
            hi, second = junctions[row, 0], junctions[row, 1]
            lo, end = hi - left, second + width - left
        chrom = np.searchsorted(offsets, lo, side="right") - 1
        if chrom < 0 or chrom >= len(lengths) or end > offsets[chrom] + lengths[chrom]:
            continue
        offset = 0 if forward_absolute else offsets[chrom]
        projected[count, 0] = chrom
        projected[count, 1] = lo - offset
        projected[count, 2] = hi - offset
        projected[count, 3] = second - offset if second >= 0 else -1
        projected[count, 4] = (end - offset) if not forward_absolute or second >= 0 else -1
        projected[count, 5] = reverse
        count += 1
    return projected[:count]


@njit(cache=True, nogil=True)
def substitution_seeds(genome, suffixes, strand, forward, backward, ranges, maximum):
    """Verify ungapped seeds in the same packed genome used for exact lookup."""
    checked = set()
    capacity = 0
    for first, last, _ in ranges:
        capacity += last - first
    hits = np.empty((capacity, 2), dtype=np.uint64)
    count = 0
    flag = np.uint64(1) << np.uint64(strand)
    size = len(forward)
    for first, last, begin in ranges:
        for rank in range(first, last):
            seed = _value(suffixes, rank, strand + 1, 0)
            reverse = (seed & flag) != 0
            offset = np.int64(seed & (flag - np.uint64(1))) - begin
            if offset < 0:
                continue
            packed = np.uint64(offset) | (flag if reverse else np.uint64(0))
            if packed in checked:
                continue
            checked.add(packed)
            start = len(genome) - offset - size if reverse else offset
            if not 0 <= start <= len(genome) - size:
                continue
            query = backward if reverse else forward
            edits = 0
            for i in range(size):
                target = genome[start + i]
                if target == 5:
                    edits = maximum + 1
                    break
                base = query[i]
                if base < 4 and target < 4 and base != target:
                    edits += 1
                    if edits > maximum:
                        break
            if edits <= maximum:
                hits[count, 0] = packed
                hits[count, 1] = edits
                count += 1
    return hits[:count]


@njit(cache=True, nogil=True)
def longest_prefix(genome, suffixes, index, starts, query, strand, total):
    width = min(len(starts) - 1, len(query))
    first = last = 0
    while width > 0:
        first, last, marked = _region_flags(index, starts, query, width, strand, total)
        if first < last:
            # N-marked index cells include suffixes with an ambiguous base.
            # The prefix length is not guaranteed for those suffixes.
            if not marked and width < len(starts) - 1:
                return width, first, last
            if not marked and first + 1 == last:
                _, size = _compare(genome, suffixes, query, len(query), first, strand, width)
                return size, first, last
            return longest_interval(_compare, genome, suffixes, query, strand, first, last, 0 if marked else width)
        width -= 1
    return 0, 0, 0


@njit(cache=True, nogil=True)
def seed_events(genome, suffixes, index, starts, read, strand, total, sparse=1):
    result = []
    cursor = found = 0
    while cursor < len(read) and found < 10:
        begin = cursor
        while cursor < len(read) and read[cursor] < 4:
            cursor += 1
        length = cursor - begin
        cursor += 1
        if length < 12:
            continue
        found += 1
        forward = read[begin:begin + length]
        reverse = np.empty(length, dtype=np.uint8)
        for i in range(length):
            reverse[i] = 3 - forward[length - 1 - i]
        nstarts = length // 50 + 1 if length > 50 else 1
        stride = length // nstarts
        forward_complete = False
        for backwards in range(2):
            query = reverse if backwards else forward
            for step in range(nstarts):
                if backwards and step == 0 and forward_complete:
                    continue
                position = step * stride
                while position + 5 < length:
                    best, first, last = longest_prefix(genome, suffixes, index, starts, query[position:], strand, total)
                    if sparse > 1:
                        # Every tied offset is retained, in increasing distance
                        # order, even when the final offset is too repetitive.
                        ties = [(0, best, first, last)]
                        for distance in range(1, min(sparse, length - position)):
                            size, lo, hi = longest_prefix(genome, suffixes, index, starts,
                                                          query[position + distance:], strand, total)
                            extent = distance + size
                            if extent > best:
                                ties.clear()
                                best = extent
                            if extent == best:
                                ties.append((distance, size, lo, hi))
                        for distance, size, lo, hi in ties:
                            original = (begin + length - position - best if backwards
                                        else begin + position + distance)
                            if size and hi - lo <= 10_000:
                                result.append((original, size, lo, hi, backwards))
                    elif best and last - first <= 10_000:
                        original = begin + length - position - best if backwards else begin + position
                        result.append((original, best, first, last, backwards))
                    if not best:
                        position += 1
                        continue
                    if not backwards and not position and begin + best == length:
                        forward_complete = True
                    position += best
    return result

@njit(cache=True, nogil=True)
def _clipped_end(genome, start, query, limit, side, prefer_short):
    total = best = length = 0
    for offset in range(limit):
        pos = offset if side == 0 else len(query) - 1 - offset
        base, target = query[pos], genome[start + pos]
        if base < 4 and target < 4:
            total += 1 if base == target else -1
        if total < best or (prefer_short and total == best):
            best, length = total, offset + 1
    return length


@njit(cache=True, nogil=True)
def clipped_substitution_seeds(genome, suffixes, strand, forward, backward, ranges, maximum,
                              clip_limit, rescue_ends, offsets, lengths, junctions, overhang,
                              junction_length, minimum_overhang):
    """Project ungapped seed hits and select the same terminal clipping as the Python verifier."""
    capacity = 0
    for first, last, _, _ in ranges:
        capacity += last - first
    hits = np.empty((capacity, 10), dtype=np.int64)
    checked = set()
    size = len(forward)
    flag = np.uint64(1) << np.uint64(strand)
    count = 0
    prefer_short = rescue_ends >= 0
    for first, last, begin, end in ranges:
        for rank in range(first, last):
            packed = _value(suffixes, rank, strand + 1, 0)
            reverse = (packed & flag) != 0
            offset = np.int64(packed & (flag - np.uint64(1))) - begin
            if offset < 0:
                continue
            key = np.uint64(offset) | (flag if reverse else np.uint64(0)), begin if prefer_short else -1
            if key in checked:
                continue
            checked.add(key)
            start = len(genome) - offset - size if reverse else offset
            if not 0 <= start <= len(genome) - size:
                continue
            query = backward if reverse else forward
            left_limit = right_limit = clip_limit
            if prefer_short:
                left_limit = min(left_limit, size - end if reverse else begin)
                right_limit = min(right_limit, begin if reverse else size - end)

            edits = 0
            for i in range(size):
                target, base = genome[start + i], query[i]
                if target == 5:
                    edits = maximum + 1
                    break
                if left_limit <= i < size - right_limit and base < 4 and target < 4 and base != target:
                    edits += 1
                    if edits > maximum:
                        break
            if edits > maximum:
                continue

            lo, hi, second, stop = start, start + size, -1, start + size
            minimum = 1
            if start >= offsets[-1]:
                row, relative = divmod(start - offsets[-1], junction_length)
                left_width = overhang - relative
                if min(left_width, size - left_width) < minimum_overhang or relative + size >= junction_length:
                    continue
                hi, second = junctions[row, 0], junctions[row, 1]
                lo, stop = hi - left_width, second + size - left_width
                minimum = minimum_overhang
            chromosome = np.searchsorted(offsets, lo, side="right") - 1
            if chromosome < 0 or chromosome >= len(lengths) or stop > offsets[chromosome] + lengths[chromosome]:
                continue

            left = _clipped_end(genome, start, query, min(left_limit, hi - lo - minimum), 0, prefer_short)
            width = hi - lo - left if second < 0 else stop - second
            right = _clipped_end(genome, start, query, min(right_limit, width - minimum), 1, prefer_short)
            if prefer_short and max(left, right) <= rescue_ends:
                continue
            missing = edits = 0
            for i in range(size):
                if i < left or i >= size - right:
                    if query[i] == 4:
                        missing += 1
                else:
                    base, target = query[i], genome[start + i]
                    if base < 4 and target < 4 and base != target:
                        edits += 1
                        if edits > maximum:
                            break
            if edits > maximum:
                continue

            chromosome_offset = offsets[chromosome]
            hits[count, 0] = chromosome
            hits[count, 1] = lo + left - chromosome_offset
            hits[count, 2] = hi - (right if second < 0 else 0) - chromosome_offset
            hits[count, 3] = second - chromosome_offset if second >= 0 else -1
            hits[count, 4] = stop - right - chromosome_offset
            hits[count, 5] = reverse
            hits[count, 6] = edits
            hits[count, 7] = left
            hits[count, 8] = right
            hits[count, 9] = missing
            count += 1
    return hits[:count]
