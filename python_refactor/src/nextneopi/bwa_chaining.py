"""Collect BWA-MEM seed intervals and join seed hits into candidate chains."""

from bisect import bisect_left, bisect_right
from collections.abc import Iterator
from dataclasses import dataclass, field, replace
from operator import itemgetter
from struct import pack, unpack

import numpy as np

from .bwa_seeds import FmIndex, PackedFmIndex, _packed_count, _packed_extend, _packed_position, njit, register_jitable

if njit is not None:
    from numba.extending import overload


_BASE_CODES = {ord(base): code for code, base in enumerate("ACGT")}
_QUERY_CODES = bytes(_BASE_CODES.get(i, 4) for i in range(256))


@dataclass(frozen=True, slots=True)
class SeedInterval:
    start: int
    end: int
    lo: int
    hi: int

    @property
    def hits(self) -> int:
        return self.hi - self.lo


@dataclass(frozen=True, slots=True)
class ChainSeed:
    query: int
    reference: int
    length: int


@dataclass(frozen=True, slots=True)
class Chain:
    rid: int
    seeds: tuple[ChainSeed, ...]
    repetitive_fraction: float
    alternate: bool = False
    kept: int = 0

    @property
    def start(self) -> int:
        return self.seeds[0].query

    @property
    def end(self) -> int:
        last = self.seeds[-1]
        return last.query + last.length

    @property
    def weight(self) -> int:
        if len(self.seeds) == 1:
            seed = self.seeds[0]
            return max(0, min(seed.length, seed.query + seed.length, seed.reference + seed.length, (1 << 30) - 1))
        query_end = reference_end = query_coverage = reference_coverage = 0
        for seed in self.seeds:
            query_stop = seed.query + seed.length
            reference_stop = seed.reference + seed.length
            query_coverage += max(0, query_stop - max(seed.query, query_end))
            reference_coverage += max(0, reference_stop - max(seed.reference, reference_end))
            query_end = max(query_end, query_stop)
            reference_end = max(reference_end, reference_stop)
        return min(query_coverage, reference_coverage, (1 << 30) - 1)


_NODE_KEYS = 9
_SeedChain = tuple[int, list[ChainSeed]]


@dataclass(slots=True)
class _ChainNode:
    positions: list[int] = field(default_factory=list)
    entries: list[_SeedChain] = field(default_factory=list)
    children: list["_ChainNode"] = field(default_factory=list)

    def split_child(self, slot: int) -> None:
        child = self.children[slot]
        middle = _NODE_KEYS // 2
        self.positions.insert(slot, child.positions[middle])
        self.entries.insert(slot, child.entries[middle])
        self.children.insert(slot + 1, _ChainNode(child.positions[middle + 1:], child.entries[middle + 1:],
                                                  child.children[middle + 1:]))
        del child.positions[middle:]
        del child.entries[middle:]
        del child.children[middle + 1:]

    def previous(self, position: int) -> _SeedChain | None:
        result = None
        node = self
        while True:
            slot = bisect_left(node.positions, position)
            if slot < len(node.positions) and node.positions[slot] == position:
                return node.entries[slot]
            if slot:
                result = node.entries[slot - 1]
            if not node.children:
                return result
            node = node.children[slot]

    def insert(self, position: int, entry: _SeedChain) -> "_ChainNode":
        node = root = self
        if len(node.positions) == _NODE_KEYS:
            node = root = _ChainNode(children=[node])
            node.split_child(0)
        while True:
            slot = bisect_left(node.positions, position)
            if slot < len(node.positions) and node.positions[slot] == position:
                slot += 1
            if not node.children:
                node.positions.insert(slot, position)
                node.entries.insert(slot, entry)
                return root
            if len(node.children[slot].positions) == _NODE_KEYS:
                node.split_child(slot)
                if position > node.positions[slot]:
                    slot += 1
            node = node.children[slot]

    def ordered(self) -> Iterator[_SeedChain]:
        if not self.children:
            yield from self.entries
            return
        for index, entry in enumerate(self.entries):
            yield from self.children[index].ordered()
            yield entry
        yield from self.children[-1].ordered()


def _extend_interval(index, start, stop, code):
    return index._extend((start, stop), "ACGT"[code])


def _extend_packed(index, start, stop, code):
    words, size, primary, totals, first = index[:5]
    return _packed_extend(words, size, primary, totals, first, start, stop, code)


def _count_interval(index, start, stop, code):
    lo, hi = _extend_interval(index, start, stop, code)
    return hi - lo


def _count_packed_interval(index, start, stop, code):
    words, size, primary, totals, _ = index[:5]
    return _packed_count(words, size, primary, totals, start, stop, code)


def _exact_interval(index, limit, query, start, stop):
    lo, hi = 0, limit
    for i in range(stop - 1, start - 1, -1):
        lo, hi = _extend_interval(index, lo, hi, query[i])
        if lo == hi:
            break
    return lo, hi


def _unique_match_end(index, query, anchor, end, row):
    return -1


def _packed_unique_match_end(index, query, anchor, end, row):
    words, size, primary, _, first, samples, stride, pac = index
    position = _packed_position(words, samples, size, primary, first, stride, row) + end - anchor
    limit = size // 2
    while end < len(query) and position < size and query[end] < 4:
        reverse = position >= limit
        coordinate = size - 1 - position if reverse else position
        code = (pac[coordinate >> 2] >> (2 * (3 - (coordinate & 3)))) & 3
        if query[end] != (3 - code if reverse else code):
            break
        position += 1
        end += 1
    return end


def _anchor_smems(index, limit, primary, query, anchor, width):
    first_code = query[anchor]
    fwd_lo, _ = _extend_interval(index, 0, limit, first_code)
    rev_lo, rev_hi = _extend_interval(index, 0, limit, 3 - first_code)
    previous_count = rev_hi - rev_lo
    active = []
    end = anchor + 1
    while end < len(query) and query[end] < 4:
        if previous_count == 1 and width == 1 and len(query) - end >= 8:
            matched = _unique_match_end(index, query, anchor, end, fwd_lo)
            if matched >= 0:
                end = matched
                break
        code = 3 - query[end]
        lo, hi = _extend_interval(index, rev_lo, rev_hi, code)
        count = hi - lo
        if count != previous_count:
            active.append((anchor, end, fwd_lo, fwd_lo + previous_count))
            if count < width:
                break
            # The reverse interval partitions the forward hits by their next base.
            # Unchanged hit counts leave the corresponding forward interval unchanged.
            sentinel = int(rev_lo <= primary < rev_hi)
            fwd_lo += sentinel
            if code < 2:
                # Subtract the lower siblings when the upper side contains more bases.
                larger = rev_hi - rev_lo - sentinel - count
                if code == 1:
                    larger -= _count_interval(index, rev_lo, rev_hi, 0)
                fwd_lo += larger
            elif code == 2:
                fwd_lo += _count_interval(index, rev_lo, rev_hi, 3)
        previous_count, rev_lo, rev_hi = count, lo, hi
        end += 1
    if not active or active[-1][1] != end:
        active.append((anchor, end, fwd_lo, fwd_lo + previous_count))

    active.reverse()
    active_count = len(active)
    emitted = []
    for left in range(anchor - 1, -2, -1):
        base = query[left] if left >= 0 else 4
        # Retained intervals overwrite only slots already visited in this pass.
        retained = 0
        for slot in range(active_count):
            interval = active[slot]
            start, stop, lo, hi = interval
            lo, hi = _extend_interval(index, lo, hi, base) if base < 4 else (0, 0)
            if hi - lo < width:
                if not retained and (not emitted or start < emitted[-1][0]):
                    emitted.append(interval)
            elif not retained or active[retained - 1][3] - active[retained - 1][2] != hi - lo:
                active[retained] = left, stop, lo, hi
                retained += 1
        if not retained:
            break
        active_count = retained
    emitted.reverse()
    return end, emitted


def _collect_intervals(index, limit, primary, query, minimum, split_length, split_width, small_interval):
    intervals = []
    cursor = 0
    while cursor < len(query):
        if query[cursor] >= 4:
            cursor += 1
            continue
        cursor, matches = _anchor_smems(index, limit, primary, query, cursor, 1)
        for match in matches:
            if match[1] - match[0] >= minimum:
                intervals.append(match)

    for i in range(len(intervals)):
        start, stop, lo, hi = intervals[i]
        if stop - start >= split_length and hi - lo <= split_width:
            _, internal = _anchor_smems(index, limit, primary, query, (start + stop) // 2, hi - lo + 1)
            for hit in internal:
                if hit[1] - hit[0] >= minimum:
                    intervals.append(hit)

    cursor = 0
    while small_interval > 0 and cursor < len(query):
        start = cursor
        cursor += 1
        if query[start] >= 4:
            continue
        rev_lo, rev_hi = _extend_interval(index, 0, limit, 3 - query[start])
        while cursor < len(query):
            base = query[cursor]
            cursor += 1
            if base >= 4:
                break
            rev_lo, rev_hi = _extend_interval(index, rev_lo, rev_hi, 3 - base)
            count = rev_hi - rev_lo
            if cursor - start > minimum and count < small_interval:
                if count:
                    lo, hi = _exact_interval(index, limit, query, start, cursor)
                    intervals.append((start, cursor, lo, hi))
                break
    return intervals


if njit is not None:
    @overload(_extend_interval)
    def _packed_interval_overload(index, start, stop, code):
        return _extend_packed

    @overload(_count_interval)
    def _packed_count_overload(index, start, stop, code):
        return _count_packed_interval

    @overload(_unique_match_end)
    def _packed_unique_match_overload(index, query, anchor, end, row):
        return _packed_unique_match_end

    _exact_interval = register_jitable(_exact_interval)
    _anchor_smems = register_jitable(_anchor_smems)
    _collect_packed_intervals = njit(cache=True, nogil=True)(_collect_intervals)


def _seed_interval_rows(index: FmIndex, query: str, minimum: int, split_factor: float = 1.5,
                        split_width: int = 10, small_interval: int = 20) -> list[tuple[int, int, int, int]]:
    if minimum < 1:
        raise ValueError("The minimum seed size must be positive")
    codes = query.upper().encode("ascii", errors="replace").translate(_QUERY_CODES)
    args = (index.length * 2 + 1, index._primary, codes, minimum, int(minimum * split_factor + 0.499),
            split_width, small_interval)
    packed = index.rank_arguments() if isinstance(index, PackedFmIndex) else None
    rows = (_collect_packed_intervals((*packed, index._samples, index._stride, index._reference_words), *args) if packed is not None else _collect_intervals(index, *args))
    return sort_bwa_keys(rows, itemgetter(0, 1))


def collect_intervals(index: FmIndex, query: str, minimum: int = 19, *, split_factor: float = 1.5,
                      split_width: int = 10, small_interval: int = 20) -> list[SeedInterval]:
    """Collect long SMEMs, internal repetitive seeds and short low-copy matches."""
    rows = _seed_interval_rows(index, query, minimum, split_factor, split_width, small_interval)
    return [SeedInterval(*row) for row in rows]


def _bwa_partition(ordered, keys):
    length = len(ordered) - 1
    depth = 0
    while length:
        depth += 1
        length >>= 1
    pending = [(0, len(ordered) - 1, 2 * max(2, depth))]

    def swap(i: int, j: int) -> None:
        ordered[i], ordered[j] = ordered[j], ordered[i]
        keys[i], keys[j] = keys[j], keys[i]

    while pending:
        start, stop, depth = pending.pop()
        if start >= stop:
            continue
        if depth <= 1:
            length = stop - start + 1
            gap = length
            while True:
                if gap > 2:
                    gap = int(gap / 1.2473309501039787)
                    if gap in (9, 10):
                        gap = 11
                changed = False
                for left in range(start, stop + 1 - gap):
                    right = left + gap
                    if keys[right] < keys[left]:
                        swap(left, right)
                        changed = True
                if not changed and gap <= 2:
                    break
            continue
        left, right = start, stop
        middle = start + (stop - start) // 2 + 1
        if keys[middle] < keys[start]:
            if keys[middle] < keys[stop]:
                middle = stop
        else:
            middle = start if keys[stop] < keys[start] else stop
        pivot = keys[middle]
        swap(middle, stop)
        while True:
            left += 1
            while keys[left] < pivot:
                left += 1
            right -= 1
            while left <= right and pivot < keys[right]:
                right -= 1
            if right <= left:
                break
            swap(left, right)
        swap(left, stop)
        if left - start > 16:
            pending.append((start, left - 1, depth - 1))
        if stop - left > 16:
            pending.append((left + 1, stop, depth - 1))


if njit is not None:
    _bwa_partition = register_jitable(_bwa_partition)


def sort_bwa_keys(items: list, key) -> list:
    """Match BWA's equal-key order before the final stable insertion pass."""
    ordered = items.copy()
    if len(ordered) <= 2:
        return sorted(ordered, key=key)
    keys = [key(item) for item in ordered]
    if len(set(keys)) == len(keys):
        return sorted(ordered, key=key)
    _bwa_partition(ordered, keys)
    return sorted(ordered, key=key)


def _packed_contig(index: FmIndex, hit: int, length: int) -> int | None:
    limit = index.length
    if hit < limit < hit + length or hit + length > 2 * limit:
        return None
    forward = hit if hit < limit else 2 * limit - hit - length
    rid = bisect_right(index.offsets, forward) - 1
    if rid < 0 or (rid + 1 < len(index.offsets) and forward + length > index.offsets[rid + 1]):
        return None
    return rid


def _repetitive_bases(intervals, maximum_hits):
    repeat_start = repeat_stop = repeated = 0
    for query_start, query_stop, lo, hi in intervals:
        if hi - lo > maximum_hits:
            if query_start > repeat_stop:
                repeated += repeat_stop - repeat_start
                repeat_start = query_start
            repeat_stop = max(repeat_stop, query_stop)
    return repeated + repeat_stop - repeat_start


def _locate_packed_seed_rows(words, samples, size, primary, first, stride, offsets, intervals, maximum_hits):
    seeds = []
    limit = size // 2
    for query_start, query_stop, lo, hi in intervals:
        length = query_stop - query_start
        step = max(1, (hi - lo) // maximum_hits)
        for row in range(lo, min(hi, lo + maximum_hits * step), step):
            position = _packed_position(words, samples, size, primary, first, stride, row)
            if position < limit < position + length or position + length > size:
                continue
            forward = position if position < limit else size - position - length
            rid = np.searchsorted(offsets, forward, "right") - 1
            if rid < 0 or (rid + 1 < len(offsets) and forward + length > offsets[rid + 1]):
                continue
            seeds.append((query_start, query_stop, position, rid))
    return seeds


if njit is not None:
    _repetitive_bases = register_jitable(_repetitive_bases)
    _locate_packed_seed_rows = njit(cache=True, nogil=True)(_locate_packed_seed_rows)


def _collect_and_locate_seed_rows(packed, samples, stride, pac, offsets, codes, minimum, maximum_hits):
    words, size, primary, _, first = packed
    intervals = _collect_packed_intervals((*packed, samples, stride, pac), size + 1, primary, codes,
                                          minimum, int(minimum * 1.5 + 0.499), 10, 20)
    keys = [(row[0], row[1]) for row in intervals]
    if len(intervals) > 2:
        _bwa_partition(intervals, keys)
    for i in range(1, len(intervals)):
        row, key = intervals[i], keys[i]
        j = i
        while j > 0 and keys[j - 1] > key:
            intervals[j] = intervals[j - 1]
            keys[j] = keys[j - 1]
            j -= 1
        intervals[j], keys[j] = row, key
    positions = _locate_packed_seed_rows(words, samples, size, primary, first, stride, offsets,
                                       intervals, maximum_hits)
    return positions, _repetitive_bases(intervals, maximum_hits)


if njit is not None:
    _collect_and_locate_seed_rows = njit(cache=True, nogil=True)(_collect_and_locate_seed_rows)


def _locate_seed_rows(index: FmIndex, intervals, maximum_hits: int):
    for query_start, query_stop, lo, hi in intervals:
        length = query_stop - query_start
        step = max(1, (hi - lo) // maximum_hits)
        for position in index.positions(range(lo, min(hi, lo + maximum_hits * step), step)):
            rid = _packed_contig(index, position, length)
            if rid is not None:
                yield query_start, query_stop, position, rid


def _chain_slot(positions, counts, node, key):
    left, right = 0, counts[node]
    while left < right:
        middle = (left + right) // 2
        if positions[node, middle] < key:
            left = middle + 1
        else:
            right = middle
    return left


def _split_chain_child(positions, entries, children, counts, node, slot, sibling):
    child = children[node, slot]
    middle = _NODE_KEYS // 2
    for i in range(counts[node], slot, -1):
        positions[node, i] = positions[node, i - 1]
        entries[node, i] = entries[node, i - 1]
        children[node, i + 1] = children[node, i]
    positions[node, slot] = positions[child, middle]
    entries[node, slot] = entries[child, middle]
    children[node, slot + 1] = sibling
    counts[node] += 1
    counts[child] = middle
    counts[sibling] = middle
    for i in range(middle):
        positions[sibling, i] = positions[child, i + middle + 1]
        entries[sibling, i] = entries[child, i + middle + 1]
    for i in range(middle + 1):
        children[sibling, i] = children[child, i + middle + 1]


def _assemble_seed_chains(seeds, reference_length, bandwidth, maximum_gap):
    n = len(seeds)
    capacity = n // (_NODE_KEYS // 2) + 2
    positions = np.empty((capacity, _NODE_KEYS), dtype=np.int64)
    entries = np.empty_like(positions)
    children = np.full((capacity, _NODE_KEYS + 1), -1, dtype=np.int64)
    counts = np.zeros(capacity, dtype=np.int64)
    last = np.arange(n, dtype=np.int64)
    next_seed = np.full(n, -1, dtype=np.int64)
    root, used = 0, 1
    for hit_index in range(n):
        query_start, query_stop, position, rid = seeds[hit_index]
        length = query_stop - query_start
        previous = -1
        node = root
        while node >= 0:
            slot = _chain_slot(positions, counts, node, position)
            if slot < counts[node] and positions[node, slot] == position:
                previous = entries[node, slot]
                break
            if slot:
                previous = entries[node, slot - 1]
            node = children[node, slot]
        if previous >= 0:
            first_query, _, first_reference, first_rid = seeds[previous]
            last_query, last_stop, last_reference, _ = seeds[last[previous]]
            if first_rid == rid:
                if (first_query <= query_start and query_stop <= last_stop
                        and first_reference <= position and position + length <= last_reference + last_stop - last_query):
                    continue
                q_gap, r_gap = query_start - last_query, position - last_reference
                if ((last_reference < reference_length) == (position < reference_length) and r_gap >= 0
                        and abs(q_gap - r_gap) <= bandwidth
                        and max(q_gap, r_gap) - (last_stop - last_query) < maximum_gap):
                    next_seed[last[previous]] = hit_index
                    last[previous] = hit_index
                    continue
        if counts[root] == _NODE_KEYS:
            children[used, 0] = root
            root = used
            _split_chain_child(positions, entries, children, counts, root, 0, used + 1)
            used += 2
        node = root
        while True:
            slot = _chain_slot(positions, counts, node, position)
            if slot < counts[node] and positions[node, slot] == position:
                slot += 1
            if children[node, 0] < 0:
                for i in range(counts[node], slot, -1):
                    positions[node, i] = positions[node, i - 1]
                    entries[node, i] = entries[node, i - 1]
                positions[node, slot] = position
                entries[node, slot] = hit_index
                counts[node] += 1
                break
            if counts[children[node, slot]] == _NODE_KEYS:
                _split_chain_child(positions, entries, children, counts, node, slot, used)
                used += 1
                if position > positions[node, slot]:
                    slot += 1
            node = children[node, slot]
    ordered, chain_slots = [], []
    # Alternate each internal node's children and stored keys.
    stack = [(root, 0)]
    while stack:
        node, step = stack.pop()
        if step > 2 * counts[node]:
            continue
        stack.append((node, step + 1))
        slot = step // 2
        if step % 2 == 0:
            if children[node, slot] >= 0:
                stack.append((children[node, slot], 0))
            continue
        first = entries[node, slot]
        rid = seeds[first][3]
        begin = len(ordered)
        hit_index = first
        while hit_index >= 0:
            query_start, query_stop, position, _ = seeds[hit_index]
            ordered.append((query_start, position, query_stop - query_start))
            hit_index = next_seed[hit_index]
        chain_slots.append((rid, begin, len(ordered)))
    return chain_slots, ordered


if njit is not None:
    _chain_slot = register_jitable(_chain_slot)
    _split_chain_child = register_jitable(_split_chain_child)
    _assemble_seed_chains = register_jitable(_assemble_seed_chains)

    @njit(cache=True, nogil=True)
    def _collect_seed_chains(packed, samples, stride, pac, offsets, codes, minimum, maximum_hits, bandwidth, maximum_gap):
        seeds, repeats = _collect_and_locate_seed_rows(packed, samples, stride, pac, offsets, codes, minimum, maximum_hits)
        chains, ordered = _assemble_seed_chains(seeds, packed[1] // 2, bandwidth, maximum_gap)
        return chains, ordered, repeats

    @njit(cache=True, nogil=True)
    def _chain_located_seeds(reference_length, offsets, spans, positions):
        seeds = []
        limit = reference_length * 2
        for i, position in enumerate(positions):
            start, stop = spans[i]
            length = stop - start
            if position < reference_length < position + length or position + length > limit:
                continue
            forward = position if position < reference_length else limit - position - length
            rid = np.searchsorted(offsets, forward, "right") - 1
            if rid >= 0 and (rid + 1 == len(offsets) or forward + length <= offsets[rid + 1]):
                seeds.append((np.int64(start), np.int64(stop), position, rid))
        return _assemble_seed_chains(seeds, reference_length, 100, 10_000)


def chains_from_located(index: PackedFmIndex, query_length: int, repeated_bases: int,
                        spans: np.ndarray, positions: np.ndarray) -> list[Chain]:
    """Chain the sampled hits returned by the batched CUDA search."""
    if not positions.size:
        return []
    slots, ordered = _chain_located_seeds(index.length, index._compiled_offsets, spans, positions)
    fraction = unpack("f", pack("f", repeated_bases / query_length))[0]
    return [Chain(rid, tuple(ChainSeed(*ordered[i]) for i in range(begin, end)), fraction, index.names[rid] in index.alt_contigs)
            for rid, begin, end in slots]


_assemble_located_rows = njit(cache=True, nogil=True)(_assemble_seed_chains) if njit is not None else None

def chains_from_ordered_rows(index, query_length, repeated_bases, rows):
    """Chain ordered seed rows with contig IDs already resolved by the CPU seed search."""
    if not len(rows):
        return []
    fraction = unpack("f", pack("f", repeated_bases / query_length))[0]
    if _assemble_located_rows is not None:
        slots, ordered = _assemble_located_rows(rows, index.length, 100, 10_000)
        return [Chain(rid, tuple(ChainSeed(*ordered[i]) for i in range(begin, end)), fraction, index.names[rid] in index.alt_contigs)
                for rid, begin, end in slots]
    return _chain_seed_rows(index, (map(int, row) for row in rows), fraction, 100, 10_000, index.alt_contigs)


def chain_seeds(index: FmIndex, query: str, *, minimum: int = 19, maximum_hits: int = 500,
                bandwidth: int = 100, maximum_gap: int = 10_000,
                alt_contigs: frozenset[str] = frozenset()) -> list[Chain]:
    """Build chains in packed-reference coordinate order for one read."""
    if maximum_hits < 1:
        raise ValueError("The maximum seed hit count must be positive")
    if len(query) < minimum:
        return []
    # Keep long reads on the streaming path to bound the hit list per read.
    if isinstance(index, PackedFmIndex) and index._words is not None and len(query) <= 1024:
        if minimum < 1:
            raise ValueError("The minimum seed size must be positive")
        codes = query.upper().encode("ascii", errors="replace").translate(_QUERY_CODES)
        slots, ordered, repeated = _collect_seed_chains(
            index.rank_arguments(), index._samples, index._stride, index._reference_words,
            index._compiled_offsets, codes, minimum, maximum_hits, bandwidth, maximum_gap)
        rep_fraction = unpack("f", pack("f", repeated / len(query)))[0]
        return [Chain(rid, tuple(ChainSeed(*ordered[i]) for i in range(begin, end)),
                      rep_fraction, index.names[rid] in alt_contigs)
                for rid, begin, end in slots]
    intervals = _seed_interval_rows(index, query, minimum)
    seeds = _locate_seed_rows(index, intervals, maximum_hits)
    repeated = _repetitive_bases(intervals, maximum_hits)
    fraction = unpack("f", pack("f", repeated / len(query)))[0]
    return _chain_seed_rows(index, seeds, fraction, bandwidth, maximum_gap, alt_contigs)


def _chain_seed_rows(index, seeds, fraction, bandwidth, maximum_gap, alt_contigs):
    chains = _ChainNode()
    for query_start, query_stop, position, rid in seeds:
        length = query_stop - query_start
        previous = chains.previous(position)
        if previous is not None:
            last_rid, history = previous
            if last_rid == rid:
                first, last = history[0], history[-1]
                if (first.query <= query_start and query_stop <= last.query + last.length
                        and first.reference <= position and position + length <= last.reference + last.length):
                    continue
                q_gap, r_gap = query_start - last.query, position - last.reference
                if (last.reference < index.length) == (position < index.length) and r_gap >= 0:
                    if abs(q_gap - r_gap) <= bandwidth and max(q_gap, r_gap) - last.length < maximum_gap:
                        history.append(ChainSeed(query_start, position, length))
                        continue
        chains = chains.insert(position, (rid, [ChainSeed(query_start, position, length)]))
    return [Chain(rid, tuple(seeds), fraction, index.names[rid] in alt_contigs) for rid, seeds in chains.ordered()]


def _keep_chains(bounds, minimum_seed, maximum_gap, mask_level, drop_ratio):
    kept = [0] * len(bounds)
    shadow = [-1] * len(bounds)
    representatives = []
    for i, (start, end, weight, alternate) in enumerate(bounds):
        overlapping = False
        for j in representatives:
            other_start, other_end, other_weight, other_alternate = bounds[j]
            shared = min(end, other_end) - max(start, other_start)
            span = min(end - start, other_end - other_start)
            if shared <= 0 or (other_alternate and not alternate) or shared < span * mask_level or span >= maximum_gap:
                continue
            overlapping = True
            if shadow[j] == -1:
                shadow[j] = i
            if weight < other_weight * drop_ratio and other_weight - weight >= minimum_seed * 2:
                break
        else:
            representatives.append(i)
            kept[i] = 2 if overlapping else 3
    for first in shadow:
        if first >= 0:
            kept[first] = 1
    return kept


_keep_packed_chains = njit(cache=True, nogil=True)(_keep_chains) if njit is not None else None


def filter_chains(chains: list[Chain], *, minimum_weight: int = 0, minimum_seed: int = 19,
                  maximum_gap: int = 10_000, mask_level: float = 0.5, drop_ratio: float = 0.5,
                  maximum_extensions: int = 1 << 30) -> list[Chain]:
    if not chains:
        return []
    if len(chains) == 1:
        chain = chains[0]
        return [replace(chain, kept=3)] if chain.weight >= minimum_weight else []
    weighted = [(chain, chain.weight) for chain in chains]
    ordered = sort_bwa_keys([item for item in weighted if item[1] >= minimum_weight], lambda pair: -pair[1])
    bounds = [(chain.start, chain.end, weight, int(chain.alternate)) for chain, weight in ordered]
    criteria = minimum_seed, maximum_gap, mask_level, drop_ratio
    if _keep_packed_chains is not None and len(bounds) >= 32:
        kept = _keep_packed_chains(np.asarray(bounds, dtype=np.int64), *criteria)
    else:
        kept = _keep_chains(bounds, *criteria)
    extended = 0
    result = []
    for (chain, _), status in zip(ordered, kept, strict=True):
        if 0 < status < 3:
            extended += 1
            if extended >= maximum_extensions:
                continue
        if status:
            result.append(replace(chain, kept=status))
    return result
