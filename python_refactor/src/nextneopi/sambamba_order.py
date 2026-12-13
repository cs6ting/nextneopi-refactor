"""Ordering used by Sambamba 1.0.1 to break ties in duplicate groups."""

from contextlib import ExitStack
from mmap import ACCESS_READ, mmap
from operator import itemgetter
from pathlib import Path
from struct import Struct

import numpy as np

try:
    from numba import njit
    from numba.extending import register_jitable
except ImportError:
    njit = None
    register_jitable = None

# Sambamba sorts fixed-size blocks, then merges them with the Phobos heap.
# The block boundaries and movements of equal keys affect the first winner.
# Xinok's original unstable sort is public domain (thirdparty/unstablesort.d).
_ROW = Struct(">QQIQQ")
_KEY = itemgetter(0)
_LOW_WORD = (1 << 64) - 1


def _before(high, low, a, b):
    return high[a] < high[b] or (high[a] == high[b] and low[a] < low[b])


if register_jitable is not None:
    _before = register_jitable(_before)


def _partition_index(order, high, low, start, end):
    size = end - start
    a, b, c = start, start + size // 4, start + size // 2
    d, e = b + size // 2, end - 1
    if _before(high, low, order[b], order[a]):
        order[a], order[b] = order[b], order[a]
    if _before(high, low, order[e], order[d]):
        order[d], order[e] = order[e], order[d]
    if _before(high, low, order[d], order[a]):
        order[a], order[d], order[b] = order[d], order[b], order[a]
        if _before(high, low, order[e], order[c]):
            order[c], order[d], order[e] = order[d], order[e], order[c]
        else:
            order[c], order[d] = order[d], order[c]
    elif _before(high, low, order[c], order[b]):
        order[b], order[c] = order[c], order[b]
    if _before(high, low, order[d], order[b]):
        order[b], order[d] = order[d], order[b]
        order[c], order[e] = order[e], order[c]
    if _before(high, low, order[d], order[c]):
        order[c], order[d] = order[d], order[c]
    order[start + 1], order[b] = order[b], order[start + 1]
    order[start + 2], order[c] = order[c], order[start + 2]
    order[e - 1], order[d] = order[d], order[e - 1]
    pivot = order[start + 2]
    left, right = start + 3, e - 2
    while left < right:
        if not _before(high, low, pivot, order[left]):
            left += 1
        else:
            order[left], order[right] = order[right], order[left]
            right -= 1
        if not _before(high, low, order[right], pivot):
            right -= 1
        else:
            order[left], order[right] = order[right], order[left]
            left += 1
    if not _before(high, low, pivot, order[left]):
        left += 1
    order[left - 1], order[start + 2] = order[start + 2], order[left - 1]
    return left - 1


def _sift_index(order, high, low, offset, start, end):
    node = start
    value = order[offset + node]
    while 2 * node + 1 < end:
        child = 2 * node + 1
        if child + 1 < end and _before(high, low, order[offset + child], order[offset + child + 1]):
            child += 1
        order[offset + node] = order[offset + child]
        node = child
    while node > start:
        parent = (node - 1) // 2
        if not _before(high, low, order[offset + parent], value):
            break
        order[offset + node] = order[offset + parent]
        node = parent
    order[offset + node] = value


if register_jitable is not None:
    _partition_index = register_jitable(_partition_index)
    _sift_index = register_jitable(_sift_index)


def _block_permutation(high, low):
    size = len(high)
    indices = np.arange(size, dtype=np.int64)
    stack = [(0, size, float(size))]
    while stack:
        start, end, depth = stack.pop()
        while end - start > 32:
            if depth < 1:
                length = end - start
                for node in range(length // 2 - 1, -1, -1):
                    _sift_index(indices, high, low, start, node, length)
                for last in range(length - 1, 0, -1):
                    indices[start], indices[start + last] = indices[start + last], indices[start]
                    _sift_index(indices, high, low, start, 0, last)
                start = end
                break
            depth /= 1.5
            mid = _partition_index(indices, high, low, start, end)
            if mid - start < end - mid - 1:
                stack.append((mid + 1, end, depth))
                end = mid
            else:
                stack.append((start, mid, depth))
                start = mid + 1
        for i in range(start + 1, end):
            value = indices[i]
            j = i
            while j > start and _before(high, low, value, indices[j - 1]):
                indices[j] = indices[j - 1]
                j -= 1
            indices[j] = value
    return indices


if njit is not None:
    _compiled_block_permutation = njit(cache=True, nogil=True)(_block_permutation)
else:
    _compiled_block_permutation = None


def sort_block(rows: list[tuple]) -> None:
    if _compiled_block_permutation is not None and len(rows) >= 4096:
        high = np.fromiter((row[0] >> 64 for row in rows), dtype=np.uint64, count=len(rows))
        low = np.fromiter((row[0] & _LOW_WORD for row in rows), dtype=np.uint64, count=len(rows))
        order = _compiled_block_permutation(high, low)
        rows[:] = [rows[index] for index in order]
        return

    def swap(a, b):
        rows[a], rows[b] = rows[b], rows[a]

    def partition(start, size):
        a, b, c = start, start + size // 4, start + size // 2
        d, e = b + size // 2, start + size - 1
        if rows[a][0] > rows[b][0]:
            swap(a, b)
        if rows[d][0] > rows[e][0]:
            swap(d, e)
        if rows[a][0] > rows[d][0]:
            rows[a], rows[d], rows[b] = rows[d], rows[b], rows[a]
            if rows[c][0] > rows[e][0]:
                rows[c], rows[d], rows[e] = rows[d], rows[e], rows[c]
            else:
                swap(c, d)
        elif rows[b][0] > rows[c][0]:
            swap(b, c)
        if rows[b][0] > rows[d][0]:
            swap(b, d)
            swap(c, e)
        if rows[c][0] > rows[d][0]:
            swap(c, d)
        swap(start + 1, b)
        swap(start + 2, c)
        swap(e - 1, d)
        pivot = rows[start + 2][0]
        left, right = start + 3, e - 2
        while left < right:
            if rows[left][0] <= pivot:
                left += 1
            else:
                rows[left], rows[right] = rows[right], rows[left]
                right -= 1
            if rows[right][0] >= pivot:
                right -= 1
            else:
                rows[left], rows[right] = rows[right], rows[left]
                left += 1
        if rows[left][0] <= pivot:
            left += 1
        swap(left - 1, start + 2)
        return left - 1

    def order(start, end, depth):
        while end - start > 32:
            if depth < 1:
                size = end - start
                for node in range(size // 2 - 1, -1, -1):
                    sift_offset(start, node, size)
                for last in range(size - 1, 0, -1):
                    swap(start, start + last)
                    sift_offset(start, 0, last)
                return
            depth /= 1.5
            mid = partition(start, end - start)
            if mid - start < end - mid - 1:
                order(start, mid, depth)
                start = mid + 1
            else:
                order(mid + 1, end, depth)
                end = mid
        rows[start:end] = sorted(rows[start:end], key=_KEY)

    def sift_offset(offset, start, end):
        node = start
        value = rows[offset + node]
        while (child := 2 * node + 1) < end:
            if child + 1 < end and rows[offset + child][0] < rows[offset + child + 1][0]:
                child += 1
            rows[offset + node] = rows[offset + child]
            node = child
        while node > start:
            parent = (node - 1) // 2
            if rows[offset + parent][0] >= value[0]:
                break
            rows[offset + node] = rows[offset + parent]
            node = parent
        rows[offset + node] = value

    order(0, len(rows), len(rows))


def write_block(rows: list[tuple], path: Path) -> None:
    sort_block(rows)
    with path.open("wb", buffering=1 << 20) as output:
        for key, score, first, second in rows:
            output.write(_ROW.pack(key >> 64, key & _LOW_WORD, score, first, second))


def merge_blocks(paths: list[Path], final: list[tuple]):
    """Merge runs in the same tie order as Phobos MultiwayMerge."""
    if not paths:
        yield from final
        return

    def decode(src):
        for high, low, score, first, second in _ROW.iter_unpack(src):
            yield ((high << 64) | low, score, first, second)

    def key(index):
        return heap[index][0][0]

    def swap(a, b):
        heap[a], heap[b] = heap[b], heap[a]

    with ExitStack() as stack:
        heap = []
        for path in paths:
            stream = stack.enter_context(path.open("rb"))
            data = stack.enter_context(mmap(stream.fileno(), 0, access=ACCESS_READ))
            iterator = decode(data)
            # Clearing this generator releases iter_unpack's exported buffer.
            stack.callback(iterator.close)
            heap.append((next(iterator), iterator))
        if final:
            iterator = iter(final)
            heap.append((next(iterator), iterator))

        for node in range(len(heap) // 2 - 1, -1, -1):
            child = node * 2 + 1
            while child < len(heap):
                if child + 1 < len(heap) and key(child + 1) <= key(child):
                    child += 1
                if key(node) <= key(child):
                    break
                swap(child, node)
                node = child
                child = node * 2 + 1

        while heap:
            row, iterator = heap[0]
            yield row
            last = heap.pop()
            if heap:
                heap[0] = last
                node = 0
                while (child := node * 2 + 1) < len(heap):
                    if child + 1 < len(heap) and key(child + 1) <= key(child):
                        child += 1
                    swap(child, node)
                    node = child
                while node:
                    parent = (node - 1) // 2
                    if key(parent) <= key(node):
                        break
                    swap(parent, node)
                    node = parent
            next_row = next(iterator, None)
            if next_row is not None:
                node = len(heap)
                heap.append((next_row, iterator))
                while node:
                    parent = (node - 1) // 2
                    if key(parent) <= key(node):
                        break
                    swap(parent, node)
                    node = parent
