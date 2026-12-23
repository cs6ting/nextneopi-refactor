"""Compiled traversal of paired STAR windows. The scalar implementation is in star_stitch."""

from math import ceil, log2

import numpy as np
from numba import njit

from ._star_stitch_array import extension, gap_cut, gap_edits, _base

# Exon layout matches _Exon, with the two incoming junction endpoints split out.
Q, G, WIDTH, SIDE, DONOR, ACCEPTOR, OP, BONUS, STRAND, KNOWN, LEFT, RIGHT, EDITS, NEUTRAL, CREDIT, MOTIF, SHORT = range(17)
_FIELDS = 17


def _annotation_table(index, keys, shifted=False):
    """Keep uint8 SJ metadata in one int64 column and sort by lookup donor."""
    strands, motifs, repeats = index.junction_strands, index.junction_motifs, index.junction_repeats

    def rows():
        for key in keys:
            actual = keys[key] if shifted else key
            left, right = repeats.get(actual, (0, 0))
            yield key[0], key[1], (strands[actual] << 24) | (motifs[actual] << 16) | (left << 8) | right

    array = np.fromiter(rows(), dtype=np.dtype((np.int64, 3)), count=len(keys))
    return array[np.argsort(array[:, 0], kind="stable")]


def _annotations(index):
    cached = getattr(index, "_stitch_annotations", None)
    if cached is None:
        cached = (_annotation_table(index, index.junction_strands),
                  _annotation_table(index, index.junction_left_edges, True))
        index._stitch_annotations = cached
    return cached


@njit(cache=True)
def _lookup(table, donor, acceptor):
    lo, hi = 0, len(table)
    while lo < hi:
        mid = (lo + hi) // 2
        if table[mid, 0] < donor:
            lo = mid + 1
        else:
            hi = mid
    while lo < len(table) and table[lo, 0] == donor:
        if table[lo, 1] == acceptor:
            return table[lo, 2]
        lo += 1
    return -1


@njit(cache=True)
def _extend(block, right, prior, used, room, query, genome, origin, length, maximum):
    q = block[Q] + (block[WIDTH] if right else -1)
    g = block[G] + (block[WIDTH] if right else -1)
    if not 0 <= q < len(query) or query[q] == 5 or not room:
        return
    if room < 0:
        room = len(query) - q if right else q + 1
    best, size, edits = extension(query, genome, origin, length, q, g, 1 if right else -1,
                                  room, prior, used, maximum)
    if not right:
        block[Q] -= size
        block[G] -= size
    block[WIDTH] += size
    block[EDITS] += edits
    block[NEUTRAL] += size - best - 2 * edits


@njit(cache=True)
def _join(path, depth, query, genome, origin, length, maximum, limits, penalties, annotations, shifted, pair_max):
    """Stitch the seed at path[depth] onto an independent copy of the prefix."""
    a, b = path[depth - 1], path[depth]
    used = 0
    for i in range(depth):
        used += path[i, EDITS]
    if b[SIDE] != a[SIDE]:
        room = b[G] - path[0, G] + path[0, Q]
        if room < 0 and path[0, G] + origin >= path[0, Q]:
            return False
        matches = 0
        for i in range(depth):
            matches += path[i, WIDTH] - path[i, NEUTRAL] - path[i, EDITS] + path[i, CREDIT]
        old_edits, old_bases = a[EDITS], a[WIDTH] - a[NEUTRAL] - a[EDITS]
        _extend(a, True, matches, used, pair_max, query, genome, origin, length, maximum)
        matches += a[WIDTH] - a[NEUTRAL] - a[EDITS] - old_bases + b[WIDTH]
        _extend(b, False, matches, used + a[EDITS] - old_edits, room, query, genome, origin, length, maximum)
        return True

    q, g = a[Q] + a[WIDTH], a[G] + a[WIDTH]
    if (b[DONOR] >= 0 and b[DONOR] == a[DONOR] and b[ACCEPTOR] == a[ACCEPTOR]
            and b[Q] == q and b[G] > g):
        tag = _lookup(annotations, origin + g, origin + b[G])
        if tag < 0:
            # Small synthetic or partial indexes can lack a projected junction.
            # Replay this whole window on the scalar path.
            return None
        left, right = (tag >> 8) & 255, tag & 255
        motif = (tag >> 16) & 255
        if not motif and (b[WIDTH] <= right or a[WIDTH] <= left):
            return False
        b[OP], b[BONUS], b[STRAND], b[KNOWN] = 3, 2, tag >> 24, 1
        b[LEFT], b[RIGHT], b[MOTIF] = left, right, motif
        return True

    stop = b[Q] + b[WIDTH]
    if stop <= q or b[G] + b[WIDTH] <= g:
        return False
    if b[Q] < q:
        trim = q - b[Q]
        b[Q], b[G], b[WIDTH] = q, b[G] + trim, b[WIDTH] - trim
    gap = b[Q] - q
    delta = b[G] - g - gap
    if delta == 0:
        return False
    if delta < 0:
        size = -delta
        ref_gap = b[G] - g
        relative = best = cut = 0
        for i in range(ref_gap):
            base = _base(genome, origin, length, g + i)
            if base < 4:
                relative += int(query[q + i] == base) - int(query[q + i + size] == base)
            if relative > best:
                best, cut = relative, i + 1
        edits = neutral = 0
        for i in range(ref_gap):
            read = query[q + i + (size if i >= cut else 0)]
            base = _base(genome, origin, length, g + i)
            if read > 3 or base > 3:
                neutral += 1
            elif read != base:
                edits += 1
        if used + edits > maximum:
            return False
        a[WIDTH] += cut
        b[Q], b[G], b[WIDTH] = q + cut + size, g + cut, stop - q - cut - size
        b[OP], b[BONUS], b[EDITS], b[NEUTRAL], b[CREDIT] = 1, -2 - 2 * size, edits, neutral, max(0, -ref_gap)
        return True

    cut, motif, left, right = gap_cut(query, genome, origin, length, q - 1, g - 1,
                                      a[WIDTH], stop - q, delta, penalties)
    if a[WIDTH] + cut < 1:
        return False
    donor = origin + g + cut
    tag = _lookup(shifted, donor, donor + delta)
    shift = 0
    if tag >= 0:
        shift = (tag >> 8) & 255
    else:
        tag = _lookup(annotations, donor, donor + delta)
        if tag >= 0 and not ((tag >> 16) & 255) and ((tag >> 8) & 255):
            tag = -1
    edits, neutral = gap_edits(query, genome, origin, length, q, g, gap, cut, delta)
    if used + edits > maximum:
        return False
    op = 3 if delta >= 21 or tag >= 0 else 2
    if tag >= 0:
        motif = (tag >> 16) & 255
        if not motif:
            left, right = (tag >> 8) & 255, tag & 255
            if b[WIDTH] <= left or a[WIDTH] <= left:
                return False
            cut += shift
        bonus, strand = 2, tag >> 24
    else:
        bonus = penalties[motif] if op == 3 else -2 - 2 * delta
        strand = 2 - motif % 2 if motif else 0
    if op == 3:
        cap = limits[(motif + 1) // 2]
        if cap >= 0 and edits > cap:
            return False
    if stop - q - cut <= 0:
        return False
    a[WIDTH] += cut
    b[Q], b[G], b[WIDTH] = q + cut, g + cut + delta, stop - q - cut
    b[OP], b[BONUS], b[STRAND], b[KNOWN] = op, bonus, strand, int(tag >= 0)
    b[LEFT], b[RIGHT], b[EDITS], b[NEUTRAL], b[MOTIF] = left, right, edits, neutral, motif
    b[SHORT] = int(tag >= 0 and delta < 21)
    return True


@njit(cache=True)
def _valid(rows, n, sizes, query_length):
    strand = splice = 0
    total0 = total1 = 0
    split = n
    for i in range(n):
        row = rows[i]
        if row[SIDE] != rows[0, SIDE] and split == n:
            split = i
        if row[SIDE]:
            total1 += row[WIDTH]
        else:
            total0 += row[WIDTH]
        if row[OP] != 3:
            continue
        splice |= 1 << row[SIDE]
        strand |= row[STRAND]
        prev = rows[i - 1]
        if row[KNOWN]:
            if prev[WIDTH] < 3 and (prev[OP] == 0 or (prev[OP] == 3 and not prev[KNOWN])):
                return False
            if row[WIDTH] < 3 and (i + 1 == n or rows[i + 1, OP] == 0
                                   or (rows[i + 1, OP] == 3 and not rows[i + 1, KNOWN])):
                return False
        elif prev[WIDTH] < 5 + row[LEFT] or row[WIDTH] < 5 + row[RIGHT]:
            return False
    if (strand == 3 or (splice & 1 and total0 < int(0.66 * sizes[0]))
            or (splice & 2 and total1 < int(0.66 * sizes[1]))):
        return False
    if split == n:
        return True
    first, last = rows[0], rows[n - 1]
    if last[G] + last[WIDTH] <= first[G]:
        return False
    end = rows[split - 1, G] + rows[split - 1, WIDTH]
    if end <= rows[split, G]:
        return True
    if first[G] > rows[split, G] + first[Q] or end > last[G] + query_length - last[Q]:
        return False
    j = split + 1
    for i in range(1, split):
        if rows[i, OP] != 3 or rows[i, G] < rows[split, G] + rows[split, WIDTH]:
            continue
        while j < n and rows[j, OP] != 3:
            j += 1
        if j == n:
            break
        if (rows[i - 1, G] + rows[i - 1, WIDTH] != rows[j - 1, G] + rows[j - 1, WIDTH]
                or rows[i, G] != rows[j, G]):
            return False
        j += 1
    return True


@njit(cache=True)
def _covers(outer, m, inner, n):
    if (outer[0, Q] > inner[0, Q]
            or outer[m - 1, Q] + outer[m - 1, WIDTH] < inner[n - 1, Q] + inner[n - 1, WIDTH]):
        return False
    j = 0
    for i in range(n):
        pos = inner[i, Q]
        stop = pos + inner[i, WIDTH]
        while pos < stop:
            end = outer[j, Q] + outer[j, WIDTH]
            if end <= pos:
                j += 1
                continue
            if outer[j, Q] > pos or outer[j, G] - outer[j, Q] != inner[i, G] - inner[i, Q]:
                return False
            pos = end
    return True


@njit(cache=True)
def _record(rows, n, rank, meta, store, count, limit, best, chim):
    span = rows[n - 1, G] + rows[n - 1, WIDTH] - rows[0, G]
    mapped = delta = 0
    for i in range(n):
        mapped += rows[i, WIDTH]
        delta += rows[i, BONUS] - rows[i, NEUTRAL] - 2 * rows[i, EDITS]
    score = max(0, mapped + delta + ceil(-0.25 * log2(span) - 0.5))
    side = rows[0, SIDE]
    single = rows[n - 1, SIDE] == side
    if single:
        best[side] = max(best[side], score)
    if (not chim and count and score + 1 < meta[rank[0], 0]
            and (not single or score + 1 < best[side])):
        return count
    # The rank array contains both live rows and the free slots after them.
    i = 0
    while i < count:
        k = rank[i]
        if mapped <= meta[k, 2] and score < meta[k, 0]:
            if _covers(store[k], meta[k, 3], rows, n):
                return count
        elif meta[k, 2] <= mapped and _covers(rows, n, store[k], meta[k, 3]):
            count -= 1
            for j in range(i, count):
                rank[j] = rank[j + 1]
            rank[count] = k
            continue
        i += 1
    pos = count
    for i in range(count):
        k = rank[i]
        if score > meta[k, 0] or (score == meta[k, 0] and span < meta[k, 1]):
            pos = i
            break
    if pos == limit:
        return count
    k = rank[count]
    for i in range(count, pos, -1):
        rank[i] = rank[i - 1]
    rank[pos] = k
    meta[k, 0], meta[k, 1], meta[k, 2], meta[k, 3] = score, span, mapped, n
    for i in range(n):
        for j in range(_FIELDS):
            store[k, i, j] = rows[i, j]
    return min(limit, count + 1)


@njit(cache=True)
def _search(seeds, anchors, last_anchor, best, chim, limit, query, genome, origin, length,
            maximum, sizes, reverse, limits, penalties, annotations, shifted, pair_max, max_exons):
    """Iterative inclusion-first DFS. Only chosen seeds consume a stack frame."""
    depth_cap = min(max_exons, len(seeds))
    stack = np.empty((depth_cap + 1, depth_cap, _FIELDS), np.int64)
    cursor = np.zeros(depth_cap + 1, np.int64)
    anchored = np.zeros(depth_cap + 1, np.int64)
    rank = np.arange(limit + 1)
    store = np.empty((limit + 1, depth_cap, _FIELDS), np.int64)
    meta = np.empty((limit + 1, 4), np.int64)
    n = count = 0
    while n >= 0:
        i = cursor[n]
        if i < 0:
            n -= 1
            continue
        if i < len(seeds):
            cursor[n] = -1 if i == last_anchor and not anchored[n] else i + 1
            if n == depth_cap:
                continue
            dest = stack[n + 1]
            for j in range(n):
                for k in range(_FIELDS):
                    dest[j, k] = stack[n, j, k]
            for k in range(_FIELDS):
                dest[n, k] = seeds[i, k]
            if n:
                joined = _join(dest, n, query, genome, origin, length, maximum, limits, penalties,
                               annotations, shifted, pair_max)
                if joined is None:
                    return -1, rank, meta, store
                if not joined:
                    continue
            n += 1
            cursor[n], anchored[n] = i + 1, anchored[n - 1] or anchors[i]
            continue
        if not n:
            break
        rows = stack[n]
        if rows[n - 1, Q] + rows[n - 1, WIDTH] > 1:
            used = 0
            for j in range(n):
                used += rows[j, EDITS]
            for right in (reverse, not reverse):
                at = n - 1 if right else 0
                prior = rows[n - 1, Q] + rows[n - 1, WIDTH] - rows[0, Q]
                before = rows[at, EDITS]
                _extend(rows[at], right, prior, used, -1, query, genome, origin, length, maximum)
                used += rows[at, EDITS] - before
            if _valid(rows, n, sizes, len(query)):
                count = _record(rows, n, rank, meta, store, count, limit, best, chim)
        n -= 1
    return count, rank, meta, store


def enumerate_window(window, seeds, last_anchor, best_by_mate, chim, limit, penalties, pair_max,
                     max_exons, exon_type, candidate_type):
    index = window.index
    inputs = np.zeros((len(seeds), _FIELDS), np.int64)
    anchors = np.empty(len(seeds), np.int64)
    for i, (e, anchor) in enumerate(seeds):
        inputs[i, :6] = e.q, e.g, e.length, e.side, *(e.junction or (-1, -1))
        anchors[i] = anchor
    best = np.asarray(best_by_mate, np.int64)
    count, rank, meta, store = _search(
        inputs, anchors, last_anchor, best, chim, limit, window.query, index._index_arrays[0], window.origin,
        window.length, window.maximum, window.sizes, window.reverse, tuple(window.limits), penalties,
        *_annotations(index), pair_max, max_exons)
    if count < 0:
        return None
    best_by_mate[:] = best.tolist()
    table = []
    for k in rank[:count]:
        score, span, mapped, n = meta[k].tolist()
        blocks = tuple(exon_type(*r[:4], None if r[DONOR] < 0 else (r[DONOR], r[ACCEPTOR]),
                                 r[OP], r[BONUS], r[STRAND], bool(r[KNOWN]), *r[LEFT:SHORT], bool(r[SHORT]))
                       for r in store[k, :n].tolist())
        table.append(candidate_type(score, span, blocks, mapped))
    return table
