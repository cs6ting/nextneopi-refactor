"""Screen partial suffixes, then check every candidate using exact strings."""

from collections import defaultdict, deque

import numpy as np

try:
    from numba import njit
except ImportError:
    njit = None


def _scan(text, ends, seeds):
    # Two bits per symbol. Collisions only cost a look-up in the exact map.
    mask = (1 << 22) - 1
    allowed = np.zeros(mask + 1, dtype=np.uint8)
    for index in range(0, len(seeds), 13):
        code = 0
        for pos in range(index, index + 13):
            code = ((code << 2) | ((int(seeds[pos]) >> 1) & 3)) & mask
        allowed[code] = 1
    found = []
    begin = 0
    for row, end in enumerate(ends):
        code = 0
        start = len(found)
        for pos in range(begin, end):
            code = ((code << 2) | ((int(text[pos]) >> 1) & 3)) & mask
            if pos >= begin + 12 and allowed[code]:
                found.append((row, pos - begin - 12))
        # Preserve the original right-to-left visit order within each read.
        j = len(found) - 1
        while start < j:
            tmp = found[start]
            found[start] = found[j]
            found[j] = tmp
            start += 1
            j -= 1
        begin = end
    return found


_compiled_scan = njit(cache=True, nogil=True)(_scan) if njit else None


def _positions(rows, prefixes):
    if (
        _compiled_scan is not None
        and len(rows) > 128
        and all(x[2].isascii() for x in rows)
        and all(x.isascii() for x in prefixes)
    ):
        ends = np.cumsum([len(row[2]) for row in rows], dtype=np.int64)
        text = "".join(row[2] for row in rows).encode("ascii")
        seeds = "".join(prefixes).encode("ascii")
        return _compiled_scan(
            np.frombuffer(text, np.uint8), ends, np.frombuffer(seeds, np.uint8)
        )
    return (
        (i, k)
        for i, (_, _, seq, _) in enumerate(rows)
        for k in range(len(seq) - 13, -1, -1)
    )


def overlap_index(left, right):
    """Index only observed starts, retaining order for all score ties."""
    groups = defaultdict(list)
    prefixes = defaultdict(set)
    for _, chain, seq, _, _ in right:
        if len(seq) >= 13:
            prefixes[chain].add(seq[:13])
    for n, (ids, chain, seq, _, edge) in enumerate(left):
        tail = len(seq) - edge
        if tail >= 6 and len(seq) >= 13:
            for c in ("TRA", "TRD") if chain == "TRAD" else (chain,):
                if c in prefixes:
                    groups[c].append((n, ids, seq, tail))
    active = defaultdict(lambda: defaultdict(deque))
    lengths = defaultdict(set)
    for chain, rows in groups.items():
        allowed = prefixes[chain]
        for i, start in _positions(rows, allowed):
            n, ids, seq, tail = rows[i]
            prefix = seq[start : start + 13]
            if prefix not in allowed:
                continue
            lengths[chain, prefix].add(len(seq) - start)
            active[chain, seq[start:]][tail].append((n, ids))
    return active, {k: sorted(v, reverse=True) for k, v in lengths.items()}
