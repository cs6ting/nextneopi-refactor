"""Deterministic coverage-limited fragment selection for diploid phasing."""

from collections.abc import Iterable, Sequence
from struct import iter_unpack

from .whatshap_evidence import Fragment


_HASH_MASK = (1 << 64) - 1
_HASH_MULTIPLIER = 0xC6A4A7935BD1E995
Priority = tuple[int, int, int]


def _gnu_string_hash(name: str) -> int:
    """Reproduce the read-name ordering of the frozen Linux libstdc++ build."""
    data = name.encode()
    aligned = len(data) & ~7
    state = 0xC70F6907 ^ ((len(data) * _HASH_MULTIPLIER) & _HASH_MASK)
    for (block,) in iter_unpack("<Q", data[:aligned]):
        block = (block * _HASH_MULTIPLIER) & _HASH_MASK
        block ^= block >> 47
        state ^= (block * _HASH_MULTIPLIER) & _HASH_MASK
        state = (state * _HASH_MULTIPLIER) & _HASH_MASK
    if aligned != len(data):
        state ^= int.from_bytes(data[aligned:], "little")
        state = (state * _HASH_MULTIPLIER) & _HASH_MASK
    state ^= state >> 47
    state = (state * _HASH_MULTIPLIER) & _HASH_MASK
    return state ^ (state >> 47)


def ordered_fragments(fragments: Iterable[Fragment]) -> list[Fragment]:
    return sorted(fragments, key=lambda read: (read.alleles[0][0], _gnu_string_hash(read.name) ^ read.source,
                                              read.name, read.source))


class _ReadHeap:
    """Indexed max-heap with strict score comparisons and left-child preference on ties."""

    def __init__(self, indices: Iterable[int], scores: Sequence[Priority]):
        self.heap: list[tuple[Priority, int]] = []
        self.locations = [-1] * len(scores)
        heap, locations = self.heap, self.locations
        for read in indices:
            priority = scores[read]
            index = len(heap)
            entry = (priority, read)
            heap.append(entry)
            while index:
                parent = (index - 1) // 2
                parent_entry = heap[parent]
                if parent_entry[0] >= priority:
                    break
                heap[index] = parent_entry
                locations[parent_entry[1]] = index
                index = parent
            heap[index] = entry
            locations[read] = index

    def __bool__(self) -> bool:
        return bool(self.heap)

    def _sift_down(self, index: int) -> None:
        items = self.heap
        locations = self.locations
        entry = items[index]
        size = len(items)
        while (child := index * 2 + 1) < size:
            right = child + 1
            if right < size and items[child][0] < items[right][0]:
                child = right
            child_entry = items[child]
            if entry[0] >= child_entry[0]:
                break
            items[index] = child_entry
            locations[child_entry[1]] = index
            index = child
        items[index] = entry
        locations[entry[1]] = index

    def pop(self) -> int:
        read = self.heap[0][1]
        final = self.heap.pop()
        self.locations[read] = -1
        if self.heap:
            self.heap[0] = final
            self._sift_down(0)
        return read

    def penalize(self, read: int, amount: int) -> None:
        index = self.locations[read]
        (new, total, quality), _ = self.heap[index]
        self.heap[index] = ((new - amount, total, quality), read)
        self._sift_down(index)


class _Components:
    def __init__(self, size: int):
        self.parents = list(range(size))

    def root(self, site: int) -> int:
        while site != self.parents[site]:
            self.parents[site] = self.parents[self.parents[site]]
            site = self.parents[site]
        return site

    def connect(self, sites: Sequence[int]) -> None:
        first = self.root(sites[0])
        for site in sites[1:]:
            other = self.root(site)
            bigger, smaller = max(first, other), min(first, other)
            self.parents[bigger] = smaller
            first = smaller


def _selection_pass(remaining, priority, calls, by_site, coverage, max_coverage):
    chosen = set()
    excluded = set()
    covered = set()
    heap = _ReadHeap(remaining, priority)
    while heap:
        read = heap.pop()
        sites = calls[read]
        start, stop = sites[0], sites[-1] + 1
        if max(coverage[start:stop]) >= max_coverage:
            excluded.add(read)
            continue
        new_sites = [site for site in sites if site not in covered]
        if not new_sites:
            continue
        chosen.add(read)
        covered.update(new_sites)
        for site in range(start, stop):
            coverage[site] += 1
        affected = set()
        for site in reversed(new_sites):
            affected.update(by_site[site])
        newly_covered = set(new_sites)
        for other in affected.difference(chosen):
            # WhatsHap 1.7 decreases the first score for sites outside this read's new positions.
            if heap.locations[other] != -1:
                heap.penalize(other, sum(site not in newly_covered for site in calls[other]))
    return chosen, excluded


def _bridge(remaining, priority, calls, components, coverage, max_coverage):
    chosen = set()
    heap = _ReadHeap(remaining, priority)
    while heap:
        read = heap.pop()
        sites = calls[read]
        start, stop = sites[0], sites[-1] + 1
        if max(coverage[start:stop]) >= max_coverage:
            remaining.remove(read)
        elif len({components.root(site) for site in sites}) > 1:
            chosen.add(read)
            remaining.remove(read)
            components.connect(sites)
            for site in range(start, stop):
                coverage[site] += 1
    return chosen


def select_fragment_indices(reads: Sequence[Fragment], max_coverage: int = 15, *, bridge: bool = True) -> set[int]:
    """Select indices from an already-ordered collection of multi-locus fragments."""
    if max_coverage <= 0:
        raise ValueError("Phasing coverage must be positive")
    if any(len(read.alleles) < 2 for read in reads):
        raise ValueError("Phasing selection requires at least two positions per fragment")
    positions = sorted({call[0] for read in reads for call in read.alleles})
    indices = {position: i for i, position in enumerate(positions)}
    by_site = [[] for _ in positions]
    calls = []
    priority = []
    for i, read in enumerate(reads):
        sites = tuple(indices[call[0]] for call in read.alleles)
        for site in sites:
            by_site[site].append(i)
        score = 2 * len(sites) - (sites[-1] - sites[0] + 1)
        calls.append(sites)
        priority.append((score, score, min(call[2] for call in read.alleles)))

    remaining = set(range(len(reads)))
    chosen = set()
    coverage = [0] * len(positions)
    while remaining:
        selection, excluded = _selection_pass(remaining, priority, calls, by_site, coverage, max_coverage)
        chosen.update(selection)
        remaining.difference_update(selection, excluded)
        if bridge:
            components = _Components(len(positions))
            for read in selection:
                components.connect(calls[read])
            chosen.update(_bridge(remaining, priority, calls, components, coverage, max_coverage))
    return chosen
