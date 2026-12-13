"""Merge and denoise Manta DNA breakpoint graphs."""

from bisect import bisect_left, insort
from collections.abc import Iterable
from dataclasses import dataclass
from heapq import heapify, heappop, heappush
from itertools import chain

from .manta_locus import EdgeEvidence, Locus, LocusNode, intersecting_edge_support


Address = tuple[int, int]
IndexKey = tuple[int, int, int, int, int]


def _fill_node_gap(locus: Locus, erased: int) -> None:
    """Match the graph's dense node numbering after an erasure."""
    tail = max(locus.nodes, default=-1)
    if erased < tail:
        moved = locus.nodes.pop(tail)
        for target in tuple(moved.edges):
            peer = moved if target == tail else locus.nodes[target]
            peer.edges[erased] = peer.edges.pop(tail)
        locus.nodes[erased] = moved
    locus._next_id = len(locus.nodes)


@dataclass(frozen=True)
class CandidateEdge:
    locus_id: int
    first_id: int
    second_id: int
    first: LocusNode
    second: LocusNode
    isolated: bool = False


class LocusGraph:
    def __init__(self, references: Iterable[str], *, minimum_weight: int = 9,
                 max_search_count: int = 500, max_search_density: float = .5):
        self.references = tuple(references)
        self._ranks = {name: rank for rank, name in enumerate(self.references)}
        self._widths = [0] * len(self.references)
        self._index: dict[int, list[IndexKey]] = {}
        self._indexed_ranks: list[int] = []
        self._loci: list[Locus | None] = []
        self._free: list[int] = []
        self.minimum_weight = minimum_weight
        self.max_search_count = max_search_count
        self.max_search_density = max_search_density
        self.highest_search_count = 0
        self.highest_search_density = 0.
        self.cleaned_weight = 0
        self.finalized = False

    def __iter__(self):
        return ((i, locus) for i, locus in enumerate(self._loci) if locus is not None)

    def _key(self, node: LocusNode, locus: int, index: int) -> IndexKey:
        return self._ranks[node.contig], node.start, node.stop, locus, index

    def _add_key(self, node: LocusNode, locus: int, index: int) -> None:
        key = self._key(node, locus, index)
        rank = key[0]
        self._widths[rank] = max(self._widths[rank], node.stop - node.start)
        bucket = self._index.get(rank)
        if bucket is None:
            self._index[rank] = [key]
            insort(self._indexed_ranks, rank)
        else:
            insort(bucket, key)

    def _remove_key(self, node: LocusNode, locus: int, index: int) -> None:
        key = self._key(node, locus, index)
        rank = key[0]
        bucket = self._index[rank]
        offset = bisect_left(bucket, key)
        if offset == len(bucket) or bucket[offset] != key:
            raise ValueError(f"Missing graph address {key}")
        bucket.pop(offset)
        if not bucket:
            del self._index[rank]
            self._indexed_ranks.pop(bisect_left(self._indexed_ranks, rank))

    def _append_nodes(self, dest: int, other: Locus) -> None:
        locus = self._loci[dest]
        offset = len(locus.nodes)
        for index, node in sorted(other.nodes.items()):
            key = locus.add(node.contig, node.start, node.stop, node.evidence)
            if key != index + offset:
                raise ValueError("Graph input nodes must be numbered consecutively")
            locus.nodes[key].edges = {peer + offset: count for peer, count in node.edges.items()}
            self._add_key(node, dest, key)

    def seed(self, loci: Iterable[tuple[int, Locus]]) -> None:
        """Load the first shard including its existing locus identifiers."""
        if self._loci:
            raise ValueError("A seeded graph must start empty")
        for index, locus in loci:
            if index < len(self._loci):
                raise ValueError("Initial loci must be in ascending index order")
            self._loci.extend([None] * (index - len(self._loci)))
            self._loci.append(Locus())
            self._append_nodes(index, locus)
        self._free = [i for i, locus in enumerate(self._loci) if locus is None]
        heapify(self._free)

    def _insert(self, other: Locus) -> int:
        if self._free:
            index = heappop(self._free)
            self._loci[index] = Locus()
        else:
            index = len(self._loci)
            self._loci.append(Locus())
        self._append_nodes(index, other)
        return index

    def _clear(self, index: int) -> None:
        locus = self._loci[index]
        for key, node in locus.nodes.items():
            self._remove_key(node, index, key)
        self._loci[index] = None
        heappush(self._free, index)

    def _count_until_other_reference(self, rank: int, direction: int, excluded: int, budget: int) -> int:
        """Count the stopping probe when the ordered search leaves a reference."""
        ranks = self._indexed_ranks
        middle = bisect_left(ranks, rank)
        if direction == 1 and middle < len(ranks) and ranks[middle] == rank:
            middle += 1
        indices = range(middle, len(ranks)) if direction == 1 else range(middle - 1, -1, -1)
        tested = 0
        for offset in indices:
            bucket = self._index[ranks[offset]]
            for key in bucket if direction == 1 else reversed(bucket):
                tested += 1
                if tested > budget or key[3] != excluded:
                    return tested
        return tested

    def _find(self, query: IndexKey, excluded: int, *, enforce_limits: bool = False) -> list[Address] | None:
        rank, start, stop, _, _ = query
        width = self._widths[rank]
        bucket = self._index.get(rank, ())
        middle = bisect_left(bucket, query)
        if not enforce_limits:
            first = bisect_left(bucket, (rank, start - width))
            last = bisect_left(bucket, (rank, stop))
            return [(locus, node) for _, _, high, locus, node in
                    chain(bucket[middle:last], reversed(bucket[first:middle]))
                    if locus != excluded and start < high]

        tested = 0
        matches = []
        for direction, indices in ((1, range(middle, len(bucket))), (-1, range(middle - 1, -1, -1))):
            for offset in indices:
                tested += 1
                if tested > self.max_search_count:
                    break
                _, low, high, locus, node = bucket[offset]
                if locus == excluded:
                    continue
                if low >= stop if direction == 1 else low + width < start:
                    break
                if start < high and low < stop:
                    matches.append((locus, node))
            else:
                tested += self._count_until_other_reference(rank, direction, excluded, self.max_search_count - tested)
            if tested > self.max_search_count:
                break
        span = stop - max(0, start - width)
        density = tested / max(40, span)
        self.highest_search_count = max(self.highest_search_count, tested)
        self.highest_search_density = max(self.highest_search_density, density)
        if tested > self.max_search_count or density > self.max_search_density:
            return None
        return matches

    def _node(self, address: Address) -> LocusNode:
        locus, node = address
        return self._loci[locus].nodes[node]

    def _signal(self, address: Address) -> bool:
        locus, index = address
        nodes = self._loci[locus].nodes
        return any(max(count, nodes[neighbor].edges[index]) >= self.minimum_weight
                   for neighbor, count in nodes[index].edges.items())

    def _edge(self, address: Address, neighbor: int) -> EdgeEvidence:
        source = self._node(address)
        target = self._node((address[0], neighbor))
        return EdgeEvidence((source.start, source.stop), (target.start, target.stop),
                            source.edges[neighbor], target.edges[address[1]])

    def _mergeable(self, origin: int, query_index: int, copied: bool) -> set[Address]:
        query = self._node((origin, query_index))
        hits = self._find(self._key(query, origin, query_index), origin)
        if not hits:
            return set()
        signal = {address for address in hits if self._signal(address)}
        mergeable = set()
        for query_peer in sorted(query.edges):
            remote = self._node((origin, query_peer))
            edges = [(address, peer) for address in hits for peer in self._node(address).edges
                     if remote.overlaps(self._node((address[0], peer)))]
            evidence = [self._edge(address, peer) for address, peer in edges]
            if not copied:
                evidence.append(self._edge((origin, query_index), query_peer))
            if max(intersecting_edge_support(evidence)) < self.minimum_weight:
                continue
            local_hits = {address for address, _ in edges}
            remote_hits = {(address[0], peer) for address, peer in edges}
            neighbors = set(hits)
            for address in local_hits:
                neighbors.update(self._find(self._key(self._node(address), *address), origin))
            for address in neighbors:
                if self._signal(address):
                    signal.add(address)
            if (neighbors - signal) & remote_hits:
                mergeable.update(remote_hits)
                for address in remote_hits:
                    signal.update(peer for peer in self._find(self._key(self._node(address), *address), origin)
                                  if self._signal(peer))
            mergeable.update(local_hits)
            mergeable.update(signal)
        return mergeable

    def _merge_nodes(self, locus_index: int, source: int, target: int) -> None:
        locus = self._loci[locus_index]
        tail = len(locus.nodes) - 1
        changed = {source, target, tail}
        for index in changed:
            self._remove_key(locus.nodes[index], locus_index, index)
        locus.merge(source, target)
        _fill_node_gap(locus, source)
        for index in changed.intersection(locus.nodes):
            self._add_key(locus.nodes[index], locus_index, index)

    def add(self, other: Locus) -> None:
        """Insert one connected locus using evidence on both ends of each edge."""
        if self.finalized or not other.nodes:
            raise ValueError("Expected a nonempty locus and a mutable graph")
        origin = head = self._insert(other)
        keys = sorted(self._key(node, origin, index) for index, node in other.nodes.items())
        if len(keys) <= 2:
            if any(self._find(key, origin, enforce_limits=True) is None for key in keys):
                self._clear(origin)
                return
        for *_, index in keys:
            hits = self._mergeable(origin, index, head != origin)
            if len(hits) < (1 if head == origin else 2):
                continue
            while (loci := sorted({locus for locus, _ in hits})) != [head]:
                new_head = loci[0]
                for source in dict.fromkeys((head, *loci)):
                    if source != new_head:
                        self._append_nodes(new_head, self._loci[source])
                        if source != origin:
                            self._clear(source)
                head = new_head
                hits = self._mergeable(origin, index, True)
                if not hits:
                    raise ValueError("Merged graph no longer intersects its input")
            query = self._node((origin, index))
            target, = sorted(node for _, node in hits if self._node((head, node)).start <= query.start
                             and self._node((head, node)).stop >= query.stop)[:1]
            for _, node in sorted(hits, reverse=True):
                if node == target:
                    continue
                source, target = max(node, target), min(node, target)
                self._merge_nodes(head, source, target)
        if origin != head:
            self._clear(origin)

    def _prune(self, index: int, keys: tuple[int, ...] | None = None) -> None:
        locus = self._loci[index]
        original = dict(locus.nodes)
        self.cleaned_weight += locus.prune(self.minimum_weight, keys)
        erased = sorted(original.keys() - locus.nodes.keys(), reverse=True)
        if not erased:
            return
        for key, node in original.items():
            self._remove_key(node, index, key)
        if not locus.nodes:
            self._loci[index] = None
            heappush(self._free, index)
            return
        for key in erased:
            _fill_node_gap(locus, key)
        for key, node in locus.nodes.items():
            self._add_key(node, index, key)

    def clean_region(self, contig: str, start: int, stop: int) -> None:
        """Clear low-weight outgoing edges from nodes overlapping a scan range."""
        # The source reserves an empty locus while querying the interval index.
        address = (self._free[0] if self._free else len(self._loci))
        if address == len(self._loci):
            self._loci.append(None)
            heappush(self._free, address)
        hits = self._find((self._ranks[contig], start, stop, address, 0), address)
        for locus, node in sorted(hits, reverse=True):
            if self._loci[locus] is not None and node in self._loci[locus].nodes:
                self._prune(locus, (node,))

    def finish(self) -> None:
        for index, _ in self:
            self._prune(index)
        self.finalized = True

    def candidate_edges(self, maximum_degree: int = 10):
        """Yield bidirectional candidate edges in the saved graph's numbering."""
        if not self.finalized:
            raise ValueError("Candidate edges require a finalized graph")
        for locus_id, (_, locus) in enumerate(self):
            for first_id, first in sorted(locus.nodes.items()):
                for second_id, count in sorted(first.edges.items()):
                    if second_id < first_id or count < self.minimum_weight:
                        continue
                    second = locus.nodes[second_id]
                    if second.edges[first_id] < self.minimum_weight:
                        continue
                    if maximum_degree and min(len(first.edges), len(second.edges)) > maximum_degree:
                        continue
                    isolated = False
                    if first_id == second_id:
                        paired_neighbors = sum(
                            weight >= self.minimum_weight and locus.nodes[neighbor].edges[first_id] >= self.minimum_weight
                            for neighbor, weight in first.edges.items() if neighbor != first_id
                        )
                        isolated = not (len(first.edges) <= 5 and 1 <= paired_neighbors <= 2)
                    yield CandidateEdge(locus_id, first_id, second_id, first, second, isolated)
