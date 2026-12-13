"""Directed graph operations for one Manta structural-variant locus."""

from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from itertools import combinations

from .manta_read_evidence import GraphObservation


@dataclass
class LocusNode:
    contig: str
    start: int
    stop: int
    evidence: tuple[int, int]
    edges: dict[int, int] = field(default_factory=dict)

    def overlaps(self, other):
        return self.contig == other.contig and self.start < other.stop and other.start < self.stop


class Locus:
    """Store reciprocal, independently weighted directed edges and optional self edges."""

    def __init__(self):
        self.nodes: dict[int, LocusNode] = {}
        self._next_id = 0

    def add(self, contig: str, start: int, stop: int, evidence: tuple[int, int] | None = None) -> int:
        if start < 0 or start >= stop:
            raise ValueError("A locus requires a nonempty half-open interval")
        key = self._next_id
        self._next_id += 1
        self.nodes[key] = LocusNode(contig, start, stop, (start, stop) if evidence is None else evidence)
        return key

    def link(self, left: int, right: int, forward: int = 1, reverse: int = 0) -> None:
        if forward < 0 or reverse < 0:
            raise ValueError("Locus evidence weights must be nonnegative")
        a, b = self.nodes[left].edges, self.nodes[right].edges
        if left == right:
            a[right] = a.get(right, 0) + max(forward, reverse)
        else:
            a[right] = a.get(right, 0) + forward
            b[left] = b.get(left, 0) + reverse

    def disconnect(self, key: int) -> None:
        node = self.nodes[key]
        for peer in node.edges:
            if peer != key:
                del self.nodes[peer].edges[key]
        node.edges.clear()

    def merge(self, source: int, target: int) -> None:
        src, dst = self.nodes[source], self.nodes[target]
        if source == target or src.contig != dst.contig:
            raise ValueError("Cannot merge these locus nodes")
        src_observed, dst_observed = any(src.edges.values()), any(dst.edges.values())
        if src_observed and not dst_observed:
            dst.evidence = src.evidence
        elif src_observed == dst_observed:
            low, high = dst.evidence
            dst.evidence = (min(low, src.evidence[0]), max(high, src.evidence[1]))
        dst.start, dst.stop = min(src.start, dst.start), max(src.stop, dst.stop)
        loop = src.edges.get(source, 0) + max(src.edges.get(target, 0), dst.edges.get(source, 0))
        if source in src.edges or target in src.edges:
            self.link(target, target, loop)
        for peer, count in src.edges.items():
            if peer != source and peer != target:
                self.link(target, peer, count, self.nodes[peer].edges[source])
        self.disconnect(source)
        del self.nodes[source]

    def collapse_overlaps(self) -> None:
        """Merge mutually overlapping nodes within this locus in descending node order."""
        while True:
            overlap = next(((high, low) for high, low in combinations(sorted(self.nodes, reverse=True), 2)
                            if self.nodes[high].overlaps(self.nodes[low])), None)
            if overlap is None:
                return
            self.merge(*overlap)

    def prune(self, minimum_weight: int, keys: tuple[int, ...] | None = None) -> int:
        """Clear weak outgoing support and discard edges with zero evidence in both directions."""
        removed = 0
        inspected = set()
        for key in self.nodes if keys is None else keys:
            inspected.add(key)
            edges = self.nodes[key].edges
            for peer, count in tuple(edges.items()):
                if count < minimum_weight:
                    removed += count
                    edges[peer] = 0
                if not edges[peer] and not self.nodes[peer].edges[key]:
                    del edges[peer]
                    if key != peer:
                        del self.nodes[peer].edges[key]
                        inspected.add(peer)
        for key in inspected:
            if not self.nodes[key].edges:
                del self.nodes[key]
        return removed


def observation_locus(observation: GraphObservation, alignment: tuple[int, int]) -> Locus:
    """Make a weighted locus from a single read observation."""
    locus = Locus()
    a, b = observation.local, observation.remote
    local = locus.add(a.contig, a.start, a.stop, evidence=alignment)
    remote = local if b is None else locus.add(b.contig, b.start, b.stop)
    locus.link(local, remote, observation.local_weight, observation.remote_weight)
    locus.collapse_overlaps()
    return locus


@dataclass(frozen=True)
class EdgeEvidence:
    local: tuple[int, int]
    remote: tuple[int, int]
    outgoing: int
    incoming: int


def _peak_interval_weight(intervals: Iterable[tuple[tuple[int, int], int]]) -> int:
    changes = Counter()
    for (start, stop), weight in intervals:
        changes[start] += weight
        changes[stop] -= weight
    peak = active = 0
    for position in sorted(changes):
        active += changes[position]
        peak = max(peak, active)
    return peak


def intersecting_edge_support(edges: Sequence[EdgeEvidence]) -> tuple[int, int]:
    """Compute directional merge support for edges intersecting the same query edge."""
    if len(edges) <= 2:
        return sum(edge.outgoing for edge in edges), sum(edge.incoming for edge in edges)
    return (
        min(_peak_interval_weight((edge.local, edge.outgoing) for edge in edges),
            _peak_interval_weight((edge.remote, edge.outgoing) for edge in edges)),
        min(_peak_interval_weight((edge.local, edge.incoming) for edge in edges),
            _peak_interval_weight((edge.remote, edge.incoming) for edge in edges)),
    )
