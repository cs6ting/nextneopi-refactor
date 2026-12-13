"""Compress the weighted assembly graph before ranking germline haplotypes."""

from collections import Counter
from heapq import heappop, heappush
from math import inf, log10
from os.path import commonprefix
from typing import NamedTuple


_REVERSE_BASE_ORDER = bytes(range(255, -1, -1))


class _Support(NamedTuple):
    weight: int
    reference: bool


class SequenceGraph:
    def __init__(self, threading_graph, vertices):
        self.sequences = {}
        self.incoming = {}
        self.outgoing = {}
        self._next_node = 0
        for node in sorted(vertices):
            bases = threading_graph.vertices[node]
            self._add_node(bases if node == 0 else bases[-1:])
        self.reference_source = 0
        indices = dict(zip(sorted(vertices), self.sequences, strict=True))
        for node in indices:
            for target, edge in threading_graph.outgoing[node].items():
                if target in indices:
                    self._connect(indices[node], indices[target], _Support(edge.weight, edge.reference))

    def _add_node(self, bases):
        node = self._next_node
        self._next_node += 1
        self.sequences[node] = bases
        self.incoming[node] = {}
        self.outgoing[node] = {}
        return node

    def _connect(self, left, right, support):
        if right not in self.outgoing[left]:
            self.outgoing[left][right] = self.incoming[right][left] = support

    def _remove_node(self, node):
        del self.sequences[node]
        for parent in self.incoming.pop(node):
            del self.outgoing[parent][node]
        for child in self.outgoing.pop(node):
            del self.incoming[child][node]

    def _reference(self, node):
        return any(edge.reference for edge in self.incoming[node].values()) or any(
            edge.reference for edge in self.outgoing[node].values()
        )

    def _replace_chain(self, chain):
        first, last = chain[0], chain[-1]
        merged = self._add_node(b"".join(self.sequences[node] for node in chain))
        for parent, edge in self.incoming[first].items():
            self._connect(parent, merged, edge)
        for child, edge in self.outgoing[last].items():
            self._connect(merged, child, edge)
        for node in chain:
            self._remove_node(node)
        if first == self.reference_source:
            self.reference_source = merged

    def _zip_chains(self):
        starts = [
            node for node, outgoing in self.outgoing.items()
            if len(outgoing) == 1 and (len(self.incoming[node]) != 1
                                      or len(self.outgoing[next(iter(self.incoming[node]))]) > 1)
        ]
        changed = False
        for first in starts:
            chain = [first]
            is_reference = self._reference(first)
            while len(self.outgoing[chain[-1]]) == 1:
                child = next(iter(self.outgoing[chain[-1]]))
                if len(self.incoming[child]) != 1 or self._reference(child) != is_reference:
                    break
                chain.append(child)
            if len(chain) > 1:
                self._replace_chain(chain)
                changed = True
        return changed

    def _split_bubble(self, top, bottom, branches, prefix, suffix):
        paths = [
            (self.sequences[node][len(prefix):len(self.sequences[node]) - len(suffix)],
             self.incoming[node][top],
             self.outgoing[node][bottom] if bottom is not None else _Support(0, self._reference(node)))
            for node in branches
        ]
        for node in branches:
            self._remove_node(node)
        if prefix:
            original_top, top = top, self._add_node(prefix)
            self._connect(original_top, top, _Support(1, any(edge.reference for _, edge, _ in paths)))
        if suffix:
            original_bottom, bottom = bottom, self._add_node(suffix)
            if original_bottom is not None:
                self._connect(bottom, original_bottom, _Support(1, any(edge.reference for _, _, edge in paths)))
        direct_weight = 0
        direct_reference = False
        has_direct = False
        for bases, left, right in paths:
            if bases:
                node = self._add_node(bases)
                self._connect(top, node, left)
                if bottom is not None:
                    self._connect(node, bottom, right)
            else:
                has_direct = True
                direct_weight += left.weight + right.weight
                direct_reference |= left.reference or right.reference
        if has_direct:
            self._connect(top, bottom, _Support(direct_weight, direct_reference))

    def _factor_branches(self, top, *, tails=False):
        branches = tuple(self.outgoing[top])
        if len(branches) < 2 or any(len(self.incoming[node]) != 1 for node in branches):
            return False
        if tails:
            bottom = None
            if any(self.outgoing[node] for node in branches):
                return False
        else:
            first = self.outgoing[branches[0]]
            if len(first) != 1:
                return False
            bottom = next(iter(first))
            if len(self.incoming[bottom]) != len(branches) or any(
                len(self.outgoing[node]) != 1 or bottom not in self.outgoing[node] for node in branches
            ):
                return False
        sequences = [self.sequences[node] for node in branches]
        prefix = commonprefix(sequences)
        suffix = commonprefix([sequence[len(prefix):][::-1] for sequence in sequences])[::-1]
        if (tails and len(suffix) < 10) or not (prefix or suffix):
            return False
        self._split_bubble(top, bottom, branches, prefix, suffix)
        return True

    def _split_common_suffix(self, bottom):
        branches = tuple(self.incoming[bottom])
        if len(branches) < 2 or any(len(self.outgoing[node]) != 1 for node in branches):
            return False
        suffix = commonprefix([self.sequences[node][::-1] for node in branches])[::-1]
        if not suffix or all(len(self.sequences[node]) == len(suffix) for node in branches):
            return False
        if self.reference_source in branches and self.sequences[self.reference_source] == suffix:
            return False
        for node in branches:
            tail = self._add_node(suffix)
            edge = self.outgoing[node][bottom]
            self._connect(tail, bottom, edge)
            prefix = self.sequences[node][:-len(suffix)]
            if prefix:
                head = self._add_node(prefix)
                self._connect(head, tail, _Support(1, edge.reference))
            else:
                head = tail
            for parent, incoming in self.incoming[node].items():
                self._connect(parent, head, incoming)
            if node == self.reference_source:
                self.reference_source = head
            self._remove_node(node)
        return True

    def _merge_common_suffix(self, bottom):
        parents = tuple(self.incoming[bottom])
        if not parents:
            return False
        prefix = self.sequences[parents[0]]
        if any(self.sequences[node] != prefix or len(self.outgoing[node]) != 1 or not self.incoming[node]
               for node in parents):
            return False
        merged = self._add_node(prefix + self.sequences[bottom])
        for node in parents:
            for parent, edge in self.incoming[node].items():
                self._connect(parent, merged, edge)
        for child, edge in self.outgoing[bottom].items():
            self._connect(merged, child, edge)
        for node in (*parents, bottom):
            self._remove_node(node)
        return True

    def simplify(self):
        self._zip_chains()
        previous = None
        for cycle in range(101):
            changed = False
            already_split = set()

            def split_once(node):
                if node in already_split:
                    return False
                already_split.add(node)
                return self._split_common_suffix(node)

            for transform in (self._factor_branches, lambda node: self._factor_branches(node, tails=True),
                              split_once, self._merge_common_suffix):
                while any(transform(node) for node in self.sequences):
                    changed = True
            changed |= self._zip_chains()
            if not changed:
                return
            if cycle > 5:
                current = Counter((self.sequences[a], tuple((self.sequences[b], edge) for b, edge in outgoing.items()))
                                  for a, outgoing in self.outgoing.items())
                if current == previous:
                    return
                previous = current
        raise RuntimeError("Germline sequence graph simplification did not converge")

    def ranked_paths(self, limit):
        def rank(sequence):
            return sequence.translate(_REVERSE_BASE_ORDER) + b"\xff"

        start = self.reference_source
        bases = self.sequences[start]
        queue = [(0.0, rank(bases), bases, start)]
        visits = Counter()
        emitted = 0
        while queue and emitted < limit:
            penalty, _, bases, node = heappop(queue)
            outgoing = self.outgoing[node]
            if not outgoing:
                emitted += 1
                yield bases, -penalty
                continue
            if visits[node] >= limit:
                continue
            visits[node] += 1
            total = sum(edge.weight for edge in outgoing.values())
            for target, edge in outgoing.items():
                next_bases = bases + self.sequences[target]
                score = penalty + (log10(total) - log10(edge.weight)) if edge.weight else inf
                heappush(queue, (score, rank(next_bases), next_bases, target))
