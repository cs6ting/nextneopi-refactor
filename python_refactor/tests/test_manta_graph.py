"""Manta graph-set merging cases from the v1.6.0 author fixtures."""

import unittest

from nextneopi.manta_graph import LocusGraph
from nextneopi.manta_locus import Locus


def _edge(left, right, weight=1, *, reverse=False):
    graph = Locus()
    a, b = graph.add(*left), graph.add(*right)
    graph.link(a, b, 0 if reverse else weight, weight if reverse else 0)
    graph.collapse_overlaps()
    return graph


class MantaGraphTest(unittest.TestCase):
    def test_search_budget_still_counts_the_ordered_probe_on_other_chromosomes(self):
        own = _edge(("a", 10, 20), ("b", 10, 20))
        last = _edge(("c", 50, 60), ("c", 50, 60))
        for budget, expected in ((2, None), (3, [])):
            with self.subTest(budget=budget):
                graph = LocusGraph(("a", "b", "c"), max_search_count=budget, max_search_density=1.0)
                graph.seed(((4, own), (7, last)))
                self.assertEqual(graph._find((0, 10, 20, 4, 0), 4, enforce_limits=True), expected)
                self.assertEqual(graph.highest_search_count, 3)

    def test_author_merges_only_edges_with_sufficient_support(self):
        left = ("a", 10, 60)
        observations = (_edge(left, ("b", 20, 30)), _edge(left, ("b", 20, 30)), _edge(left, ("c", 20, 30)))
        for minimum, expected_loci, expected_nodes, expected_edges in ((1, 1, 3, 4), (2, 2, 4, 4), (3, 3, 6, 6)):
            with self.subTest(minimum=minimum):
                graph = LocusGraph(("a", "b", "c"), minimum_weight=minimum)
                for locus in observations:
                    graph.add(locus)
                loci = [locus for _, locus in graph]
                self.assertEqual(len(loci), expected_loci)
                self.assertEqual(sum(len(locus.nodes) for locus in loci), expected_nodes)
                self.assertEqual(sum(len(node.edges) for locus in loci for node in locus.nodes.values()), expected_edges)

    def test_author_cleans_outgoing_evidence_on_one_chromosome(self):
        graph = LocusGraph(("a", "b", "c"), minimum_weight=2)
        for contig in ("b", "b", "c"):
            graph.add(_edge(("a", 10, 60), (contig, 20, 30)))
        graph.clean_region("c", 0, 70)
        self.assertEqual(len(list(graph)), 2)
        graph.clean_region("a", 0, 70)
        self.assertEqual(len(list(graph)), 1)
        self.assertEqual(graph.cleaned_weight, 1)

    def test_author_transitive_overlap_can_become_self_edge(self):
        endpoint = ("a", 30, 40)
        graph = LocusGraph(("a",), minimum_weight=6)
        for locus in (_edge(endpoint, ("a", 50, 60), 6),
                      _edge(("a", 10, 40), ("a", 10, 40), 3),
                      _edge(("a", 10, 20), ("a", 30, 60)),
                      _edge(endpoint, ("a", 10, 20), reverse=True),
                      _edge(endpoint, ("a", 10, 20), reverse=True)):
            graph.add(locus)
        graph.finish()
        (_, locus), = graph
        (index, node), = locus.nodes.items()
        self.assertEqual((node.start, node.stop, node.edges), (10, 60, {index: 12}))

    def test_candidate_edges_follow_saved_locus_order_and_require_two_directions(self):
        graph = LocusGraph(("a", "b", "c"), minimum_weight=2)
        weak = _edge(("a", 10, 20), ("b", 10, 20), 4)
        strong = _edge(("a", 40, 60), ("c", 30, 40), 3)
        strong.nodes[1].edges[0] = 2
        graph.seed(((4, weak), (7, strong)))
        graph.finish()
        edge, = graph.candidate_edges()
        self.assertEqual((edge.locus_id, edge.first_id, edge.second_id), (1, 0, 1))
        self.assertEqual((edge.first.contig, edge.second.contig), ("a", "c"))
