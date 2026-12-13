"""Reconnect one-sided assembly branches using Mutect2's default recovery rules."""

from typing import TYPE_CHECKING

from .haplotype_alignment import Cigar, DANGLING_SCORES, affine_alignment

if TYPE_CHECKING:
    from .local_assembly import ThreadingGraph


_MIN_BRANCH_EDGES = 4


def branch_alignment(reference: bytes, alternate: bytes) -> Cigar:
    cigar, _ = affine_alignment(reference, alternate, DANGLING_SCORES, "leading_indel")
    return cigar[:-1] if cigar and cigar[-1][0] == "D" else cigar


def add_bridge(graph: "ThreadingGraph", source: int, target: int) -> bool:
    if target in graph.outgoing[source] or source in graph.connected(target, graph.outgoing):
        return False
    graph.add_edge(source, target, "", False)
    return True


def recover_tail(graph: "ThreadingGraph", tip: int, minimum_support: int) -> bool:
    alternate = []
    anchor = tip
    while len(graph.incoming[anchor]) == 1 and len(graph.outgoing[anchor]) < 2:
        parent, edge = next(iter(graph.incoming[anchor].items()))
        if max(edge.counts.values()) < minimum_support:
            alternate.clear()
        else:
            alternate.append(anchor)
        anchor = parent
    if anchor == 0 or len(graph.outgoing[anchor]) < 2 or len(alternate) < _MIN_BRANCH_EDGES:
        return False
    alternate.append(anchor)
    alternate.reverse()

    reference = [anchor]
    excluded_edge = max(graph.incoming[alternate[1]].values(), key=lambda edge: edge.weight)
    while outgoing := graph.outgoing[reference[-1]]:
        next_vertex = next((node for node, edge in outgoing.items() if edge.reference), None)
        if next_vertex is None:
            other = [node for node, edge in outgoing.items() if edge is not excluded_edge]
            if len(other) != 1:
                break
            next_vertex = other[0]
        reference.append(next_vertex)

    ref_bases = bytes(graph.vertices[node][-1] for node in reference)
    alt_bases = bytes(graph.vertices[node][-1] for node in alternate)
    cigar = branch_alignment(ref_bases, alt_bases)
    if not 1 <= len(cigar) <= 3 or cigar[-1][0] != "M":
        return False
    ref_end = sum(length for operation, length in cigar if operation != "I")
    suffix = 0
    for ref_base, alt_base in zip(reversed(ref_bases[:ref_end]), reversed(alt_bases)):
        if ref_base != alt_base or suffix == cigar[-1][1]:
            break
        suffix += 1
    if suffix == 0:
        return False
    alt_index = max(len(alt_bases) - suffix - 1, 0)
    ref_index = ref_end - suffix
    if cigar[0][0] == "D" and cigar[0][1] + suffix == ref_end:
        ref_index += 1
    return 0 < ref_index < len(reference) and add_bridge(graph, alternate[alt_index], reference[ref_index])


def reverse_path_bases(graph: "ThreadingGraph", path: list[int]) -> bytes:
    return b"".join(graph.vertices[node][-1:] if graph.incoming[node] else graph.vertices[node][::-1] for node in path)


def extend_head(graph: "ThreadingGraph", alternate: list[int], prefix: bytes) -> None:
    tip = alternate.pop()
    successor, support = next(iter(graph.outgoing[tip].items()))
    graph.remove_edge(tip, successor)
    sequence = prefix + graph.vertices[tip]
    for offset in range(len(prefix), 0, -1):
        vertex = graph.new_vertex(sequence[offset:offset + graph.kmer_size], index_kmer=False)
        edge = graph.add_edge(vertex, successor, "", False)
        edge.weight = support.weight
        edge.counts = support.counts.copy()
        alternate.append(vertex)
        successor = vertex


def recover_head(
    graph: "ThreadingGraph", tip: int, sink: int, minimum_support: int, minimum_length: int,
) -> bool:
    alternate = []
    anchor = tip
    while anchor > sink and len(graph.outgoing[anchor]) == 1:
        successor, edge = next(iter(graph.outgoing[anchor].items()))
        if max(edge.counts.values()) < minimum_support:
            alternate.clear()
        else:
            alternate.append(anchor)
        anchor = successor
    if anchor >= sink or len(alternate) < minimum_length:
        return False
    alternate.append(anchor)
    alternate.reverse()

    reference = [anchor]
    while incoming := graph.incoming[reference[-1]]:
        predecessor = next((node for node in incoming if node <= sink), None)
        if predecessor is None:
            break
        reference.append(predecessor)
    ref_bases = reverse_path_bases(graph, reference)
    alt_bases = reverse_path_bases(graph, alternate)
    cigar = branch_alignment(ref_bases, alt_bases)
    if not 1 <= len(cigar) <= 3 or cigar[0][0] != "M":
        return False
    matches = cigar[0][1]
    differences = [index for index in range(matches) if ref_bases[index] != alt_bases[index]]
    if not differences or len(differences) > max(1, matches // graph.kmer_size):
        return False
    offset = differences[-1]
    if not 0 < offset < len(reference) - 1:
        return False
    source = reference[offset + 1]
    if offset >= len(alternate):
        extension = offset - len(alternate) + 2
        ref_shift = sum(length if operation == "D" else -length for operation, length in cigar if operation != "M")
        ref_index = len(alternate) - 1 + ref_shift + extension
        successor = alternate[-2]
        if (not 0 <= ref_index < len(reference) or extension > graph.kmer_size
                or source in graph.connected(successor, graph.outgoing)):
            return False
        extend_head(graph, alternate, graph.vertices[reference[ref_index]][:extension])
    return add_bridge(graph, source, alternate[offset])


def recover_dangling_branches(graph: "ThreadingGraph", sink: int, minimum_support: int) -> int:
    recovered = sum(
        recover_tail(graph, vertex, minimum_support)
        for vertex in range(len(graph.vertices)) if vertex != sink and graph.incoming[vertex] and not graph.outgoing[vertex]
    )
    heads = [vertex for vertex in range(1, len(graph.vertices)) if not graph.incoming[vertex] and graph.outgoing[vertex]]
    return recovered + sum(
        recover_head(graph, vertex, sink, minimum_support, _MIN_BRANCH_EDGES)
        for vertex in heads if not graph.incoming[vertex]
    )
