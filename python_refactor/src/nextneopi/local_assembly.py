"""Assemble reference-anchored candidate DNA sequences for one genomic interval."""

import argparse
import re
from collections import defaultdict, deque
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass, field
from functools import lru_cache
from graphlib import CycleError, TopologicalSorter
from heapq import heappop, heappush
from itertools import groupby
from operator import itemgetter
from math import exp, floor, inf, isfinite, lgamma, log, log10
from pathlib import Path

import pysam
from scipy.special import digamma

from .dangling_branches import recover_dangling_branches
from .haplotype_alignment import format_cigar, haplotype_cigar
from .pair_hmm import ReadLikelihoodInput, read_likelihoods
from .task_graph import write_status


_BASES = b"ACGT"
_LOG_ODDS = log(10)
_SEED_LOG_ODDS = 4 * _LOG_ODDS
_DESCENDING_CODES = bytes(range(255, -1, -1))


@dataclass(frozen=True)
class ReadFeatures:
    mapping_quality: int
    template_length: int
    reverse: bool
    orientation: int | None
    alignment_start: int
    mate_start: int
    positions: tuple[int | None, ...] | range
    alignment_qualities: bytes
    flags: int = 0
    mate_reference_id: int = -1
    leading_hard_clips: int = 0
    trailing_hard_clips: int = 0
    deletion_offsets: tuple[tuple[int, int, int], ...] = ()

    def reference_offset(self, position: int) -> tuple[int, bool] | None:
        """Find the query offset at a reference base, including the first offset after a deletion."""
        for start, stop, offset in self.deletion_offsets:
            if start <= position < stop:
                return offset, False
        if isinstance(self.positions, range):
            return (self.positions.index(position), True) if position in self.positions else None
        previous = None
        for offset, mapped in enumerate(self.positions):
            if mapped is None:
                continue
            if mapped == position:
                return offset, True
            if mapped > position:
                return (offset, False) if previous is not None else None
            previous = mapped
        return None

    def distance_from_end(self, offset: int) -> int:
        return min(self.leading_hard_clips + offset, len(self.positions) - offset - 1 + self.trailing_hard_clips)


@dataclass(frozen=True)
class AssemblyRead:
    bases: bytes
    qualities: bytes
    sample: str
    name: str | None = None
    start: int | None = None
    stop: int | None = None
    features: ReadFeatures | None = None
    indel_qualities: tuple[bytes, bytes] | None = None


@dataclass(frozen=True)
class Candidate:
    bases: str
    reference: bool
    graph_score: float | None
    cigar: str


@dataclass(frozen=True)
class AssemblyResult:
    candidates: tuple[Candidate, ...]
    kmer_size: int | None
    dangling_branches: int
    rejected_graphs: tuple[tuple[int, str], ...]
    recovered_branches: int


@dataclass(slots=True)
class Edge:
    reference: bool
    counts: dict[str, int] = field(default_factory=dict)
    weight: int = 0
    pending: int = 0

    def add_observation(self, sample: str) -> None:
        self.counts[sample] = self.counts.get(sample, 0) + 1
        self.weight += 1


class ThreadingGraph:
    def __init__(self, kmer_size: int, repeated: set[bytes]):
        self.kmer_size = kmer_size
        self.repeated = repeated
        self.vertices: list[bytes] = []
        self.unique: dict[bytes, int] = {}
        self.outgoing: list[dict[int, Edge]] = []
        self.incoming: list[dict[int, Edge]] = []
        self._first_extension: list[dict[int, int]] = []

    def new_vertex(self, bases: bytes, *, index_kmer: bool = True) -> int:
        vertex = len(self.vertices)
        self.vertices.append(bases)
        self.outgoing.append({})
        self.incoming.append({})
        self._first_extension.append({})
        if index_kmer and bases not in self.repeated:
            self.unique.setdefault(bases, vertex)
        return vertex

    def add_edge(self, source: int, target: int, sample: str, reference: bool) -> Edge:
        edge = Edge(reference)
        edge.add_observation(sample)
        self.outgoing[source][target] = self.incoming[target][source] = edge
        self._first_extension[source].setdefault(self.vertices[target][-1], target)
        return edge

    def remove_edge(self, source: int, target: int) -> None:
        del self.outgoing[source][target]
        del self.incoming[target][source]
        suffix = self.vertices[target][-1]
        extensions = self._first_extension[source]
        if extensions[suffix] == target:
            del extensions[suffix]
            for other in self.outgoing[source]:
                if self.vertices[other][-1] == suffix:
                    extensions[suffix] = other
                    break

    def _thread(self, sequence: bytes, *, reference: bool, template: bytes | None = None,
                spans: list[int] | None = None) -> None:
        size = self.kmer_size
        limit = len(sequence) - size
        first = 0 if reference else next(
            (start for start in range(limit) if sequence[start:start + size] not in self.repeated), None,
        )
        if first is None:
            return
        bases = sequence[first:first + size]
        source = self.unique.get(bases)
        if source is None:
            source = self.new_vertex(bases)
        incoming, outgoing = self.incoming, self.outgoing
        vertices, extensions, unique = self.vertices, self._first_extension, self.unique
        previous = source
        for base in reversed(bases[:-1]):
            if len(incoming[previous]) != 1:
                break
            predecessor, edge = next(iter(incoming[previous].items()))
            if vertices[predecessor][-1] != base:
                break
            edge.pending += 1
            previous = predecessor

        # Reference vertices follow the sequence in order. Its outgoing
        # base transitions already exist throughout read threading.
        if spans is not None and template is not None and template.startswith(sequence[first:], source):
            spans[source] += 1
            spans[source + limit - first] -= 1
            return

        previous = source
        for start in range(first + 1, limit + 1):
            stop = start + size
            target = extensions[previous].get(sequence[stop - 1])
            if target is None:
                kmer = sequence[start:stop]
                target = unique.get(kmer)
                if target is None or target == 0:
                    target = self.new_vertex(kmer)
                edge = Edge(reference)
                outgoing[previous][target] = incoming[target][previous] = edge
                extensions[previous].setdefault(vertices[target][-1], target)
                edge.pending += 1
            else:
                outgoing[previous][target].pending += 1
            previous = target

    def _flush(self, sample: str) -> None:
        for outgoing in self.outgoing:
            for edge in outgoing.values():
                if edge.pending:
                    edge.counts[sample] = edge.counts.get(sample, 0) + edge.pending
                    edge.weight += edge.pending
                    edge.pending = 0

    def thread(self, sequence: bytes, sample: str, *, reference: bool) -> None:
        self._thread(sequence, reference=reference)
        self._flush(sample)

    def thread_segments(self, segments, reference: bytes | None = None) -> None:
        for sample, group in groupby(segments, key=itemgetter(0)):
            spans = [0] * (len(reference) - self.kmer_size + 1) if reference is not None else None
            for _, sequence in group:
                self._thread(sequence, reference=False, template=reference, spans=spans)
            if spans is not None:
                coverage = 0
                for vertex, delta in enumerate(spans[:-1]):
                    coverage += delta
                    if coverage:
                        self.outgoing[vertex][vertex + 1].pending += coverage
            self._flush(sample)

    def chains(self) -> Iterator[tuple[int, ...]]:
        """Yield paths between sources, forks, merges and sinks."""
        queue = deque(vertex for vertex, edges in enumerate(self.incoming) if not edges)
        visited = set(queue)
        while queue:
            anchor = queue.popleft()
            for next_vertex in self.outgoing[anchor]:
                chain = [anchor, next_vertex]
                while (chain[-1] != anchor and len(self.outgoing[chain[-1]]) == 1
                       and len(self.incoming[chain[-1]]) == 1):
                    chain.append(next(iter(self.outgoing[chain[-1]])))
                yield tuple(chain)
                if chain[-1] not in visited:
                    queue.append(chain[-1])
                    visited.add(chain[-1])

    def prune(self, minimum_support: int | None) -> None:
        chains = {chain: [self.outgoing[left][right] for left, right in zip(chain, chain[1:])]
                  for chain in self.chains()}
        if not chains:
            return
        if minimum_support is None:
            rejected = likely_errors(self, chains, 0.001)
            error_count = sum(chains[chain][-1].weight for chain in rejected)
            total = sum(edge.weight for edges in chains.values() for edge in edges)
            rejected = likely_errors(self, chains, error_count / total)
        else:
            rejected = {chain for chain, edges in chains.items()
                        if max(count for edge in edges for count in edge.counts.values()) < minimum_support}
        for chain in rejected:
            if any(edge.reference for edge in chains[chain]):
                continue
            for source, target in zip(chain, chain[1:]):
                self.remove_edge(source, target)

    def connected(self, start: int, adjacency: list[dict[int, Edge]]) -> set[int]:
        found = {start}
        queue = [start]
        for vertex in queue:
            for target in adjacency[vertex]:
                if target not in found:
                    found.add(target)
                    queue.append(target)
        return found

    def paths(self, sink: int, allowed: set[int], limit: int, *,
              reverse_ties: bool = False) -> Iterator[tuple[bytes, float]]:
        """Rank source-to-sink paths using the edge support at each branching vertex."""
        def tie_order(bases):
            return bases.translate(_DESCENDING_CODES) + b"\xff" if reverse_ties else bases

        start = self.vertices[0]
        queue = [(0.0, tie_order(start), start, 0)]
        visits: dict[int, int] = defaultdict(int)
        emitted = set()
        while queue and len(emitted) < limit:
            penalty, _, bases, source = heappop(queue)
            if source == sink:
                if bases not in emitted:
                    emitted.add(bases)
                    yield bases, -penalty
                continue
            if visits[source] >= limit:
                continue
            visits[source] += 1
            edges = [(target, edge.weight) for target, edge in self.outgoing[source].items() if target in allowed]
            total = sum(weight for _, weight in edges)
            for target, weight in edges:
                sequence = bases + self.vertices[target][-1:]
                score = penalty + (log10(total) - log10(weight))
                heappush(queue, (score, tie_order(sequence), sequence, target))


@lru_cache(maxsize=256)
def _quality_run(minimum_quality: int) -> re.Pattern[bytes]:
    return re.compile(rb"[\x%02x-\xff]+" % minimum_quality)


_BASE_RUN = re.compile(rb"[ACGT]+")


def _quality_segments(bases: bytes, qualities: bytes, minimum_quality: int) -> Iterator[tuple[int, int]]:
    if len(bases) != len(qualities):
        raise ValueError("Read bases and qualities must have the same length")
    if minimum_quality > 255:
        return
    for quality_run in _quality_run(max(0, minimum_quality)).finditer(qualities):
        for base_run in _BASE_RUN.finditer(bases, quality_run.start(), quality_run.end()):
            yield base_run.span()


def quality_segments(read: AssemblyRead, minimum_quality: int) -> Iterator[bytes]:
    bases = read.bases.upper()
    for first, last in _quality_segments(bases, read.qualities, minimum_quality):
        yield bases[first:last]


def find_repeated(sequence: bytes, size: int) -> set[bytes]:
    seen, repeated = set(), set()
    for index in range(len(sequence) - size + 1):
        kmer = sequence[index:index + size]
        if kmer in seen:
            repeated.add(kmer)
        seen.add(kmer)
    return repeated


@lru_cache(maxsize=8_192)
def branch_log_odds(other: int, support: int, quality: int) -> float:
    # Flat allele-fraction prior, with the Phred-rounded probability of error.
    error = 10 ** (-quality / 10)
    support_given_error = error * exp(digamma(other + 1) - digamma(support + 1))
    probability = (1 - error) / (1 - error + support_given_error)
    product = probability * (1 - probability)
    entropy = product * (11 + 33 * product) / (2 + 20 * product)
    beta_term = lgamma(support + 1) + lgamma(other + 1) - lgamma(other + support + 2)
    return beta_term + support * (probability * log((1 - error) / error) + entropy)


def likely_errors(
    graph: ThreadingGraph, chains: dict[tuple[int, ...], list[Edge]], error_rate: float,
) -> set[tuple[int, ...]]:
    quality = 93 if error_rate == 0 else max(1, min(93, floor(-10 * log10(error_rate) + 0.5)))
    seed_counts: dict[int, int] = defaultdict(int)
    incident: dict[int, list[tuple[float, tuple[int, ...]]]] = defaultdict(list)
    for chain, edges in chains.items():
        left, right = chain[0], chain[-1]
        supports = (edges[0].weight, edges[-1].weight)
        left_total = sum(edge.weight for edge in graph.outgoing[left].values())
        right_total = sum(edge.weight for edge in graph.incoming[right].values())
        lod_left = branch_log_odds(left_total - supports[0], supports[0], quality) if graph.incoming[left] else 0.0
        lod_right = branch_log_odds(right_total - supports[1], supports[1], quality) if graph.outgoing[right] else 0.0
        if min(lod_left, lod_right) >= _SEED_LOG_ODDS:
            seed_counts[left] += 1
            seed_counts[right] += 1
        for vertex, score in ((left, lod_left), (right, lod_right)):
            if score >= _LOG_ODDS or edges[0].reference:
                incident[vertex].append((score, chain))

    def weight_key(chain: tuple[int, ...]):
        return max(edge.weight for edge in chains[chain]), len(chain), graph.vertices[chain[0]]

    queue = []

    def push(chain: tuple[int, ...], score: float) -> None:
        bases = graph.vertices[chain[0]] + b"".join(graph.vertices[node][-1:] for node in chain[1:])
        heappush(queue, (-score, bases[:graph.kmer_size], bases, chain))

    strongest = max(chains, key=weight_key)
    push(strongest, inf)
    queued_vertices = set()

    def enqueue(vertex: int) -> None:
        if vertex in queued_vertices:
            return
        queued_vertices.add(vertex)
        for score, chain in incident[vertex]:
            push(chain, score)

    for vertex, count in seed_counts.items():
        if count > 2:
            enqueue(vertex)
    kept, seen_starts = set(), set()
    branch_count = 0
    while queue and branch_count <= 100:
        _, _, _, chain = heappop(queue)
        if chain in kept:
            continue
        kept.add(chain)
        if chain[0] in seen_starts:
            branch_count += 1
        seen_starts.add(chain[0])
        if branch_count <= 100:
            enqueue(chain[0])
            enqueue(chain[-1])
    return chains.keys() - kept


def assemble(
    reference: bytes, reads: Iterable[AssemblyRead], *, kmer_sizes: tuple[int, ...] = (10, 25),
    minimum_quality: int = 10, max_candidates: int = 128, minimum_support: int | None = None,
    expand_kmers: bool = True, allow_repeated_reference: bool = False, combine_graphs: bool = False,
    reverse_path_ties: bool = False, germline_graph: bool = False,
) -> AssemblyResult:
    """Assemble candidates in an already selected and padded interval."""
    reference = reference.upper()
    if not reference or any(base not in b"ACGTN" for base in reference):
        raise ValueError("Reference must contain A, C, G, T or N")
    if (not kmer_sizes or min(kmer_sizes) < 2 or max_candidates < 1 or not 0 <= minimum_quality <= 93
            or (minimum_support is not None and minimum_support < 0)):
        raise ValueError("Invalid k-mer size, base quality, path limit or chain support")
    reads_by_sample: dict[str, list[bytes]] = defaultdict(list)
    repeat_sources = set()
    for read in reads:
        bases = read.bases.upper()
        for first, last in _quality_segments(bases, read.qualities, minimum_quality):
            segment = bases[first:last]
            reads_by_sample[read.sample].append(segment)
            # ReadThreadingGraph counts repeated k-mers from the read origin to the
            # quality segment's end, while the actual thread starts at the segment.
            if germline_graph:
                repeat_sources.add((len(segment), bases[:last]))
    sizes = sorted(set(kmer_sizes))
    requested_max = sizes[-1]
    if expand_kmers:
        largest = sizes[-1]
        sizes.extend(largest + 10 * step for step in range(1, 7))
    sizes = [size for size in sizes if size <= len(reference)]
    ref_candidate = Candidate(reference.decode("ascii"), True, None, f"{len(reference)}M")
    selected = {}
    candidate_cigars = {}
    first_size = None
    total_dangling = total_recovered = 0
    rejected = []
    for size in sizes:
        if first_size is not None and size > requested_max:
            break
        repeated_reference = find_repeated(reference, size)
        final_attempt = size == sizes[-1]
        if repeated_reference and not (allow_repeated_reference or final_attempt):
            rejected.append((size, "repeated reference k-mers"))
            continue
        segments = [(sample, segment) for sample, sequences in reads_by_sample.items()
                    for segment in sequences if len(segment) > size]
        repeated = set(repeated_reference)
        sequences_to_check = (sequence for length, sequence in repeat_sources if length >= size) if germline_graph else (
            segment for _, segment in segments
        )
        for segment in sequences_to_check:
            repeated.update(find_repeated(segment, size))
        graph = ThreadingGraph(size, repeated)
        graph.thread(reference, "", reference=True)
        sink = len(graph.vertices) - 1
        graph.thread_segments(segments, reference)
        graph.prune(minimum_support)
        try:
            TopologicalSorter(dict(enumerate(graph.incoming))).prepare()
        except CycleError:
            rejected.append((size, "cycle after pruning"))
            continue
        if not final_attempt and expand_kmers and len(repeated) * 4 > len(graph.unique):
            rejected.append((size, "low graph complexity"))
            continue

        recovered = recover_dangling_branches(graph, sink, minimum_support or 0)
        forward = graph.connected(0, graph.outgoing)
        backward = graph.connected(sink, graph.incoming)
        span = forward & backward
        dangling = sum(
            not graph.outgoing[vertex] for vertex in forward - span
        ) + sum(not graph.incoming[vertex] for vertex in backward - span)
        candidates_by_bases = {}
        if germline_graph and any(sum(target in span for target in graph.outgoing[node]) > 1 for node in span):
            from .germline_seqgraph import SequenceGraph

            sequence_graph = SequenceGraph(graph, span)
            sequence_graph.simplify()
            paths = sequence_graph.ranked_paths(max_candidates)
        else:
            paths = graph.paths(sink, span, max_candidates, reverse_ties=reverse_path_ties)
        for path, score in paths:
            if path not in candidate_cigars:
                candidate_cigars[path] = format_cigar(haplotype_cigar(reference, path))
            cigar = candidate_cigars[path]
            if cigar:
                candidates_by_bases[path] = Candidate(path.decode("ascii"), path == reference, score, cigar)
        ref_candidate = candidates_by_bases.pop(reference, ref_candidate)
        if not combine_graphs:
            return AssemblyResult((ref_candidate, *candidates_by_bases.values()), size, dangling, tuple(rejected), recovered)
        if first_size is None:
            first_size = size
        total_dangling += dangling
        total_recovered += recovered
        for bases, candidate in candidates_by_bases.items():
            selected.setdefault(bases, candidate)
    return AssemblyResult((ref_candidate, *selected.values()), first_size, total_dangling, tuple(rejected), total_recovered)


def region_reads(bams: list[Path], contig: str, start: int, end: int, *,
                 required_samples: frozenset[str] = frozenset()) -> Iterator[AssemblyRead]:
    """Clip aligned reads to an explicit interval, retaining internal insertions."""
    samples = set()
    for bam in bams:
        with pysam.AlignmentFile(bam, "rb") as source:
            groups = {row["ID"]: row.get("SM", bam.stem) for row in source.header.to_dict().get("RG", ())}
            samples.update(groups.values())
            samples.add(bam.stem)
            for read in source.fetch(contig, start, end):
                if (read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail
                        or read.mapping_quality in (0, 255) or not read.query_sequence or read.query_qualities is None):
                    continue
                positions = read.get_reference_positions(full_length=True)
                kept = [index for index, position in enumerate(positions) if position is not None and start <= position < end]
                if kept:
                    left, right = kept[0], kept[-1] + 1
                    sample = groups.get(read.get_tag("RG"), bam.stem) if read.has_tag("RG") else bam.stem
                    yield AssemblyRead(read.query_sequence[left:right].encode("ascii"), bytes(read.query_qualities[left:right]),
                                       sample, read.query_name, positions[left], positions[right - 1] + 1)
    if unknown := required_samples - samples:
        raise ValueError(f"Samples missing from the input BAMs: {', '.join(sorted(unknown))}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True, help="Indexed FASTA")
    parser.add_argument("--bam", type=Path, nargs="+", required=True, help="One or more indexed BAMs")
    parser.add_argument("--region", required=True, help="Padded interval, contig:start-end, one-based inclusive")
    parser.add_argument("--kmer-sizes", type=int, nargs="+", default=[10, 25])
    parser.add_argument("--minimum-support", type=int, help="Fixed chain threshold in place of adaptive pruning")
    parser.add_argument("--likelihoods", action="store_true", help="Also score the clipped reads against every candidate")
    parser.add_argument("--somatic-tumor", help="Score local events using this BAM read-group sample as tumor")
    parser.add_argument("--somatic-normal", help="Optional BAM read-group sample for the paired normal model")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--somatic-vcf", type=Path, help="Also write unfiltered calls as VCF or indexed VCF.gz")
    parser.add_argument("--germline-resource", type=Path, help="Indexed population AF VCF for somatic annotations")
    parser.add_argument("--panel-of-normals", type=Path, help="Indexed panel VCF for somatic annotations")
    args = parser.parse_args()
    if (args.somatic_normal or args.somatic_vcf) and not args.somatic_tumor:
        parser.error("--somatic-normal and --somatic-vcf require --somatic-tumor")
    if (args.germline_resource or args.panel_of_normals) and not args.somatic_vcf:
        parser.error("Somatic annotation resources require --somatic-vcf")
    if args.somatic_vcf is not None and args.somatic_vcf.resolve() == args.output.resolve():
        parser.error("The JSON and somatic VCF outputs need distinct paths")
    contig, _, coordinates = args.region.rpartition(":")
    try:
        first, last = map(int, coordinates.split("-"))
        with pysam.FastaFile(args.reference) as fasta:
            contig_length = fasta.get_reference_length(contig)
            if not 1 <= first <= last <= contig_length:
                raise ValueError("Region is outside the reference")
            reference = fasta.fetch(contig, first - 1, last).encode("ascii")
        roles = frozenset(role for role in (args.somatic_tumor, args.somatic_normal) if role is not None)
        reads = region_reads(args.bam, contig, first - 1, last, required_samples=roles)
        if args.likelihoods or args.somatic_tumor:
            reads = tuple(reads)
        result = assemble(reference, reads,
                          kmer_sizes=tuple(args.kmer_sizes), minimum_support=args.minimum_support)
        payload = {"region": args.region, **asdict(result)}
        if args.likelihoods or args.somatic_tumor:
            haplotypes = tuple(candidate.bases.encode("ascii") for candidate in result.candidates)
            likelihoods = [read_likelihoods(ReadLikelihoodInput(read.bases, read.qualities), haplotypes)
                           for read in reads]
        if args.likelihoods:
            payload["read_likelihoods"] = [
                {"sample": read.sample, "log10": [score if isfinite(score) else None for score in scores]}
                for read, scores in zip(reads, likelihoods, strict=True)
            ]
        if args.somatic_tumor:
            from .somatic_region import score_region

            evidence_by_locus = score_region(reference.decode("ascii"), result.candidates, reads, likelihoods,
                                             first - 1, args.somatic_tumor, args.somatic_normal)
            payload["somatic_evidence"] = [
                {"position": locus.position + 1, "alleles": locus.alleles, "haplotypes": locus.haplotypes,
                 **{key: tuple(value if isfinite(value) else str(value) for value in values)
                    if values is not None and key.endswith("_lod") else values
                    for key, values in asdict(evidence).items()}}
                for locus, evidence in evidence_by_locus
            ]
            if args.somatic_vcf is not None:
                from .somatic_vcf import write_somatic_vcf

                write_somatic_vcf(args.somatic_vcf, contig, contig_length, evidence_by_locus,
                                  args.somatic_tumor, args.somatic_normal, germline=args.germline_resource,
                                  panel=args.panel_of_normals)
    except (KeyError, OSError, ValueError) as error:
        parser.error(str(error))
    write_status(args.output, payload)


if __name__ == "__main__":
    main()
