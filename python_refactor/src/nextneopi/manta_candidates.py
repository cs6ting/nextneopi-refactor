"""Rescan finalized Manta graph edges for breakpoint hypotheses and fragment support."""

from collections import Counter
from dataclasses import dataclass, field, replace
from itertools import combinations
from math import inf

import pysam
from scipy.special import betainc

from .manta_depth import GRAPH_DEPTH_FACTOR, local_depth_buffer, local_depth_reads
from .manta_graph import CandidateEdge
from .manta_graph_scan import FragmentRanges
from .manta_read_evidence import Breakend, GraphObservation, classify_pair, pair_observation, single_read_observations


_AMBIGUOUS = str.maketrans(dict.fromkeys("MRWSYKVHDBX", "N"))
_PAIR_TYPES = frozenset({"pair", "local_pair"})


@dataclass(frozen=True)
class NoiseRates:
    assembly: float
    spanning: float

    @classmethod
    def from_counts(cls, total: int, assembly: int, anomalous: int, split: int, both: int):
        return cls((assembly + 10.) / (total + 1000.), (anomalous + split - both + 10.) / (total + 1000.))


@dataclass
class _ObservedRead:
    read: pysam.AlignedSegment
    read_index: int | None
    observations: tuple[GraphObservation, ...]


@dataclass
class _Fragment:
    reads: dict[bool, _ObservedRead] = field(default_factory=dict)
    supplementary: dict[bool, list[_ObservedRead]] = field(default_factory=dict)

    def anchored(self):
        return any(read.read_index is not None for read in self.reads.values())


@dataclass
class _Evidence:
    count: Counter = field(default_factory=Counter)
    normal: list[int] = field(default_factory=list)
    tumor: list[int] = field(default_factory=list)

    def record(self, source, sample, index):
        self.count[source] += 1
        self.index(sample, index)

    def index(self, sample, index):
        if index is not None:
            (self.normal if sample == 0 else self.tumor).append(index)

    def extend_signal(self, other):
        self.normal.extend(other.normal)
        self.tumor.extend(other.tumor)


@dataclass(frozen=True)
class SpanningFragment:
    source: str
    read1: pysam.AlignedSegment | None
    read2: pysam.AlignedSegment | None
    observation_order: int


@dataclass
class EdgeCandidate:
    identifier: int
    first: Breakend
    second: Breakend | None
    sources: tuple[_Evidence, _Evidence] = field(default_factory=lambda: (_Evidence(), _Evidence()))
    spanning_low_signal: bool = False
    fragments: dict[tuple[int, str], SpanningFragment] = field(default_factory=dict)

    @property
    def spanning_count(self) -> int:
        return sum(self.sources[0].count[kind] for kind in ("pair", "split_align", "cigar"))


def _overlaps(left, right):
    return left.contig == right.contig and left.start < right.stop and right.start < left.stop


def _merge(left, right):
    return replace(left, start=min(left.start, right.start), stop=max(left.stop, right.stop))


def _same_breakend(left, right):
    if left is None or right is None:
        return left is right
    return left.direction == right.direction and _overlaps(left, right)


def _orientation(first, second, other_first, other_second):
    if _same_breakend(first, other_first) and _same_breakend(second, other_second):
        return (0, 1)
    if _same_breakend(first, other_second) and _same_breakend(second, other_first):
        return (1, 0)
    return None


def _pair(read, lengths, ranges, minimum, mate=None):
    if ranges is None:
        return None
    return pair_observation(read, lengths, proper_pair_maximum=ranges.proper_pair[1],
                            breakpoint_maxima=ranges.breakpoint_maxima, minimum_size=minimum, mate=mate)


def _matches_edge(observation, first, second, *, preliminary):
    left, right = observation.local, observation.remote
    if right is None:
        return _overlaps(left, first) and _overlaps(left, second)
    if preliminary:
        if _overlaps(left, right):
            combined = _merge(left, right)
            return _overlaps(combined, first) and _overlaps(combined, second)
        return _overlaps(left, first) and _overlaps(right, second)
    return (_overlaps(left, first) and _overlaps(right, second)
            or _overlaps(left, second) and _overlaps(right, first))


def _scan_edge(sources, reference, edge, lengths, ranges, minimum_size, minimum_mapq, tier2_mapq, chromosome_depth=None):
    groups = ({}, {})
    primary = [0, 0]
    nodes = ((edge.first, edge.second),) if edge.first_id == edge.second_id else (
        (edge.first, edge.second), (edge.second, edge.first))
    for first, second in nodes:
        start, stop = min(first.start, first.evidence[0]), max(first.stop, first.evidence[1])
        start = max(0, start)
        offset = max(0, start - 100)
        seq = reference.fetch(first.contig, offset, min(lengths[first.contig], stop + 100)).upper().translate(_AMBIGUOUS)
        if chromosome_depth is not None:
            cutoff = GRAPH_DEPTH_FACTOR * chromosome_depth.get(first.contig, 0.)
            depth = local_depth_buffer(start, stop)
        for sample, (source, statistics, group) in enumerate(zip(sources, ranges, groups, strict=True)):
            reads = (source.fetch(first.contig, start, stop) if chromosome_depth is None else
                     local_depth_reads(source, first.contig, start, stop, depth, normal=sample == 0, cutoff=cutoff))
            for read in reads:
                split = read.has_tag("SA") and isinstance(read.get_tag("SA"), str)
                if read.flag & 0x604 or (read.flag & 0x900 and not split):
                    continue
                submapped = read.mapping_quality < minimum_mapq
                if read.mapping_quality < tier2_mapq or (sample == 1 and submapped):
                    continue
                primary[sample] += not submapped
                observations = tuple(single_read_observations(
                    read, lengths, seq, offset, minimum_mapq=minimum_mapq, minimum_size=minimum_size))
                if not any(_matches_edge(obs, first, second, preliminary=True) for obs in observations):
                    # Any screening evidence makes the read eligible for pair
                    # projection. Its CIGAR-adjusted fragment can be anomalous
                    # even when the BAM template length was within the screen.
                    if not (observations or split or (statistics is not None and
                            classify_pair(read, statistics.proper_pair).supports_graph)
                            or any(op in (1, 2) and size >= minimum_size for op, size in read.cigartuples or ())):
                        continue
                    pair = _pair(read, lengths, statistics, minimum_size)
                    if pair is None or not _matches_edge(pair, first, second, preliminary=True):
                        continue
                if len(group) >= 4000 and read.query_name not in group:
                    continue
                fragment = group.setdefault(read.query_name, _Fragment())
                entry = _ObservedRead(read, None if submapped else primary[sample], observations)
                if read.flag & 0x900:
                    fragment.supplementary.setdefault(read.is_read2, []).append(entry)
                else:
                    fragment.reads.setdefault(read.is_read2, entry)
    return groups


def _compatible_pair(first, second):
    return (first.reference_id == second.next_reference_id and first.next_reference_id == second.reference_id
            and first.reference_start == second.next_reference_start and first.next_reference_start == second.reference_start
            and first.is_reverse == second.mate_is_reverse and first.mate_is_reverse == second.is_reverse)


def _close_indel(left, right):
    if right is None or left.contig != right.contig or left.direction == right.direction:
        return False
    upstream, downstream = (left, right) if left.start <= right.start else (right, left)
    return upstream.direction == "right" and upstream.stop + 60 > downstream.start


def _attach(candidates, observation, evidence, sample, edge, anchored, *, pair_reads=None, link=None):
    left, right = observation.local, observation.remote
    if _close_indel(left, right):
        left, right = replace(_merge(left, right), direction="complex"), None
    if not _matches_edge(replace(observation, local=left, remote=right), edge.first, edge.second, preliminary=False):
        return
    for candidate in candidates:
        order = _orientation(left, right, candidate.first, candidate.second)
        if order is not None:
            if anchored:
                first, second = (left, right) if order[0] == 0 else (right, left)
                candidate.first = _merge(candidate.first, first)
                if second is not None:
                    candidate.second = _merge(candidate.second, second)
            break
    else:
        if not anchored:
            return
        candidate = EdgeCandidate(len(candidates), left, right)
        candidates.append(candidate)
        order = (0, 1)

    first_evidence, second_evidence = (candidate.sources[i] for i in order)
    if link is not None and right is not None:
        name, read1, read2, index = link
        candidate.fragments.setdefault((sample, name), SpanningFragment(observation.source, read1, read2, index))
    primary, other = evidence
    first_evidence.count[observation.source] += 1
    if pair_reads is not None:
        first, second = (pair_reads[index] for index in order)
        if first is not None:
            candidate.sources[0].index(sample, first.read_index)
            # Manta records the default index when only the first breakend's read is present.
            candidate.sources[1].index(sample, 0 if second is None else second.read_index)
        if right is not None and observation.source == "pair":
            second_evidence.count["pair"] += 1
    elif observation.source == "cigar":
        candidate.sources[0].index(sample, primary)
        if right is not None:
            second_evidence.count["cigar"] += 1
    else:
        first_evidence.index(sample, primary)
        if right is not None:
            second_evidence.record(observation.source, sample, other)


def _consolidate(candidates):
    result = []
    for current in candidates:
        for older in result:
            order = _orientation(current.first, current.second, older.first, older.second)
            if order is not None:
                first, second = (current.first, current.second) if order[0] == 0 else (current.second, current.first)
                older.first = _merge(older.first, first)
                if second is not None:
                    older.second = _merge(older.second, second)
                for index, source in enumerate(older.sources):
                    source.count.update(current.sources[order[index]].count)
                    # The original FatSVCandidate keeps signal arrays in
                    # discovery order even when breakend counts are reversed.
                    source.extend_signal(current.sources[index])
                for key, fragment in current.fragments.items():
                    previous = older.fragments.get(key)
                    if previous is None or fragment.observation_order < previous.observation_order:
                        older.fragments[key] = fragment
                break
        else:
            current.identifier = len(result)
            result.append(current)
    return result


def _significant(indices, noise, alpha):
    if len(indices) < 2:
        return False
    positions = sorted(indices)
    window = min(4, len(positions) - 1)
    depth = min(hi - lo for lo, hi in zip(positions, positions[window:]))
    successes = min(window, depth)
    return successes > 0 and betainc(successes, depth - successes + 1, noise) <= alpha


def _passes(candidate, noise):
    left, right = candidate.sources
    if all(sum(ev.count.values()) == ev.count["local_pair"] for ev in candidate.sources):
        return False
    if candidate.second is None:
        if not any(count >= 2 and kind not in _PAIR_TYPES for kind, count in left.count.items()):
            return False
        return (_significant(left.normal, noise[0].assembly, .005)
                or _significant(left.tumor, noise[1].assembly, .005))
    candidate.spanning_low_signal = not any(
        _significant(indices, noise[sample].spanning, .03)
        for ev in (left, right) for sample, indices in enumerate((ev.normal, ev.tumor)))
    return True


def rescan_candidate_edge(sources, reference, edge: CandidateEdge, ranges: tuple[FragmentRanges | None, FragmentRanges | None],
                          noise: tuple[NoiseRates, NoiseRates], *, minimum_size: int = 8,
                          minimum_mapq: int = 15, tier2_mapq: int = 5,
                          collect_fragments: bool = False, chromosome_depth=None) -> tuple[EdgeCandidate, ...]:
    """Nominate and screen low-resolution SV candidates for a graph edge."""
    lengths = dict(zip(reference.references, reference.lengths, strict=True))
    groups = _scan_edge(sources, reference, edge, lengths, ranges, minimum_size, minimum_mapq, tier2_mapq, chromosome_depth)
    candidates = []
    for sample, group, anchored in ((0, groups[0], True), (1, groups[1], True), (0, groups[0], False)):
        for name, fragment in group.items():
            observations = [record for _, record in sorted(fragment.reads.items())]
            if not observations or fragment.anchored() != anchored:
                continue
            if len(observations) == 2 and not _compatible_pair(*(entry.read for entry in observations)):
                continue
            mates = fragment.reads.get(False), fragment.reads.get(True)
            link = None
            if collect_fragments:
                read1, read2 = (entry.read if entry is not None else None for entry in mates)
                link = name, read1, read2
            index = 0
            for entry in observations:
                for obs in entry.observations:
                    supplements = fragment.supplementary.get(entry.read.is_read2, ())
                    other = supplements[0].read_index if len(supplements) == 1 and obs.source == "split_align" else None
                    _attach(candidates, obs, (entry.read_index, other), sample, edge, anchored,
                            link=(*link, index) if link is not None else None)
                    index += 1
            primary, *mate = observations
            pair = _pair(primary.read, lengths, ranges[sample], minimum_size, mate[0].read if mate else None)
            if pair is not None:
                _attach(candidates, pair, (None, None), sample, edge, anchored,
                        pair_reads=mates, link=(*link, index) if link is not None else None)
    return tuple(candidate for candidate in _consolidate(candidates) if _passes(candidate, noise))


def _distance(first, second):
    if first.contig != second.contig:
        return inf
    return abs((first.start + first.stop - 1) // 2 - (second.start + second.stop - 1) // 2)


def _opposing(first, second):
    return first.direction != second.direction and _distance(first, second) < 1000


def _complementary(first, second):
    a, b = first.first, first.second
    c, d = second.first, second.second
    aligned = (_distance(a, c), _distance(b, d))
    crossed = (_distance(a, d), _distance(b, c))
    if _opposing(a, c) and _opposing(b, d):
        return max(aligned) < min(crossed)
    return _opposing(a, d) and _opposing(b, c) and max(crossed) < min(aligned)


def group_junctions(candidates: tuple[EdgeCandidate, ...], minimum_spanning_count: int = 3):
    """Group reciprocal junctions on one graph edge and filter weak spanning events."""
    spanning = tuple(candidate for candidate in candidates if candidate.second is not None)
    eligible = [i for i, c in enumerate(spanning)
                if c.first.direction == c.second.direction or _distance(c.first, c.second) >= 100_000]
    partners = {}
    for i, j in combinations(eligible, 2):
        if _complementary(spanning[i], spanning[j]):
            if i in partners or j in partners:
                partners.clear()
                break
            partners[i], partners[j] = j, i
    for i, candidate in enumerate(spanning):
        partner = partners.get(i, i)
        if partner < i:
            continue
        group = (candidate, spanning[partner]) if partner > i else (candidate,)
        if (any(c.spanning_count >= minimum_spanning_count for c in group)
                and any(not c.spanning_low_signal for c in group)):
            yield group
    yield from ((candidate,) for candidate in candidates if candidate.second is None)
