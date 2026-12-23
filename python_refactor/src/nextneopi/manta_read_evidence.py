"""Read-level input evidence for Manta's structural-variant locus graph."""

from collections import Counter
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from itertools import groupby, takewhile
from functools import lru_cache
import re

import pysam


_ALIGNED = frozenset((0, 7, 8))
_INDEL = frozenset((1, 2))
_REFERENCE = _ALIGNED | {2, 3}
_QUERY = _ALIGNED | {1, 4}
_SAM_CIGAR = re.compile(r"([0-9]+)([MIDNSHP=X])")
_OPERATIONS = {code: index for index, code in enumerate("MIDNSHP=X")}


@dataclass(frozen=True)
class PairEvidence:
    anomalous: bool
    supports_graph: bool


def classify_pair(read: pysam.AlignedSegment, proper_pair: tuple[int, int]) -> PairEvidence:
    """Test inward orientation and the fragment-size bounds used for discovery."""
    if not read.is_paired or read.is_unmapped or read.mate_is_unmapped:
        return PairEvidence(True, False)
    if not _inward_pair(read):
        return PairEvidence(True, True)
    size = abs(read.template_length)
    minimum, maximum = proper_pair
    if size > 3 * maximum // 2:
        return PairEvidence(True, True)
    return PairEvidence(size == 0 or size < minimum, False)


@dataclass(frozen=True)
class CigarBreakpoints:
    left: tuple[int, int]
    right: tuple[int, int]
    insertion_length: int
    deletion_length: int
    complex: bool


def _breakend_interval(position, chromosome_length, width):
    before, after = width // 2, (width + 1) // 2
    return max(0, position - before), min(chromosome_length, position + after)


def cigar_breakpoints(read: pysam.AlignedSegment, chromosome_length: int, *, minimum_size: int = 10,
                      breakend_width: int = 40) -> Iterator[CigarBreakpoints]:
    """Find CIGAR observations with zero-based, half-open breakend intervals."""
    cigar = read.cigartuples or ()
    matches = [index for index, (operation, _) in enumerate(cigar) if operation in _ALIGNED]
    first, last = (matches[0], matches[-1]) if matches else (len(cigar), len(cigar))
    position = read.reference_start
    operations = groupby(enumerate(cigar), key=lambda segment: segment[1][0] in _INDEL)
    for is_indel, run in operations:
        if not is_indel:
            position += sum(size for _, (operation, size) in run if operation in _REFERENCE)
            continue
        segments = list(run)
        start = segments[0][0]
        edge = start < first or start > last
        inserted = sum(size for _, (operation, size) in segments if operation == 1)
        deleted = sum(size for _, (operation, size) in segments if operation == 2)
        if edge and inserted and deleted:
            raise ValueError(f"Mixed insertion and deletion beyond the aligned bases of {read.query_name}")
        if inserted and deleted:
            alleles = ((inserted, deleted),)
        else:
            alleles = ((size, 0) if operation == 1 else (0, size) for _, (operation, size) in segments)
        for insertion, deletion in alleles:
            end = position + deletion
            if max(insertion, deletion) >= minimum_size and (not edge or insertion):
                yield CigarBreakpoints(_breakend_interval(position, chromosome_length, breakend_width),
                                       _breakend_interval(end, chromosome_length, breakend_width),
                                       insertion, deletion, edge)
            position = end


@lru_cache(maxsize=1024)
def _mate_span(cigar):
    return sum(int(width) for width, op in _SAM_CIGAR.findall(cigar) if op in "MDN=X")


def _overlaps_mate(read, read_length):
    if (not read.is_paired or read.mate_is_unmapped or read.reference_id != read.next_reference_id
            or read.is_reverse == read.mate_is_reverse):
        return False
    difference = read.reference_start - read.next_reference_start
    if not read.is_reverse:
        return difference <= read_length and read.reference_end > read.next_reference_start
    if -difference > read_length:
        return False
    mate_cigar = read.get_tag("MC") if read.has_tag("MC") else None
    mate_span = _mate_span(mate_cigar) if mate_cigar is not None else read_length
    return difference <= mate_span


def _edge_before_anchor(cigar, sequence, reference, query, position, step):
    matched = 0
    for op, length in cigar:
        if op in _ALIGNED or op == 4:
            for i in range(length):
                ref_pos = position + i * step
                ref_base = reference[ref_pos] if 0 <= ref_pos < len(reference) else "N"
                read_pos = query + i * step
                base = sequence[read_pos]
                if ref_base == "N" or base == "N" or base == ref_base:
                    matched += 1
                    if matched == 5:
                        offset = read_pos if step == 1 else len(sequence) - 1 - read_pos
                        return offset - 4, ref_pos - 4 if step == 1 else ref_pos + 5
                else:
                    matched = 0
        elif op in _INDEL:
            matched = 0
        if op in _QUERY:
            query += length * step
        if op in _REFERENCE or op == 4:
            position += length * step
    return len(sequence), position


def _semi_aligned_breaks(read, reference, reference_start):
    sequence = read.query_sequence
    cigar = read.cigartuples
    if not sequence or not cigar or _overlaps_mate(read, len(sequence)):
        return (0, 0), (0, 0)
    left = read.reference_start - read.query_alignment_start - reference_start
    right = read.reference_end + len(sequence) - read.query_alignment_end - 1 - reference_start
    leading, first_anchor = _edge_before_anchor(cigar, sequence, reference, 0, left, 1)
    trailing, last_anchor = _edge_before_anchor(reversed(cigar), sequence, reference, len(sequence) - 1, right, -1)
    if leading + trailing >= len(sequence):
        return (0, 0), (0, 0)
    qualities = read.query_qualities
    if qualities is not None:
        if leading and 4 * sum(qual >= 20 for qual in qualities[:leading]) < 3 * leading:
            leading = 0
        if trailing and 4 * sum(qual >= 20 for qual in qualities[-trailing:]) < 3 * trailing:
            trailing = 0
    return (leading, first_anchor + reference_start), (trailing, last_anchor + reference_start)


def semi_aligned_ends(read: pysam.AlignedSegment, reference: str, reference_start: int = 0) -> tuple[int, int]:
    """Find high-quality poorly aligned ends under Manta's DNA discovery settings."""
    leading, trailing = _semi_aligned_breaks(read, reference, reference_start)
    return leading[0], trailing[0]


@dataclass(frozen=True)
class Breakend:
    contig: str
    start: int
    stop: int
    direction: str


@dataclass(frozen=True)
class GraphObservation:
    source: str
    local: Breakend
    remote: Breakend | None
    remote_weight: int
    local_weight: int = 3


def _split_end(contig, position, cigar, chromosome_lengths, breakend_width):
    leading = sum(size for _, size in takewhile(lambda op: op[0] in (4, 5), cigar))
    trailing = sum(size for _, size in takewhile(lambda op: op[0] in (4, 5), reversed(cigar)))
    right_open = leading < trailing
    if right_open:
        position += sum(size for op, size in cigar if op in _REFERENCE)
    start, stop = _breakend_interval(position, chromosome_lengths[contig], breakend_width)
    return Breakend(contig, start, stop, "right" if right_open else "left")


def _sa_breakpoints(read, tag, chromosome_lengths, minimum_mapq, breakend_width):
    parts = tag.removesuffix(";").split(";")
    if len(parts) != 1 or not parts[0]:
        return None
    chromosome, start, strand, cigar, mapq, _ = parts[0].split(",")
    if int(mapq) < minimum_mapq:
        return None
    segments = _SAM_CIGAR.findall(cigar)
    if (chromosome not in chromosome_lengths or strand not in ("+", "-") or not segments
            or "".join(width + op for width, op in segments) != cigar):
        raise ValueError(f"Invalid supplementary alignment for {read.query_name}")
    remote_cigar = tuple((_OPERATIONS[op], int(width)) for width, op in segments)
    local = _split_end(read.reference_name, read.reference_start, read.cigartuples, chromosome_lengths, breakend_width)
    remote = _split_end(chromosome, int(start) - 1, remote_cigar, chromosome_lengths, breakend_width)
    return GraphObservation("split_align", local, remote, 0)


def single_read_observations(read: pysam.AlignedSegment, chromosome_lengths: Mapping[str, int], reference: str,
                             reference_start: int = 0, *, minimum_mapq: int = 15, minimum_size: int = 10,
                             breakend_width: int = 40) -> Iterator[GraphObservation]:
    """Build CIGAR, split and semi-aligned breakends for one eligible read."""
    contig = read.reference_name
    for indel in cigar_breakpoints(read, chromosome_lengths[contig], minimum_size=minimum_size,
                                  breakend_width=breakend_width):
        local = Breakend(contig, *indel.left, "complex" if indel.complex else "right")
        remote = None if indel.complex else Breakend(contig, *indel.right, "left")
        yield GraphObservation("cigar", local, remote, 0 if indel.complex else 3)
    tag = read.get_tag("SA") if read.has_tag("SA") else None
    if isinstance(tag, str):
        if (observation := _sa_breakpoints(read, tag, chromosome_lengths, minimum_mapq, breakend_width)) is not None:
            yield observation
    elif minimum_size <= 100:
        for unstable, position in _semi_aligned_breaks(read, reference, reference_start):
            if unstable >= 8:
                interval = _breakend_interval(position, chromosome_lengths[contig], breakend_width)
                yield GraphObservation("semialign", Breakend(contig, *interval, "complex"), None, 0)


def _inward_pair(read):
    if read.reference_id != read.next_reference_id or read.is_reverse == read.mate_is_reverse:
        return False
    difference = read.reference_start - read.next_reference_start
    return not difference or (difference > 0) == read.is_reverse


def _non_insert_span(cigar, reverse):
    inside = cigar if reverse else reversed(cigar)
    unaligned = sum(size for op, size in takewhile(lambda segment: segment[0] in (1, 4, 5), inside)
                    if op in _QUERY)
    return sum(size for op, size in cigar if op in _QUERY) - unaligned


def pair_observation(read: pysam.AlignedSegment, chromosome_lengths: Mapping[str, int], *,
                     proper_pair_maximum: int, breakpoint_maxima: tuple[int, int], minimum_size: int = 10,
                     breakend_width: int = 40, mate: pysam.AlignedSegment | None = None) -> GraphObservation | None:
    """Project a paired read and its inferred mate into weighted breakpoint intervals."""
    if not read.is_paired or read.flag & 0x90c:
        return None
    local_cigar = read.cigartuples or ()
    if mate is None:
        mate_cigar = read.get_tag("MC") if read.has_tag("MC") else None
        remote_cigar = (tuple((_OPERATIONS[op], int(width)) for width, op in _SAM_CIGAR.findall(mate_cigar))
                        if mate_cigar else ((0, read.query_length),))
    else:
        remote_cigar = mate.cigartuples or ()
    lengths = (_non_insert_span(local_cigar, read.is_reverse), _non_insert_span(remote_cigar, read.mate_is_reverse))
    local_start, remote_start = read.reference_start, read.next_reference_start
    local_end = read.reference_end
    remote_end = remote_start + sum(size for op, size in remote_cigar if op in _REFERENCE)
    local_contig, remote_contig = read.reference_name, read.next_reference_name
    scale = 1.
    if local_contig == remote_contig and read.is_reverse != read.mate_is_reverse:
        insert = local_start - remote_end if read.is_reverse else remote_start - local_end
        fragment = sum(lengths) + insert
        if fragment >= 0:
            if fragment <= proper_pair_maximum + minimum_size:
                return None
            limit = 10 * proper_pair_maximum
            scale = min(1., max(0., (fragment - limit) / limit))
    typical, long_range = breakpoint_maxima
    span = max(breakend_width, int(scale * long_range + (1. - scale) * typical - sum(lengths)))
    intervals = []
    for contig, left, right, reverse in ((local_contig, local_start, local_end, read.is_reverse),
                                         (remote_contig, remote_start, remote_end, read.mate_is_reverse)):
        length = chromosome_lengths[contig]
        if reverse:
            if left <= 0:
                return None
            intervals.append(Breakend(contig, max(0, left - span), left, "left"))
        else:
            if right >= length:
                return None
            intervals.append(Breakend(contig, right, min(length, right + span), "right"))
    close = _inward_pair(read) and abs(read.template_length) < 4 * proper_pair_maximum
    return GraphObservation("pair" if mate is not None else "local_pair", *intervals, 0, 1 if close else 3)


def graph_input_counts(reads: Iterable[pysam.AlignedSegment], proper_pair: tuple[int, int], *,
                       minimum_mapq: int = 15, minimum_size: int = 10, reference: str | None = None,
                       reference_start: int = 0) -> Counter:
    """Count CIGAR, pair and split-read categories before the locus graph is assembled."""
    counts = Counter()
    for read in reads:
        count_graph_read(read, proper_pair, counts, minimum_mapq, minimum_size, reference, reference_start)
    return counts


def _has_unstable_end(read, cigar, reference, offset):
    # A five-base anchor right at each edge always yields zero
    # leading/trailing overhang, whether or not the mates overlap.
    if len(cigar) == 1:
        op, width = cigar[0]
        start = read.reference_start - offset
        if op in _ALIGNED and width >= 5 and 0 <= start and start + width <= len(reference):
            seq = read.query_sequence
            if (seq and len(seq) == width and reference.startswith(seq[:5], start)
                    and reference.startswith(seq[-5:], start + width - 5)):
                return False
    return max(semi_aligned_ends(read, reference, offset)) >= 8


def count_graph_read(read, proper_pair, counts: Counter, minimum_mapq: int, minimum_size: int,
                     reference: str | None, reference_start: int) -> bool:
    """Update discovery background counts and indicate whether the graph needs the read."""
    if read.flag & 0x604:
        return False
    split = read.has_tag("SA") and isinstance(read.get_tag("SA"), str)
    supplementary = bool(read.flag & 0x900)
    if supplementary and not split:
        return False
    if read.mapping_quality < minimum_mapq:
        counts["below_mapq"] += 1
        return False
    if supplementary:
        counts["split_supplementary"] += 1
        return True
    counts["primary"] += 1
    # Only the supports_graph flag is consumed here.
    anomalous = (proper_pair is not None and read.is_paired and not read.mate_is_unmapped
                 and (not _inward_pair(read) or abs(read.template_length) > 3 * proper_pair[1] // 2))
    counts["anomalous_pair"] += anomalous
    counts["split"] += split
    counts["split_anomalous_pair"] += split and anomalous
    counts["anomalous_pair_remote"] += (anomalous and read.reference_id >= 0 and read.next_reference_id >= 0
                                      and (read.reference_id != read.next_reference_id
                                           or abs(read.reference_start - read.next_reference_start) >= 10_000))
    cigar = read.cigartuples or ()
    large_indel = False
    for operation, size in cigar:
        if operation in _INDEL and size >= minimum_size:
            large_indel = True
            break
    counts["large_indel"] += large_indel
    informative = anomalous or split or large_indel
    if reference is None:
        return informative
    semialigned = (minimum_size <= 100 and not split
                   and _has_unstable_end(read, cigar, reference, reference_start))
    counts["semialigned"] += semialigned
    counts["ignored"] += not (informative or semialigned)
    return informative or semialigned
