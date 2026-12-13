"""Collect local assembly reads and refine single-locus Manta indels."""

from dataclasses import dataclass, replace
from itertools import combinations, groupby

import numpy as np

from .haplotype_alignment import Cigar
from .manta_alignment import AlignmentScores, ContigAlignment, JunctionAlignment, align_contig, align_junction
from .manta_assembly import Contig, assemble_contigs
from .manta_depth import GRAPH_DEPTH_FACTOR, local_depth_buffer, local_depth_reads
from .manta_read_evidence import semi_aligned_ends


_REVERSE_COMPLEMENT = str.maketrans("ACGTMRWSYKVHDBN", "TGCAKYWSRMBDHVN")
_MATCHING = frozenset({"=", "X"})
_REF_OPS = _MATCHING | {"D"}
_QUERY_OPS = _MATCHING | {"I", "S"}
_INDELS = frozenset({"I", "D"})
_AMBIGUOUS = str.maketrans(dict.fromkeys("MRWSYKVHDBX", "N"))


@dataclass(frozen=True)
class Breakend:
    contig: str
    start: int
    stop: int
    side: str = "both"
    reverse: bool = False


@dataclass(frozen=True)
class RefinedIndel:
    left_breakpoint: int
    right_breakpoint: int
    repeat_width: int
    inserted: str
    cigar: Cigar
    reference_targets: tuple[tuple[str, tuple[int, int]], tuple[str, tuple[int, int]]]
    alternate_targets: tuple[tuple[str, tuple[int, int]], tuple[str, tuple[int, int]]]
    assembly_index: int = 0
    partial_insertion: tuple[str, str] | None = None


@dataclass(frozen=True)
class RefinedJunction:
    first: Breakend
    second: Breakend
    inserted: str
    contig: Contig
    alignment: JunctionAlignment
    assembly_index: int = 0


def collect_assembly_reads(sources, breakends, *, minimum_size: int = 8,
                           minimum_anchor_mapq: int = 15, maximum_reads: int = 1000,
                           chromosome_depth=None) -> tuple[str, ...]:
    """Collect local reads for small or paired breakends in normal-to-tumor order."""
    reads = {}
    for bp, reference, ref_start in breakends:
        padding = max(0, 400 - (bp.stop - bp.start)) // 2
        start, stop = max(0, bp.start - padding), bp.stop + padding
        left, right = bp.side != "right", bp.side != "left"
        if chromosome_depth is not None:
            depth = local_depth_buffer(start, stop)
            cutoff = GRAPH_DEPTH_FACTOR * chromosome_depth.get(bp.contig, 0.)
        for sample, source in enumerate(sources):
            previous_anchor = None
            scanned = (source.fetch(bp.contig, start, stop) if chromosome_depth is None else
                       local_depth_reads(source, bp.contig, start, stop, depth, normal=sample == 0,
                                         cutoff=cutoff, keep_unmapped=True))
            for read in scanned:
                if len(reads) >= maximum_reads:
                    return tuple(reads.values())
                if read.reference_start >= stop:
                    break
                if read.flag & 0xF00:
                    continue
                sequence = read.query_sequence or ""
                qualities = read.query_qualities
                shadow = (read.is_unmapped and read.is_paired and not read.mate_is_unmapped
                          and read.query_name == previous_anchor and bool(sequence)
                          and (qualities is None or sum(qualities) >= 25 * len(sequence)))
                previous_anchor = None
                if (not shadow and read.is_paired and not read.is_unmapped and read.mate_is_unmapped
                        and (left if read.is_reverse else right) and read.mapping_quality >= minimum_anchor_mapq):
                    previous_anchor = read.query_name
                if not read.is_unmapped:
                    first_indel = next((n for op, n in read.cigartuples or () if op in (1, 2)), 0)
                    leading, trailing = semi_aligned_ends(read, reference, ref_start)
                    if first_indel < minimum_size // 2 and not (left and leading >= 4 or right and trailing >= 4):
                        continue
                elif not shadow:
                    continue
                key = (sample, read.query_name, read.is_read2)
                if key in reads:
                    continue
                if qualities is not None:
                    sequence = "".join(base if q >= 5 else "N" for base, q in zip(sequence, qualities, strict=True))
                if bp.reverse ^ (shadow and not read.mate_is_reverse):
                    sequence = sequence.translate(_REVERSE_COMPLEMENT)[::-1]
                reads[key] = sequence
    return tuple(reads.values())


def _path_length(cigar, operations):
    return sum(length for operation, length in cigar if operation in operations)


def _good_flank(cigar, span, minimum_query, minimum_reference):
    ref_bases = query_bases = score = 0
    trailing_clip = 0
    for operation, length in cigar:
        trailing_clip = length if operation == "S" else 0
        if operation in _REF_OPS:
            length = min(length, span - ref_bases)
            ref_bases += length
        if operation in _QUERY_OPS:
            query_bases += length
        if operation in _MATCHING:
            score += length * (2 if operation == "=" else -8)
        elif operation in _INDELS:
            score -= 18
        if ref_bases == span:
            break
    query_bases -= trailing_clip
    return ref_bases >= minimum_reference and query_bases >= minimum_query and score * 2 >= 3 * query_bases


def _multiple_placements(query, reference):
    max_mismatches = int(len(query) * .05)
    observed = False
    for start in range(len(reference) - len(query) + 1):
        mismatches = 0
        for index, base in enumerate(query, start):
            if base == "N" or base != reference[index]:
                mismatches += 1
                if mismatches > max_mismatches:
                    break
        else:
            if observed:
                return True
            observed = True
    return False


def indel_segments(alignment: ContigAlignment, query: str, reference: str, minimum_size: int = 8, *,
                   flank_span: int = 100) -> tuple[tuple[int, int], ...]:
    """Find half-open CIGAR segment ranges with sufficiently clean flanking alignment."""
    cigar = alignment.cigar
    segments = []
    for is_indel, group in groupby(enumerate(cigar), key=lambda entry: entry[1][0] in _INDELS):
        if is_indel:
            indels = tuple(group)
            if any(length >= minimum_size for _, (_, length) in indels):
                segments.append((indels[0][0], indels[-1][0] + 1))
    if not segments:
        return ()
    start, stop = segments[0]
    minimum_flank = 35 if len(segments) > 1 or stop - start > 1 else 30
    first = next((i for i, (left, _) in enumerate(segments)
                  if _good_flank(reversed(cigar[:left]), flank_span, minimum_flank, minimum_flank)), len(segments))
    last = next((i for i in range(len(segments) - 1, first - 1, -1)
                 if _good_flank(cigar[segments[i][1]:], flank_span, minimum_flank, minimum_flank)), first - 1)
    if first > last:
        return ()
    left_query = _path_length(cigar[:segments[first][0]], _QUERY_OPS)
    right_query = _path_length(cigar[:segments[last][1]], _QUERY_OPS)
    end = alignment.start + _path_length(cigar, _REF_OPS)
    if (_multiple_placements(query[:left_query], reference[max(0, end - 500):end])
            or _multiple_placements(query[right_query:], reference[alignment.start:alignment.start + 500])):
        return ()
    return tuple(segments[first:last + 1])


def _discovery_window(sequence, reference, core_start, core_stop):
    words = {sequence[i:i + 10] for i in range(len(sequence) - 9)}
    first = max(0, core_start - 700)
    last = min(len(reference), core_stop + 700) - 10
    left = min(core_start, last)
    right = max(first, core_stop)
    first = next((i for i in range(first, left + 1) if reference[i:i + 10] in words), left + 1)
    last = next((i for i in range(last, right - 1, -1) if reference[i:i + 10] in words), right - 1)
    return first, last + 10


def align_indel_contig(contig: Contig, reference: str, core_start: int, core_stop: int,
                       minimum_size: int = 8):
    """Align to the local reference and score both original flank lengths."""
    start, stop = _discovery_window(contig.sequence, reference, core_start, core_stop)
    if start >= stop:
        return None, ()
    alignment = align_contig(contig.sequence, reference[start:stop], long_gap=-100)
    alignment = replace(alignment, start=alignment.start + start)
    segments = max((indel_segments(alignment, contig.sequence, reference, minimum_size, flank_span=span)
                    for span in (100, 200)), key=len)
    return alignment, segments


def refined_indel(alignment: ContigAlignment, sequence: str, reference: str,
                  segment: tuple[int, int], offset: int = 0) -> RefinedIndel:
    start, stop = segment
    path = alignment.cigar[start:stop]
    ref_start = alignment.start + _path_length(alignment.cigar[:start], _REF_OPS)
    query_start = _path_length(alignment.cigar[:start], _QUERY_OPS)
    ref_end = ref_start + _path_length(path, _REF_OPS)
    query_end = query_start + _path_length(path, _QUERY_OPS)
    width = 0
    for i in range(min(len(reference) - ref_end, len(sequence) - query_end)):
        if reference[ref_start + i] != sequence[query_start + i]:
            break
        width += 1
    alignment_end = alignment.start + _path_length(alignment.cigar, _REF_OPS)
    alternate = reference[:alignment.start] + sequence + reference[alignment_end:]
    alt_start, alt_end = alignment.start + query_start - 1, alignment.start + query_end - 1
    ref_targets = ((reference, (ref_start - 1, ref_start + width)),
                   (reference, (ref_end, ref_end + width + 1)))
    alt_targets = ((alternate, (alt_start, alt_start + width)), (alternate, (alt_end, alt_end + width)))
    return RefinedIndel(offset + ref_start - 1, offset + ref_end, width, sequence[query_start:query_end], path,
                        ref_targets, alt_targets)


def _conservative_path(cigar, conservative):
    start, stop = conservative
    query = 0
    for operation, length in cigar:
        if operation == "D":
            if start <= query < stop:
                yield operation, length
        else:
            overlap = min(stop, query + length) - max(start, query)
            if overlap > 0:
                yield operation, overlap
            query += length


def _large_insertion_arm(cigar, scores, extra_insert=0):
    query = reference = score = 0
    best = (0, 0, 0)
    for operation, length in cigar:
        if operation in _REF_OPS:
            reference += length
        if operation in _QUERY_OPS:
            query += length
        if operation in _MATCHING:
            score += length * (scores.match if operation == "=" else scores.mismatch)
        elif operation == "S":
            score += length * scores.off_edge
        else:
            score += scores.opening + length * scores.extension
        if score > best[0]:
            best = (score, query, reference)
    score, aligned_query, aligned_ref = best
    if (aligned_query >= 40 and aligned_ref >= 40 and query - aligned_query >= 40 + extra_insert
            and 4 * score >= 3 * aligned_query * scores.match):
        return score, aligned_ref
    return None


def _large_insertion_side(cigar, scores):
    if arm := _large_insertion_arm(cigar, scores):
        return "left", *arm
    if arm := _large_insertion_arm(reversed(cigar), scores):
        return "right", arm[0], _path_length(cigar, _REF_OPS) - arm[1]
    return None


def _rescue_large_insertion(ref, offset, breakend, alignments, complete):
    """Pair assembled outer arms and check a joined alignment over the unresolved span."""
    scores = AlignmentScores(opening=-18)
    candidates = []
    for contig, alignment in alignments:
        if alignment is None or len(contig.sequence) < 80:
            continue
        conservative = tuple(_conservative_path(alignment.cigar, contig.conservative))
        partial = _large_insertion_side(conservative, scores)
        full = _large_insertion_side(alignment.cigar, scores) if partial else None
        if full is not None and full[0] == partial[0]:
            candidates.append((full[0], partial[1], alignment.start + full[2], contig.sequence))

    best = None
    for first, second in combinations(candidates, 2):
        if first[0] == second[0]:
            continue
        distance = abs(first[2] - second[2])
        rank = distance, -(first[1] + second[1])
        if distance <= 35 and (best is None or rank < best[0]):
            left, right = (first, second) if first[0] == "left" else (second, first)
            best = rank, left[3], right[3]
    if best is None:
        return None

    _, left, right = best
    spacer = "N" * 100
    contig = left + spacer + right
    start, stop = max(0, breakend.start - offset - 700), min(len(ref), breakend.stop - offset + 700)
    if stop <= start:
        return None
    joined_scores = AlignmentScores(opening=-100, extension=0)
    alignment = align_contig(contig, ref[start:stop], joined_scores)
    alignment = replace(alignment, start=alignment.start + start)
    cigar = alignment.cigar
    segments = []
    for is_indel, group in groupby(enumerate(cigar), key=lambda item: item[1][0] in _INDELS):
        if is_indel:
            block = tuple(group)
            length = max((length for _, (op, length) in block if op == "I"), default=0)
            if length >= len(spacer):
                segments.append((length, block[0][0], block[-1][0] + 1))
    if not segments:
        return None
    _, first, last = max(segments)
    if not (_large_insertion_arm(cigar[:last], joined_scores, len(spacer))
            and _large_insertion_arm(reversed(cigar[first:]), joined_scores, len(spacer))):
        return None
    inserted_start = _path_length(cigar[:first], _QUERY_OPS)
    inserted_end = _path_length(cigar[:last], _QUERY_OPS)
    right_start = len(left) + len(spacer)
    if len(left) - inserted_start < 40 or inserted_end - right_start < 40:
        return None
    event = refined_indel(alignment, contig, ref, (first, last), offset)
    if any(i.left_breakpoint == event.left_breakpoint and len(i.inserted) >= i.right_breakpoint - i.left_breakpoint
           for i in complete):
        return None
    return replace(event, assembly_index=len(alignments),
                   partial_insertion=(left[inserted_start:], right[:inserted_end - right_start]))


def refine_local_indels(sources, reference, breakend: Breakend, minimum_size: int = 8, *,
                        rescue_large_insertions: bool = False, chromosome_depth=None) -> tuple[RefinedIndel, ...]:
    """Assemble reads, rank candidate alignments and refine single-locus indels."""
    offset = max(0, breakend.start - 800)
    ref = reference.fetch(breakend.contig, offset, breakend.stop + 800).upper().translate(_AMBIGUOUS)
    reads = collect_assembly_reads(sources, [(breakend, ref, offset)], minimum_size=minimum_size, chromosome_depth=chromosome_depth)
    first = second = None
    alignments = []
    for index, contig in enumerate(assemble_contigs(reads)):
        alignment, segments = align_indel_contig(contig, ref, breakend.start - offset,
                                                breakend.stop - offset, minimum_size)
        if rescue_large_insertions:
            alignments.append((contig, alignment))
        if not segments:
            continue
        max_size = max(length for start, stop in segments for _, length in alignment.cigar[start:stop])
        candidate = (alignment, segments, contig, max_size, index)
        if first is None or (alignment.jumped, alignment.score) > (first[0].jumped, first[0].score):
            first, second = candidate, first
        elif second is None or alignment.score > second[0].score:
            second = candidate
    if second is not None:
        aln1, _, contig1, size1, _ = first
        aln2, _, contig2, size2, _ = second
        if (aln1.jumped == aln2.jumped and aln2.score > np.float32(aln1.score) * np.float32(.9)
                and (len(contig2.support_reads) > np.float32(len(contig1.support_reads)) * np.float32(1.2)
                     or size2 > np.float32(size1) * np.float32(1.1))):
            first = second
    complete = ()
    if first is not None:
        alignment, segments, contig, _, index = first
        complete = tuple(replace(refined_indel(alignment, contig.sequence, ref, segment, offset), assembly_index=index)
                         for segment in segments)
    if rescue_large_insertions and (partial := _rescue_large_insertion(ref, offset, breakend, alignments, complete)):
        return (*complete, partial)
    return complete


def _oriented_reference(reference, bp):
    offset = max(0, bp.start - 350)
    stop = min(bp.stop + 350, reference.get_reference_length(bp.contig))
    seq = reference.fetch(bp.contig, offset, stop).upper().translate(_AMBIGUOUS)
    cuts = max(0, bp.start - offset - 250), max(0, stop - bp.stop - 250)
    return seq, offset, cuts[::-1] if bp.reverse else cuts


def _refine_breakend(bp, reference, offset, start, path, homology, first):
    stop = start + _path_length(path, _REF_OPS)
    if bp.reverse:
        start, stop = len(reference) - stop, len(reference) - start
    right_open = bp.side == "right"
    position = offset + (stop - 1 if right_open else start)
    if first == right_open:
        return replace(bp, start=position, stop=position + homology + 1)
    return replace(bp, start=position - homology, stop=position + 1)


def _spanning_reference_context(reference, first, second):
    pair = (replace(first, reverse=first.side == second.side == "left"),
            replace(second, reverse=first.side == second.side == "right"))
    regions = tuple(_oriented_reference(reference, bp) for bp in pair)
    order = (1, 0) if first.side == "left" and second.side == "right" else (0, 1)
    sequences = [seq.translate(_REVERSE_COMPLEMENT)[::-1] if bp.reverse else seq
                 for bp, (seq, _, _) in zip(pair, regions, strict=True)]
    return pair, regions, order, sequences


def spanning_scoring_targets(reference, first: Breakend, second: Breakend, event: RefinedJunction):
    """Build forward-strand scoring targets from the oriented reference arms and assembly."""
    pair, regions, order, sequences = _spanning_reference_context(reference, first, second)
    alignment = event.alignment
    end = alignment.second_start + _path_length(alignment.second_cigar, _REF_OPS)
    alternate = sequences[order[0]][:alignment.first_start] + event.contig.sequence + sequences[order[1]][end:]
    first_contig_pos = alignment.first_start + _path_length(alignment.first_cigar, _QUERY_OPS) - 1
    offsets = [first_contig_pos, first_contig_pos + len(alignment.inserted)]
    if order == (1, 0):
        offsets.reverse()

    ref_targets, alt_targets = [], []
    for bp, original, (sequence, position, _), start in zip(
            (event.first, event.second), pair, regions, offsets, strict=True):
        homology = bp.stop - bp.start - 1
        ref_targets.append((sequence, (bp.start - position, bp.start - position + homology)))
        end = start + homology
        if original.reverse:
            rev_start = len(alternate) - 2 - end
            rev_end = len(alternate) - 2 - start
            alt_targets.append((alternate.translate(_REVERSE_COMPLEMENT)[::-1], (rev_start, rev_end)))
        else:
            alt_targets.append((alternate, (start, end)))
    return tuple(ref_targets), tuple(alt_targets)


def refine_spanning_junction(sources, reference, first: Breakend, second: Breakend, *,
                             minimum_size: int = 8, chromosome_depth=None) -> RefinedJunction | None:
    """Refine a paired DNA breakend from local reads and two oriented reference arms."""
    if first.side not in ("left", "right") or second.side not in ("left", "right"):
        raise ValueError("Spanning SVs require two left- or right-open breakends")
    if first.stop <= 0 or second.stop <= 0:
        return None
    pair, regions, order, sequences = _spanning_reference_context(reference, first, second)
    reads = collect_assembly_reads(sources, [(bp, ref, offset) for bp, (ref, offset, _) in zip(pair, regions, strict=True)],
                                   minimum_size=minimum_size, chromosome_depth=chromosome_depth)
    cuts = [regions[i][2] for i in order]
    targets = [sequences[i] for i in order]
    if not all(targets):
        return None
    best = None
    for index, contig in enumerate(assemble_contigs(reads)):
        windows = [seq[left:len(seq) - right] for seq, (left, right) in zip(targets, cuts, strict=True)]
        alignment = align_junction(contig.sequence, *windows)
        first_end = alignment.first_start + _path_length(alignment.first_cigar, _REF_OPS)
        if alignment.inserted and (len(windows[0]) - 1 - first_end < 5 or alignment.second_start < 5):
            cuts = [(0, 0), (0, 0)]
            alignment = align_junction(contig.sequence, *targets)
        alignment = replace(alignment, first_start=alignment.first_start + cuts[0][0],
                            second_start=alignment.second_start + cuts[1][0])
        left_length = _path_length(alignment.first_cigar, _REF_OPS)
        right_length = _path_length(alignment.second_cigar, _REF_OPS)
        if min(left_length, right_length) >= 20 and (best is None or alignment.score > best[1].score):
            best = contig, alignment, index
    if best is None:
        return None
    contig, alignment, assembly_index = best
    if not (any(_good_flank(reversed(alignment.first_cigar), span, 30, 0) for span in (75, 100, 200))
            and any(_good_flank(alignment.second_cigar, span, 30, 0) for span in (75, 100, 200))):
        return None
    paths = ((alignment.first_start, alignment.first_cigar), (alignment.second_start, alignment.second_cigar))
    refined = [None, None]
    for i, index in enumerate(order):
        seq, offset, _ = regions[index]
        start, path = paths[i]
        refined[index] = _refine_breakend(pair[index], seq, offset, start, path, alignment.homology, i == 0)
    inserted = alignment.inserted
    if pair[0].reverse:
        inserted = inserted.translate(_REVERSE_COMPLEMENT)[::-1]
    return RefinedJunction(*refined, inserted, contig, alignment, assembly_index)


def local_candidate_region(first, second) -> Breakend | None:
    """Choose the local assembler for complex candidates and close facing breakends."""
    if second is None:
        return Breakend(first.contig, first.start, first.stop)
    if first.contig != second.contig:
        return None
    left, right = (first, second) if first.start <= second.start else (second, first)
    if left.direction == "right" and right.direction == "left" and left.stop + 700 > right.start:
        return Breakend(left.contig, left.start, max(left.stop, right.stop))
    return None
