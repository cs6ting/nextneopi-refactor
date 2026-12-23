"""Split and discordant alignments for the native STAR index reader."""

from dataclasses import dataclass, replace
from functools import cache
from itertools import product
from math import ceil, log2
import re

from pysam import AlignedSegment, qualitystring_to_array


# Mapping treats all non-ACGT bases as uncalled. BAM retains IUPAC codes,
# including their complementary forms when the alignment is reversed.
_REVERSE = str.maketrans("ACGTNRYKMSWBDVHacgtnrykmswbdvh", "TGCANYRMKSWVHBDtgcanyrmkswvhbd")
_QUERY_BASES = bytes(base if base in b"ACGT" else ord("N") for base in bytes(range(256)).upper())
_REVERSE_BYTES = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
_BASE_CODES = {base: n % 4 for n, base in enumerate(b"ACGTacgt")}
_GENOME_CODES = bytes(_BASE_CODES.get(base, 4) for base in range(256))
_UNCALLED = re.compile(rb"[^ACGTacgt]")
_CANONICAL = {(b"\x02\x03", b"\x00\x02"), (b"\x02\x01", b"\x00\x02"),
              (b"\x00\x03", b"\x00\x01")}


@dataclass(frozen=True, slots=True)
class ChimeraScoring:
    overhang: int = 10
    minimum_score: int = 1
    maximum_drop: int = 30
    separation: int = 1
    noncanonical_penalty: int = 0
    max_segments: int = 3

    def __post_init__(self):
        if self.overhang < 1 or min(self.minimum_score, self.maximum_drop, self.separation) < 0:
            raise ValueError("Invalid STAR chimeric overhang or score limits")
        if not 2 <= self.max_segments <= 5:
            raise ValueError("STAR chimeric search supports two through five segments")


@dataclass(frozen=True, slots=True)
class ChimeraChain:
    parts: tuple
    score: int
    mismatches: int
    mate_supported: bool
    canonical_joins: int
    shortest_anchor: int
    joins: tuple = ()

    @property
    def rank(self):
        return self.score, self.mate_supported, self.canonical_joins, self.shortest_anchor


def _unique(placements):
    best = {}
    for hit in placements:
        key = hit.contig, hit.reverse, hit.start, hit.cigar
        current = best.get(key)
        if current is None or _placement_score(hit) > _placement_score(current):
            best[key] = hit
    if not best:
        return None
    score = max(_placement_score(hit) for hit in best.values())
    choices = [hit for hit in best.values() if _placement_score(hit) == score]
    return choices[0] if len(choices) == 1 else None


def _orient_clip(hit, lo, hi, length):
    first, last = lo, length - hi
    if hit.reverse:
        first, last = last, first
    return replace(hit, clip_left=first, clip_right=last)


def _partner_compatible(hit, mate, maximum):
    if mate is None or mate.contig != hit.contig or mate.reverse == hit.reverse:
        return False
    first, second = (mate, hit) if hit.reverse else (hit, mate)
    return first.start <= second.start and second.end - first.start <= maximum


def _breakpoint(hit, end):
    return hit.end - 1 if end != hit.reverse else hit.start


def _adjacent_bases(index, hit, downstream):
    contig = index.chromosome_offsets[hit.contig]
    right = downstream != hit.reverse
    start = hit.end if right else hit.start - 2
    if start < 0 or start + 2 > index.lengths[hit.contig]:
        return b""
    bases = index.genome[contig + start:contig + start + 2]
    return bytes(3 - value for value in reversed(bases)) if hit.reverse and max(bases) < 4 else bases


def _placement_score(hit):
    aligned = sum(size for operation, size in hit.cigar if operation in (0, 7, 8))
    return aligned - 2 * hit.mismatches - hit.gap_cost


def _overhang(hit, right):
    operations = hit.cigar[::-1] if right != hit.reverse else hit.cigar
    return operations[0][1] if operations and operations[0][0] in (0, 7, 8) else 0


def _ordinary_join(index, left, right, motif, read_gap, maximum):
    if left.contig != right.contig or left.reverse != right.reverse:
        return False
    before, after = (right, left) if left.reverse else (left, right)
    distance = after.start - before.end
    if distance < 0 or distance > maximum:
        return False
    if distance < 21:
        return abs(distance - read_gap) <= 3
    return read_gap == 0 and (motif in _CANONICAL or index.known_splice(left.contig, before.end, after.start))


def _join(index, left, right, gap, maximum, scoring):
    overhang = min(_overhang(left, True), _overhang(right, False))
    if overhang < scoring.overhang:
        return None
    motif = _adjacent_bases(index, left, True), _adjacent_bases(index, right, False)
    if _ordinary_join(index, left, right, motif, gap, maximum):
        return None
    a, b = _breakpoint(left, True), _breakpoint(right, False)
    diagonal = b - a if left.reverse == right.reverse else b + a
    canonical = motif in _CANONICAL
    return diagonal, canonical, overhang, 0 if canonical else scoring.noncanonical_penalty


def _chain_key(chain):
    first, last = chain.parts[0][2], chain.parts[-1][2]
    return ((first.contig, first.reverse, _breakpoint(first, False)),
            tuple((hit.contig, hit.reverse) for _, _, hit in chain.parts[1:-1]),
            (last.contig, last.reverse, _breakpoint(last, True)), chain.joins)


def _best_chain(groups, scoring, minimum_score):
    ranked = sorted((chain for chain in groups.values() if chain.score >= minimum_score),
                    key=lambda chain: chain.rank, reverse=True)
    if not ranked:
        return None
    winner = ranked[0]
    if len(ranked) > 1:
        second = ranked[1]
        if winner.score - second.score < scoring.separation or (
                winner.score == second.score and winner.mate_supported == second.mate_supported):
            return None
    return winner


def _search_chains(index, stops, placements, size, mate, minimum, mismatch_limit, gap_limit, maximum, scoring,
                   minimum_score):
    """Stitch short anchored pieces in query order up to the configured chain length."""
    groups = {}
    active = {}
    for end in stops:
        for hit in placements(0, end):
            entry = ChimeraChain(((0, end, hit),), _placement_score(hit), hit.mismatches,
                                  _partner_compatible(hit, mate, maximum), 0, end)
            active.setdefault(end, []).append(entry)
    for depth in range(2, scoring.max_segments + 1):
        following = {}
        for last_stop, chains in sorted(active.items()):
            for begin in range(last_stop, min(last_stop + gap_limit, size - minimum) + 1):
                ends = (size,) if depth == scoring.max_segments else (
                    *(stop for stop in stops if begin + minimum <= stop <= size - minimum), size)
                for end in ends:
                    hits = placements(begin, end)
                    if not hits:
                        continue
                    for chain, hit in product(chains, hits):
                        mismatches = chain.mismatches + hit.mismatches
                        if mismatches > mismatch_limit:
                            continue
                        join = _join(index, chain.parts[-1][2], hit, begin - last_stop, maximum, scoring)
                        if join is None:
                            continue
                        diagonal, canonical, overhang, penalty = join
                        score = chain.score + _placement_score(hit) + penalty - (2 if depth >= 3 else 0)
                        if score + (size - end) < minimum_score:
                            continue
                        candidate = ChimeraChain(
                            (*chain.parts, (begin, end, hit)), score, mismatches,
                            chain.mate_supported or _partner_compatible(hit, mate, maximum),
                            chain.canonical_joins + canonical, min(chain.shortest_anchor, overhang),
                            (*chain.joins, diagonal),
                        )
                        bucket = groups if end == size else following.setdefault(end, {})
                        key = _chain_key(candidate)
                        if key not in bucket or candidate.rank > bucket[key].rank:
                            bucket[key] = candidate
        active = {end: sorted(bucket.values(), key=lambda chain: chain.rank, reverse=True)[:16]
                  for end, bucket in following.items()}
        if not active:
            break
    return _best_chain(groups, scoring, minimum_score)


def _prepare_chimeric_search(index, read, minimum, mismatch_limit, gap_limit, scoring, linear):
    """Prepare read-only breakpoint evidence once for all candidate mate positions."""
    size = len(read)
    oriented = read.translate(_REVERSE_BYTES)[::-1]
    prefix, _, _ = index.longest_seed(_UNCALLED.split(read, maxsplit=1)[0])
    suffix, _, _ = index.longest_seed(_UNCALLED.split(oriented, maxsplit=1)[0])
    switch = {prefix, size - suffix}
    if size - suffix <= prefix:
        switch.update(range(max(minimum, size - suffix), min(prefix, size - minimum) + 1))
    seeds = index.seed_pieces((read, b""))
    for seed in seeds:
        if seed.length >= minimum and seed.last - seed.first <= 50:
            switch.update((seed.start, seed.start + seed.length))
    stops = sorted({pos + change for pos in switch for change in range(-gap_limit, gap_limit + 1)
                    if minimum <= pos + change <= size - minimum})
    cached_hits = {}
    annotation_factory = getattr(index, "chimeric_annotation", None)
    terminal_ranges = getattr(index, "chimeric_terminal_ranges", None)
    ranges = terminal_ranges(read, stops, ()) if terminal_ranges is not None else {}
    if annotation_factory is not None:
        trailing = sorted({size - start for stop in stops
                           for start in range(stop, min(stop + gap_limit, size - minimum) + 1)})
        annotate = annotation_factory(read, oriented, leading=stops, trailing=trailing)
    else:
        annotate = None

    def placements(lo, hi):
        if (lo, hi) not in cached_hits:
            bases = read[lo:hi]
            prepared = ranges.get((lo, hi))
            hits = set(index.exact_placements(bases, max_suffixes=50) if prepared is None else
                       index.chimeric_exact_placements(*prepared, hi - lo, 50))
            if not hits:
                hits.update(annotate(bases, lo, hi, prepared) if annotate is not None else
                            index.annotated_placements(bases))
            if not hits and mismatch_limit and len(bases) >= 28:
                hits.update(index.substitution_placements(bases, min(mismatch_limit, len(bases) // 14 - 1)))
            cached_hits[lo, hi] = tuple(sorted(hits, key=lambda hit: (hit.contig, hit.start, hit.reverse, hit.cigar))) if len(hits) <= 50 else ()
        return cached_hits[lo, hi]

    minimum_score = max(scoring.minimum_score, size - scoring.maximum_drop,
                        _placement_score(linear) + 1 if linear is not None else 0)
    maximum_bonus = max(0, scoring.noncanonical_penalty)

    @cache
    def boundary_parts(lo, hi, downstream):
        parts = []
        for hit in placements(lo, hi):
            overhang = _overhang(hit, downstream)
            if overhang >= scoring.overhang:
                parts.append((hit, _placement_score(hit), overhang, _adjacent_bases(index, hit, downstream),
                              _breakpoint(hit, downstream), _breakpoint(hit, not downstream)))
        return parts

    candidates = []
    selected_starts = set()
    for first_stop in stops:
        leading = boundary_parts(0, first_stop, True)
        if not leading:
            continue
        # Every match scores at most one point and each edit only lowers the
        # score. A shorter right fragment cannot exceed its remaining length.
        best_left = max(part[1] for part in leading)
        last_start = min(size - minimum, first_stop + gap_limit,
                         size + best_left + maximum_bonus - minimum_score)
        starts = range(first_stop, last_start + 1)
        if starts:
            candidates.append((first_stop, leading, starts))
            selected_starts.update(starts)
    if terminal_ranges is not None and selected_starts:
        ranges.update(terminal_ranges(read, (), sorted(selected_starts)))

    def choose(mate, max_intron, require_mate_support, legacy_tie):
        groups = {}
        for first_stop, leading, starts in candidates:
            for second_start in starts:
                trailing = boundary_parts(second_start, size, False)
                for first, second in product(leading, trailing):
                    left, left_score, left_overhang, left_bases, donor, left_end = first
                    right, right_score, right_overhang, right_bases, acceptor, right_end = second
                    if left.mismatches + right.mismatches > mismatch_limit:
                        continue
                    base_score = left_score + right_score
                    supported = _partner_compatible(left, mate, max_intron) or _partner_compatible(right, mate, max_intron)
                    if base_score + maximum_bonus < minimum_score or (require_mate_support and not supported):
                        continue
                    motif = left_bases, right_bases
                    if _ordinary_join(index, left, right, motif, second_start - first_stop, max_intron):
                        continue
                    canonical = motif in _CANONICAL
                    score = base_score + (0 if canonical else scoring.noncanonical_penalty)
                    if score < minimum_score:
                        continue
                    diagonal = acceptor - donor if left.reverse == right.reverse else acceptor + donor
                    rank = score, supported, canonical, min(left_overhang, right_overhang)
                    # The exterior ends are fixed when several equivalent split
                    # positions are possible in shared sequence.
                    key = left.contig, left.reverse, left_end, right.contig, right.reverse, right_end, diagonal
                    choice = rank, -first_stop, left, right, second_start
                    if key not in groups or choice[:2] > groups[key][:2]:
                        groups[key] = choice
        if (scoring.max_segments > 2 and size >= 3 * minimum
                and (not groups or max(choice[0][0] for choice in groups.values()) < size - 2)
                and any(seed.length >= minimum and seed.start >= minimum and seed.start + seed.length <= size - minimum
                        for seed in seeds)):
            winner = _search_chains(index, stops, placements, size, mate, minimum, mismatch_limit, gap_limit, max_intron,
                                    scoring, minimum_score)
            if winner is not None and (not groups or len(winner.parts) > 2
                                       and winner.score > max(choice[0][0] for choice in groups.values())):
                return tuple(_orient_clip(hit, begin, end, size) for begin, end, hit in winner.parts)
        if not groups:
            return None
        ranked = sorted(groups.values(), key=lambda choice: choice[:2], reverse=True)
        winner = ranked[0]
        if len(ranked) > 1:
            score, supported, *_ = winner[0]
            runner_score, runner_supported, *_ = ranked[1][0]
            if score - runner_score < scoring.separation or (score == runner_score and supported == runner_supported):
                if legacy_tie is None:
                    return None
                tied = [choice for choice in ranked if choice[0][0] == score]
                winner = legacy_tie(index, read, mate, tied)
                if winner is None:
                    return None
        _, stop, left, right, begin = winner
        return _orient_clip(left, 0, -stop, size), _orient_clip(right, begin, size, size)

    return choose


def find_chimeric(index, read, mate, *, minimum=10, mismatch_limit=3, gap_limit=3, max_intron=589_824,
                  scoring=None, linear=None, require_mate_support=False, legacy_tie=None):
    """Find a uniquely supported two-piece placement, coalescing equivalent microhomology shifts."""
    scoring = scoring or ChimeraScoring(overhang=minimum)
    size = len(read)
    if size < 2 * minimum:
        return None
    choose = _prepare_chimeric_search(index, read, minimum, mismatch_limit, gap_limit, scoring, linear)
    return choose(mate, max_intron, require_mate_support, legacy_tie)


def alignment_edit_distance(index, placement, sequence):
    """Count per-read mismatches, ambiguous bases and indels, excluding introns."""
    encoded = sequence.encode("ascii").translate(_GENOME_CODES)
    read_position = 0
    genome_position = index.chromosome_offsets[placement.contig] + placement.start
    edits = 0
    for operation, size in placement.cigar:
        if operation in (0, 7, 8):
            query = encoded[read_position:read_position + size]
            reference = index.genome[genome_position:genome_position + size]
            edits += query.count(4) if query == reference else sum(
                a != b or a == 4 for a, b in zip(query, reference, strict=True)
            )
            read_position += size
            genome_position += size
        elif operation == 1:
            edits += size
            read_position += size
        elif operation == 2:
            edits += size
            genome_position += size
        elif operation == 3:
            genome_position += size
        elif operation == 4:
            read_position += size
    return edits


def _standalone_transcript_score(index, hit, row, edit_distance):
    """Re-score an independently mapped chimeric segment as in STAR Transcript::alignScore."""
    from .star_alignment import _MOTIF, _NOVEL_SCORING, _genomic_span_penalty

    ambiguous = _aligned_ambiguous_bases(index, row)
    aligned = indels = gap_score = 0
    start = hit.start
    origin = index.chromosome_offsets[hit.contig]
    for operation, size in hit.cigar:
        if operation in (0, 7, 8):
            aligned += size
            start += size
        elif operation in (1, 2):
            indels += size
            gap_score -= 2 + 2 * size
            if operation == 2:
                start += size
        elif operation == 3:
            end = start + size
            if index.known_splice(hit.contig, start, end):
                gap_score += 2
            else:
                donor = index.genome[origin + start:origin + start + 2]
                acceptor = index.genome[origin + end - 2:origin + end]
                motif = _MOTIF.get((donor, acceptor))
                gap_score += _NOVEL_SCORING[motif - 1] if motif else -8
            start = end
    mismatches = edit_distance - indels - ambiguous
    return aligned - ambiguous - 2 * mismatches + gap_score + _genomic_span_penalty(max(1, start - hit.start)), mismatches


def _search_bases(read):
    return read.sequence.encode("ascii").translate(_QUERY_BASES)


def _failed_qc(first):
    # FASTQ input in ReadAlignChunk::processChunks copies the first header
    # to both mates, including the Illumina filter in its second field.
    return (first.comment or "").lstrip()[1:4] == ":Y:"


def _alignment_row(index, header, name, read, hit, mate, side, *, supplementary=False, standard_chimeric=False,
                   first_read=None, with_tags=True):
    row = AlignedSegment(header)
    row.query_name = name
    flag = (1 | (0x40 if side == 0 else 0x80)) if side is not None else 0
    if hit is None:
        flag |= 0x4
    if side is not None and mate is None:
        flag |= 0x8
    if mate is not None:
        row.next_reference_id, row.next_reference_start = mate.contig, mate.start
        if mate.reverse:
            flag |= 0x20
    if hit is not None:
        row.reference_id, row.reference_start = hit.contig, hit.start
        row.cigartuples, row.mapping_quality = hit.cigar, 255
        if hit.reverse:
            flag |= 0x10
    elif mate is not None:
        row.reference_id, row.reference_start = mate.contig, mate.start
    if supplementary:
        flag |= 0x800
    if _failed_qc(read if first_read is None else first_read):
        flag |= 0x200
    row.flag = flag
    reverse = hit is not None and hit.reverse
    row.query_sequence = read.sequence.translate(_REVERSE)[::-1] if reverse else read.sequence
    if read.quality is not None:
        row.query_qualities = qualitystring_to_array(read.quality[::-1] if reverse else read.quality)
    if not with_tags:
        return row
    if hit is not None:
        aligned = sum(length for operation, length in hit.cigar if operation in (0, 7, 8))
        edits = alignment_edit_distance(index, hit, row.query_sequence)
        score, mismatches = aligned - 2 * hit.mismatches, hit.mismatches
        if standard_chimeric and mate is not None:
            score, mismatches = _standalone_transcript_score(index, hit, row, edits)
        row.set_tags((("NH", 1), ("HI", 1), ("AS", score), ("nM", mismatches), ("NM", edits)))
    if mate is not None and not standard_chimeric:
        row.set_tag("MC", _cigar_text(mate))
    return row


def _cigar_text(hit):
    return "".join(f"{length}{'MIDNSHP=X'[operation]}" for operation, length in hit.cigar)



def _window_ordered_legacy_tie(index, read, mate, ranked, windows, side):
    """Use the first retained exact transcript in one tied non-main window."""
    _, stop, left, right, begin = ranked[0]
    anchored_left = _partner_compatible(left, mate, 589_824)
    fixed, sample = (left, right) if anchored_left else (right, left)
    if fixed.contig == sample.contig:
        return None
    if len(ranked) < 2:
        return None
    match = {}
    for rank, alt_stop, a, b, alt_begin in ranked:
        anchored, other = (a, b) if anchored_left else (b, a)
        if (alt_stop != stop or alt_begin != begin or anchored != fixed or len(other.blocks) != 1
                or other.mismatches or other.gap_cost or other.contig != sample.contig or other.reverse != sample.reverse):
            return None
        match[(other.contig, other.start, other.reverse)] = (rank, alt_stop, a, b, alt_begin)
    bins = windows.get((sample.contig, sample.reverse != bool(side)), {})
    ranks = {bins.get(start >> 16) for _, start, _ in match}
    if len(ranks) != 1 or None in ranks:
        return None
    bases = read[begin:] if anchored_left else read[:-stop]
    first, last = index.suffix_range(bases)
    for i in range(first, last):
        h = index._placement(index.suffixes[i], len(bases))
        if h is not None and (h.contig, h.start, h.reverse) in match:
            return match[h.contig, h.start, h.reverse]
    return None


def _paired_legacy_chimera(index, reads, placements, minimum, mismatch_limit, gap_limit, scoring, searches):
    """Recover an exact mate whose alternate placements need legacy window ordering."""
    if scoring is None or scoring.max_segments != 2 or sum(not hits for hits in placements) != 1:
        return None
    side = int(bool(placements[0]))
    mates = placements[1 - side]
    if not 1 < len(mates) <= 10 or any(
            len(h.blocks) != 1 or h.mismatches or h.clip_left or h.clip_right or h.gap_cost for h in mates):
        return None
    sequence = tuple(_search_bases(read) for read in reads)
    windows = index.alignment_windows(sequence)

    def resolve(index, read, mate, ranked):
        return _window_ordered_legacy_tie(index, read, mate, ranked, windows, side)

    if len(sequence[side]) < 2 * minimum:
        return None
    choose = searches[side]
    supported = []
    for mate in mates:
        pieces = choose(mate, 589_824, True, resolve)
        if pieces is None or len(pieces) != 2:
            continue
        anchored = [h for h in pieces if _partner_compatible(h, mate, 589_824)]
        if len(anchored) == 1 and not any(h.mismatches or h.gap_cost or len(h.blocks) != 1 for h in pieces):
            main = anchored[0]
            bins = windows.get((mate.contig, mate.reverse != bool(1 - side)), {})
            window = bins.get(mate.start >> 16)
            if window is not None:
                span = max(mate.end, main.end) - min(mate.start, main.start)
                score = _placement_score(main) + _placement_score(mate) + ceil(-0.25 * log2(span) - 0.5)
                supported.append(((-score, span, window), (side, mate, main, next(h for h in pieces if h != main))))
    if not 0 < len(supported) <= 2:
        return None
    supported.sort(key=lambda value: value[0])
    if len(supported) == 2 and supported[0][0] == supported[1][0]:
        return None
    return supported[0][1]



def _raw_chimeric_bounds(hit, width):
    if hit.reverse:
        return hit.clip_right, width - hit.clip_left
    return hit.clip_left, width - hit.clip_right


def _trim_gapped_window_chimera(index, read, main, extra, scoring, repeat_margin_rejection):
    """Move the breakpoint within terminal matches, preserving interior CIGAR operations."""
    length = len(read)
    first, second = sorted((main, extra), key=lambda hit: _raw_chimeric_bounds(hit, length))

    def terminal(hit, trailing):
        query_start, query_stop = _raw_chimeric_bounds(hit, length)
        from_left = hit.reverse == trailing
        ops = tuple(op for op in hit.cigar if op[0] != 4)
        operation, width = ops[0 if from_left else -1]
        if operation != 0 or width < scoring.overhang:
            return None
        raw_start = query_stop - width if trailing else query_start
        genomic_start = ((hit.start + width - 1 if trailing else hit.end - 1) if hit.reverse
                         else (hit.end - width if trailing else hit.start))
        return raw_start, raw_start + width, genomic_start, from_left, ops

    left, right = terminal(first, True), terminal(second, False)
    if left is None or right is None:
        return None
    query = read.translate(_GENOME_CODES)

    def base(hit, edge, pos):
        offset = edge[2] + (edge[0] - pos if hit.reverse else pos - edge[0])
        if not 0 <= offset < index.lengths[hit.contig]:
            return 5
        symbol = index.genome[index.chromosome_offsets[hit.contig] + offset]
        return 3 - symbol if hit.reverse and symbol < 4 else symbol

    tally = 0
    best = -float("inf")
    boundary = left[0]
    for pos in range(left[0], right[1] - 1):
        a, b = base(first, left, pos), base(second, right, pos)
        if max(a, b, query[pos]) >= 4:
            return None
        tally += (query[pos] == a) - (query[pos] == b)
        donor = base(first, left, pos + 1), base(first, left, pos + 2)
        acceptor = base(second, right, pos - 1), base(second, right, pos)
        canonical = (donor, acceptor) in (((2, 3), (0, 2)), ((1, 3), (0, 1)))
        score = tally if canonical else tally + scoring.noncanonical_penalty
        if score > best or (score == best and canonical):
            best, boundary = score, pos + 1
    if min(boundary - left[0], right[1] - boundary) < scoring.overhang:
        return None

    def resize(hit, edge, start, stop):
        old_start, old_stop, _, from_left, ops = edge
        change = (stop - start) - (old_stop - old_start)
        old_mismatches = sum(query[pos] != base(hit, edge, pos) for pos in range(old_start, old_stop))
        new_mismatches = sum(query[pos] != base(hit, edge, pos) for pos in range(start, stop))
        blocks = list(hit.blocks)
        clip_left, clip_right = hit.clip_left, hit.clip_right
        if from_left:
            clip_left -= change
            blocks[0] = blocks[0][0] - change, blocks[0][1]
            ops = ((0, stop - start), *ops[1:])
        else:
            clip_right -= change
            blocks[-1] = blocks[-1][0], blocks[-1][1] + change
            ops = (*ops[:-1], (0, stop - start))
        if clip_left:
            ops = ((4, clip_left), *ops)
        if clip_right:
            ops = (*ops, (4, clip_right))
        return replace(hit, blocks=tuple(blocks), mismatches=hit.mismatches - old_mismatches + new_mismatches,
                       clip_left=clip_left, clip_right=clip_right, gap_cigar=ops if hit.gap_cost else ())

    a, b = resize(first, left, left[0], boundary), resize(second, right, boundary, right[1])
    if not _passes_legacy_repeat_margin(index, a, b, scoring.overhang, repeat_margin_rejection):
        return None
    return (a, b) if first is main else (b, a)


def _legacy_join_terminal_match(hit, right):
    operations = hit.cigar[::-1] if right != hit.reverse else hit.cigar
    operation, width = next((op, size) for op, size in operations if op != 4)
    return width if operation == 0 else 0


def _legacy_join_has_exon_overhang(first, second, length, minimum):
    """Check only the two exons that meet at the split in read order."""
    left, right = sorted((first, second), key=lambda hit: _raw_chimeric_bounds(hit, length))
    return min(_legacy_join_terminal_match(left, True), _legacy_join_terminal_match(right, False)) >= minimum


def _legacy_join_repeat_counts(index, left, right):
    """Count matching sequence on the two genomic diagonals at either side of the seam."""
    left_cut = index.chromosome_offsets[left.contig] + (left.start if left.reverse else left.end)
    right_cut = index.chromosome_offsets[right.contig] + (right.end if right.reverse else right.start)
    genome = index.genome

    def base(cut, reverse, step):
        position = cut - 1 - step if reverse else cut + step
        if not 0 <= position < len(genome):
            return None
        value = genome[position]
        return 3 - value if reverse and value < 4 else value

    counts = []
    for direction in (range(-1, -101, -1), range(100)):
        count = 0
        for step in direction:
            first = base(left_cut, left.reverse, step)
            if first is None or first != base(right_cut, right.reverse, step):
                break
            count += 1
        counts.append(count)
    return tuple(counts)


def _passes_legacy_repeat_margin(index, left, right, minimum, rejection=None):
    before, after = _legacy_join_repeat_counts(index, left, right)
    if (_legacy_join_terminal_match(left, True) >= minimum + before
            and _legacy_join_terminal_match(right, False) >= minimum + after):
        return True
    if rejection is not None:
        rejection.append((before, after))
    return False


def _trim_legacy_window_chimera(index, read, main, extra, scoring, *, same_contig_gap=None, read_gap=0,
                                allow_indels=False, directional_gap=False, repeat_margin_rejection=None):
    """Recompute the original boundary inside two overlapping window alignments."""
    if main.contig == extra.contig:
        if same_contig_gap is None:
            return None
        if (not directional_gap and main.reverse == extra.reverse
                and max(main.start - extra.end, extra.start - main.end) <= same_contig_gap):
            return None
    if main.gap_cost or extra.gap_cost:
        return (_trim_gapped_window_chimera(index, read, main, extra, scoring, repeat_margin_rejection)
                if allow_indels else None)
    if not _legacy_join_has_exon_overhang(main, extra, len(read), scoring.overhang):
        return None
    first, second = sorted((main, extra), key=lambda h: _raw_chimeric_bounds(h, len(read)))
    left, first_end = _raw_chimeric_bounds(first, len(read))
    second_start, right = _raw_chimeric_bounds(second, len(read))
    if left == second_start or first_end >= right or first_end + read_gap < second_start:
        return None
    query = read.translate(_GENOME_CODES)

    def coordinate(hit, position):
        begin, _ = _raw_chimeric_bounds(hit, len(query))
        step = position - begin
        blocks = hit.blocks[::-1] if hit.reverse else hit.blocks
        for start, stop in blocks[:-1]:
            if step < stop - start:
                return stop - 1 - step if hit.reverse else start + step
            step -= stop - start
        start, stop = blocks[-1]
        return stop - 1 - step if hit.reverse else start + step

    def at(hit, position):
        offset = coordinate(hit, position)
        if not 0 <= offset < index.lengths[hit.contig]:
            return 5
        base = index.genome[index.chromosome_offsets[hit.contig] + offset]
        return 3 - base if hit.reverse and base < 4 else base

    tally = 0
    best = -float("inf")
    boundary = left
    for pos in range(left, right - 1):
        a, b = at(first, pos), at(second, pos)
        if max(a, b, query[pos]) >= 4:
            return None
        tally += (query[pos] == a) - (query[pos] == b)
        donor = (at(first, pos + 1), at(first, pos + 2))
        acceptor = (at(second, pos - 1), at(second, pos))
        canonical = (donor, acceptor) in (((2, 3), (0, 2)), ((1, 3), (0, 1)))
        score = tally if canonical else tally + scoring.noncanonical_penalty
        if score > best or (score == best and canonical):
            best, boundary = score, pos + 1
    if min(boundary - left, right - boundary) < scoring.overhang:
        return None

    def resize(hit, begin, stop):
        positions = sorted(coordinate(hit, pos) for pos in range(begin, stop))
        last = positions[0]
        blocks = [(last, last + 1)]
        for offset in positions[1:]:
            if offset == last + 1:
                blocks[-1] = blocks[-1][0], offset + 1
            else:
                blocks.append((offset, offset + 1))
            last = offset
        mismatches = sum(query[pos] != at(hit, pos) for pos in range(begin, stop))
        clip_left, clip_right = (len(query) - stop, begin) if hit.reverse else (begin, len(query) - stop)
        return replace(hit, blocks=tuple(blocks), junction_score=None if len(blocks) == 1 else hit.junction_score,
                       mismatches=mismatches, clip_left=clip_left, clip_right=clip_right)

    a, b = resize(first, left, boundary), resize(second, boundary, right)
    if directional_gap and a.contig == b.contig and a.reverse == b.reverse:
        # STAR checks the ordered jump, allowing a backward jump at short distances.
        genomic_gap = a.start - b.end if a.reverse else b.start - a.end
        if 0 <= genomic_gap <= same_contig_gap:
            return None
    if not _passes_legacy_repeat_margin(index, a, b, scoring.overhang, repeat_margin_rejection):
        return None
    return (a, b) if first is main else (b, a)


def _aligned_ambiguous_bases(index, row):
    query = row.query_sequence
    offset = index.chromosome_offsets[row.reference_id]
    return sum(query[query_pos] not in "ACGT" or index.genome[offset + ref_pos] > 3
               for query_pos, ref_pos in row.get_aligned_pairs(matches_only=True))


def _write_exact_paired_legacy_chimera(index, header, name, reads, side, mate, chain, supplementary, pair_score=None, supplementary_score=None):
    leader = _alignment_row(index, header, name, reads[side], chain, mate, side, first_read=reads[0])
    other = _alignment_row(index, header, name, reads[1 - side], mate, chain, 1 - side, first_read=reads[0])
    extra = _alignment_row(index, header, name, reads[side], supplementary, mate, side,
                           supplementary=True, first_read=reads[0])
    forward, reverse = (mate, chain) if chain.reverse else (chain, mate)
    span = reverse.end - forward.start
    if pair_score is None:
        pair_score = _placement_score(chain) + _placement_score(mate) + ceil(-0.25 * log2(span) - 0.5)
    pair_score -= _aligned_ambiguous_bases(index, leader) + _aligned_ambiguous_bases(index, other)
    for row in (leader, other):
        row.flag |= 2
        row.template_length = -span if row.is_reverse else span
        row.set_tag("AS", pair_score)
        row.set_tag("nM", chain.mismatches + mate.mismatches)
    extra_span = supplementary.end - supplementary.start
    if supplementary_score is None:
        supplementary_score = _placement_score(supplementary) + ceil(-0.25 * log2(extra_span) - 0.5)
    extra.set_tag("AS", supplementary_score - _aligned_ambiguous_bases(index, extra))
    for row, linked in ((leader, extra), (extra, leader)):
        strand = "-" if linked.is_reverse else "+"
        row.set_tag("SA", f"{linked.reference_name},{linked.reference_start+1},{strand},{linked.cigarstring},255,{linked.get_tag('NM')};")
    for row in (extra, leader, other):
        row.set_tag("MC", None)
        yield row


def fallback_records(index, header, name, reads, placements, *, chimeric, minimum=10, mismatch_limit=3, gap_limit=3,
                     scoring=None, paired_window=None):
    primary = [_unique(hits) for hits in placements]
    signals = [()] * len(reads)
    searches = [None] * len(reads)
    for side, read in enumerate(reads):
        straight = primary[side]
        if chimeric and (straight is None or max(straight.clip_left, straight.clip_right) >= minimum):
            mate = primary[1 - side] if len(reads) == 2 else None
            # In the legacy two-segment path, a split on one read of a pair
            # must join the mapped mate in one of the two reference segments.
            require_mate_support = mate is not None and scoring is not None and scoring.max_segments == 2
            sequence = _search_bases(read)
            if len(sequence) < 2 * minimum:
                continue
            search = _prepare_chimeric_search(index, sequence, minimum, mismatch_limit, gap_limit,
                                              scoring or ChimeraScoring(overhang=minimum), straight)
            searches[side] = search
            pieces = search(mate, 589_824, require_mate_support, None)
            if pieces is not None:
                ordered = sorted(
                    pieces, key=lambda hit: (not _partner_compatible(hit, mate, 589_824), -_placement_score(hit),
                                             hit.contig, hit.start)
                )
                primary[side], signals[side] = ordered[0], tuple(ordered[1:])
    if chimeric and len(reads) == 2 and all(hit is None for hit in primary):
        legacy = _paired_legacy_chimera(index, reads, placements, minimum, mismatch_limit, gap_limit, scoring, searches)
        if legacy is not None:
            yield from _write_exact_paired_legacy_chimera(index, header, name, reads, *legacy)
            return
    if paired_window is not None and scoring is not None and scoring.max_segments == 2 and len(reads) == 2:
        split_sides = [side for side, pieces in enumerate(signals) if pieces]
        paired = None
        if not split_sides:
            paired = paired_window(None, None, None)
        elif len(split_sides) == 1:
            side = split_sides[0]
            if len(signals[side]) == 1:
                main, supplement = primary[side], signals[side][0]
                if main.contig != supplement.contig or main.reverse != supplement.reverse:
                    paired = paired_window(side, main, supplement)
        if paired is not None:
            yield from _write_exact_paired_legacy_chimera(index, header, name, reads, *paired)
            return
    standard_chimeric = chimeric and scoring is not None and scoring.max_segments == 2
    for side, read in enumerate(reads):
        mate = primary[1 - side] if len(reads) == 2 else None
        number = side if len(reads) == 2 else None
        leader = _alignment_row(index, header, name, read, primary[side], mate, number,
                                standard_chimeric=standard_chimeric, first_read=reads[0])
        supplemental = signals[side]
        records = [leader, *(_alignment_row(index, header, name, read, hit, mate, number, supplementary=True,
                                             standard_chimeric=standard_chimeric, first_read=reads[0]) for hit in supplemental)]
        if supplemental:
            links = [f"{row.reference_name},{row.reference_start + 1},{'-' if row.is_reverse else '+'},"
                     f"{row.cigarstring},{row.mapping_quality},{row.get_tag('NM')};" for row in records]
            for current, alignment in enumerate(records):
                alignment.set_tag("SA", "".join(link for j, link in enumerate(links) if j != current))
        yield from records
