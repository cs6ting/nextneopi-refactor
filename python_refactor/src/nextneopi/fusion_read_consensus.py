"""Assemble an RNA fusion from the alignments of its supporting fragments."""

from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from typing import NamedTuple

from .coding_sequence import CODE
from .fusion_reference import COMPLEMENT as _REVERSE_COMPLEMENT

_MATCH = frozenset((0, 7, 8))
_REFERENCE = _MATCH | {2, 3}
_QUERY = _MATCH | {1, 4, 5}
_SPLICE = frozenset(("<", ">", "_"))
_BASES = frozenset("ACGT?")


class ProperMatePair(NamedTuple):
    """Indices of MATE1 and MATE2 among the proper primaries of one QNAME and HI."""
    first: int
    second: int


@dataclass(frozen=True, slots=True)
class Alignment:
    chrom: str
    start: int
    reverse: bool
    cigar: tuple[tuple[int, int], ...]
    sequence: str  # complete query in reference orientation, including soft-clipped bases

    @property
    def end(self):
        return self.start + sum(length for op, length in self.cigar if op in _REFERENCE)

    def clip(self, left):
        operations = self.cigar if left else reversed(self.cigar)
        size = 0
        for op, length in operations:
            if op not in (4, 5):
                break
            size += length
        return size

    @property
    def outer_start(self):
        return self.chrom, (self.end - 1 + self.clip(False) if self.reverse else self.start - self.clip(True))


@dataclass(frozen=True, slots=True)
class Fragment:
    primary: Alignment
    mate: Alignment | None = None
    supplementary: Alignment | None = None

    @property
    def duplicate_key(self):
        if self.mate is None:
            return None
        ends = (self.mate.outer_start, (self.supplementary or self.primary).outer_start)
        return tuple(sorted(ends, key=lambda end: (end[1], end[0])))


@dataclass(frozen=True, slots=True)
class Consensus:
    sequence: str
    coordinates: tuple[int | None, ...]
    split_fragments: frozenset[str]
    discordant_fragments: frozenset[str]


def _reverse_complement(sequence):
    return sequence.translate(_REVERSE_COMPLEMENT)[::-1]


def _from_bam(read, query=None):
    cigar = tuple(read.cigartuples or ())
    if query is None:
        query = read.query_sequence or ""
        if cigar and cigar[0][0] == 5:
            query = "N" * cigar[0][1] + query
        if cigar and cigar[-1][0] == 5:
            query += "N" * cigar[-1][1]
    return Alignment(read.reference_name, read.reference_start, read.is_reverse, cigar, query.upper())


def _junction_edge(alignment, supplementary=False):
    upstream = alignment.reverse == supplementary
    return alignment.chrom, alignment.start if upstream else alignment.end - 1, "upstream" if upstream else "downstream"


def _point_key(point):
    return point.chrom, point.position, point.direction


def _match_side(alignment, points, supplementary=False):
    chrom, pos, direction = _junction_edge(alignment, supplementary)
    return min((i for i, bp in enumerate(points) if (bp.chrom, bp.direction) == (chrom, direction)),
               key=lambda i: abs(points[i].position - pos), default=None)


def _disjoin(primary, other):
    trim = len(primary.sequence) - primary.clip(not primary.reverse) - other.clip(other.reverse)
    if trim <= 0:
        return other
    if len(other.cigar) < 2:
        return None
    operations = list(other.cigar if other.reverse else reversed(other.cigar))
    clip, matches = operations[:2]
    if clip[0] not in (4, 5) or matches[0] != 0 or matches[1] - trim < 10:
        return None
    operations[:2] = (clip[0], clip[1] + trim), (matches[0], matches[1] - trim)
    return replace(other, cigar=tuple(operations if other.reverse else reversed(operations)),
                   start=other.start + trim if other.reverse else other.start)


def _split_at_intron(alignment, points):
    if points[0].chrom != alignment.chrom or points[1].chrom != alignment.chrom:
        return None
    left, right = sorted(points, key=lambda point: point.position)
    if (left.direction, right.direction) != ("downstream", "upstream"):
        return None
    position = alignment.start
    consumed = 0
    for index, (op, length) in enumerate(alignment.cigar):
        if op == 3 and (position - 1, position + length) == (left.position, right.position):
            prefix = replace(alignment, cigar=alignment.cigar[:index] + ((4, len(alignment.sequence) - consumed),))
            suffix = replace(alignment, start=position + length, cigar=((4, consumed),) + alignment.cigar[index + 1:])
            return (prefix, suffix) if alignment.reverse else (suffix, prefix)
        position += length if op in _REFERENCE else 0
        consumed += length if op in _QUERY else 0
    return None


def _tandem_fragment(alignment, mate, points, fasta, max_tandem_length, max_breakpoint_shift=0):
    """Realign a soft clip against a fixed intragenic tandem breakpoint."""
    if fasta is None or alignment.chrom != points[0].chrom or alignment.chrom != points[1].chrom:
        return None
    upstream, downstream = sorted(points, key=lambda point: point.position)
    distance = downstream.position - upstream.position + 1
    if (upstream.direction, downstream.direction) != ("upstream", "downstream") or not 9 <= distance <= max_tandem_length:
        return None
    left = alignment.cigar[0][1] if alignment.cigar[0][0] == 4 else 0
    right = alignment.cigar[-1][1] if alignment.cigar[-1][0] == 4 else 0
    at_start = left > right
    length = left if at_start else right
    edge = alignment.start if at_start else alignment.end - 1
    shift = edge - (upstream.position if at_start else downstream.position)
    if length < 12 or abs(shift) > max_breakpoint_shift:
        return None
    sequence = alignment.sequence[:length] if at_start else alignment.sequence[-length:]
    extension = alignment.start - length if at_start else alignment.end
    if extension >= 0:
        reference = fasta.fetch(alignment.chrom, extension, extension + length).upper()
        if 10 * sum(a == b for a, b in zip(sequence, reference)) >= 7 * length:
            return None
    target = (downstream.position if at_start else upstream.position) + shift
    last = target - length + 1 if at_start else target
    starts = range(last, last + 7) if at_start else range(last - 6, last + 1)
    for start in starts:
        if start < 0:
            continue
        reference = fasta.fetch(alignment.chrom, start, start + length).upper()
        if len(reference) != length:
            continue
        offsets = range(length - 1, -1, -1) if at_start else range(length)
        matches = []
        mismatches = 0
        for index, offset in enumerate(offsets):
            if reference[offset] == sequence[offset]:
                matches.append(offset)
            elif index >= 6:
                mismatches += 1
                if mismatches > 1:
                    break
        if not matches or (len(matches) < 15 and len(matches) + mismatches != length):
            continue
        lo, hi = min(matches), max(matches) + 1
        if (start + hi - 1 if at_start else start + lo) != target:
            continue
        query_start = lo if at_start else len(alignment.sequence) - length + lo
        query_end = query_start + hi - lo
        clips = ((4, query_start), (0, hi - lo), (4, len(alignment.sequence) - query_end))
        recovered = replace(alignment, start=start + lo, cigar=tuple(op for op in clips if op[1]))
        if at_start != alignment.reverse:
            return Fragment(alignment, mate, recovered)
        return Fragment(recovered, mate, alignment)
    return None


def _project_segment(segment, sequence):
    cigar = tuple(("MIDNSHP=X".index(op), size) for size, op in segment.operations)
    query = _reverse_complement(sequence) if segment.reverse else sequence
    return Alignment(segment.chrom, segment.start, segment.reverse, cigar, query.upper())


def fragment_from_reads(reads, points, *, fasta=None, max_breakpoint_shift=5, max_tandem_length=100,
                        selected_hit=None, tandem_hit=None, assigned_mate=False, readthrough_hit=None):
    """Recover the chimeric alignment, an intron split, or a discordant pair."""
    pair_indices = readthrough_hit if isinstance(readthrough_hit, ProperMatePair) else None
    if readthrough_hit is not None and pair_indices is None:
        split, supplement, sequence, mate, mate_sequence = readthrough_hit
        return Fragment(_project_segment(split, sequence), _project_segment(mate, mate_sequence),
                        _project_segment(supplement, sequence))
    if selected_hit is not None:
        # add_chimeric_alignment stores this record's SEQ. Another HI with
        # the same mate flag is not a source of bases for the selected hit.
        reads = [r for r in reads if (not r.is_secondary or r.has_tag("HI"))
                 and (r.get_tag("HI") if r.has_tag("HI") else 1) == selected_hit]
    else:
        reads = [r for r in reads if not r.is_secondary]
    if pair_indices is not None:
        proper = [r for r in reads if r.is_proper_pair and not r.is_supplementary and not r.is_unmapped
                  and not r.mate_is_unmapped]
        if max(pair_indices) >= len(proper):
            return None
        reads = [proper[i] for i in pair_indices]
    elif assigned_mate and tandem_hit is None:
        # An ordinary proper pair can reuse this HI without being added to
        # the chimeric list. It must not overwrite a true discordant mate.
        discordant = [r for r in reads if r.is_paired and not r.is_proper_pair and not r.is_supplementary]
        if discordant:
            reads = discordant
    if assigned_mate and tandem_hit is None:
        # remove_malformed_alignments counts two non-supplementary records.
        # FREAD1 selects a split arm only in the three-record case.
        pair = [_from_bam(r) for r in reads if not r.is_unmapped and not r.is_supplementary and r.cigartuples]
        return Fragment(*pair) if len(pair) == 2 else None
    primaries = {}
    for read in reads:
        if read.is_unmapped or read.is_supplementary or not read.cigartuples:
            continue
        if read.query_sequence:
            primaries[read.is_read1] = _from_bam(read)
    if tandem_hit is not None:
        split, supplement, sequence, first, *recorded = tandem_hit
        # A second proper pair may reuse the HI without producing another
        # ITD. Prefer the physical mate that generated the local alignment.
        mate = primaries.get(not first)
        if recorded and recorded[0] is not None:
            segment, bases = recorded[0]
            mate = _project_segment(segment, bases or "")
        return Fragment(_project_segment(split, sequence), mate,
                        _project_segment(supplement, sequence))
    supplementary = []
    for read in reads:
        primary = primaries.get(read.is_read1)
        if not read.is_supplementary or read.is_unmapped or primary is None:
            continue
        if read.is_paired and (not read.cigartuples or read.cigartuples[0 if read.is_reverse else -1][0] not in (4, 5)):
            continue
        query = primary.sequence if primary.reverse == read.is_reverse else _reverse_complement(primary.sequence)
        other = _disjoin(primary, _from_bam(read, query))
        if other is None:
            continue
        side = _match_side(primary, points)
        other_side = _match_side(other, points, supplementary=True)
        if side is None or other_side is None or side == other_side:
            continue
        distance = max(abs(points[side].position - _junction_edge(primary)[1]),
                       abs(points[other_side].position - _junction_edge(other, True)[1]))
        if distance <= max_breakpoint_shift:
            supplementary.append((distance, Fragment(primary, primaries.get(not read.is_read1), other)))
    if supplementary:
        return min(supplementary, key=lambda option: option[0])[1]
    for is_read1, primary in primaries.items():
        mate = primaries.get(not is_read1)
        if tandem := _tandem_fragment(primary, mate, points, fasta, max_tandem_length, max_breakpoint_shift):
            return tandem
        if split := _split_at_intron(primary, points):
            return Fragment(split[0], mate, split[1])
    if len(primaries) == 2:
        return Fragment(*primaries.values())
    return None


def _proximal_mate(alignment, point):
    if alignment.chrom != point.chrom:
        return False
    if point.direction == "downstream" and not alignment.reverse:
        return -200 <= alignment.end - 1 - point.position <= 2
    return point.direction == "upstream" and alignment.reverse and -2 <= alignment.start - point.position <= 200


def _same_junction(fragment, points, max_shift):
    side = _match_side(fragment.primary, points)
    other = _match_side(fragment.supplementary, points, True)
    if side is None or other is None or side == other:
        return False
    shift = _junction_edge(fragment.primary)[1] - points[side].position
    other_shift = _junction_edge(fragment.supplementary, True)[1] - points[other].position
    if points[side].direction == points[other].direction:
        other_shift = -other_shift
    return shift == other_shift and abs(shift) <= max_shift


def _within_partner_genes(alignments, points, gene_bounds):
    for index, (alignment, point, bounds) in enumerate(zip(alignments, points, gene_bounds, strict=True)):
        if alignment.chrom != point.chrom or alignment.reverse != (point.direction == "upstream"):
            return False
        if bounds is None:
            # An intergenic arm may still support the nearby breakpoint while
            # its mate maps farther away within the annotated partner gene.
            if gene_bounds[1 - index] is None or not _proximal_mate(alignment, point):
                return False
            continue
        position = alignment.start if alignment.reverse else alignment.end - 1
        advance = (position - point.position) * (1 if alignment.reverse else -1)
        if advance < -2 or not bounds[0] <= position < bounds[1]:
            return False
        other = gene_bounds[1 - index]
        if alignment.chrom == points[1 - index].chrom and other is not None and other[0] <= position < other[1]:
            return False
    return True


def select_supporting_fragments(fasta, points, groups, *, gene_bounds=(None, None), distinct_genes=False,
                                max_breakpoint_shift=5, max_tandem_length=100, selected_hits=None,
                                tandem_hits=None, assigned_mates=frozenset(), readthrough_hits=None):
    """Select support for a fixed junction from a caller-supplied BAM region.

    Bounds are the two partner genes' half-open intervals, in donor and acceptor
    order. A distal pair can support distinct genes even when only one arm is
    close enough to contribute bases to the pileup.
    """
    selected = {}
    for name, reads in groups.items():
        fragment = fragment_from_reads(reads, points, fasta=fasta, max_breakpoint_shift=max_breakpoint_shift,
                                       max_tandem_length=max_tandem_length,
                                       selected_hit=selected_hits.get(name) if selected_hits else None,
                                       tandem_hit=tandem_hits.get(name) if tandem_hits else None,
                                       readthrough_hit=readthrough_hits.get(name) if readthrough_hits else None,
                                       assigned_mate=name in assigned_mates)
        if fragment is None:
            continue
        if name in assigned_mates or tandem_hits and name in tandem_hits or readthrough_hits and name in readthrough_hits:
            selected[name] = fragment
            continue
        if fragment.supplementary is not None:
            if _same_junction(fragment, points, max_breakpoint_shift):
                selected[name] = fragment
            continue
        if fragment.mate is None or not (distinct_genes or any(read.is_paired and not read.is_proper_pair
                                                               for read in reads if not read.is_supplementary)):
            continue
        order = (fragment.primary, fragment.mate)
        for alignments in (order, order[::-1]):
            if (all(_proximal_mate(alignment, point) for alignment, point in zip(alignments, points, strict=True))
                    or distinct_genes and _within_partner_genes(alignments, points, gene_bounds)):
                selected[name] = fragment
                break
    return selected


def _observations(alignment, include_junction_clip):
    if not alignment.sequence:
        # Keep the physical record but never invent pileup observations
        # (including deletions) from an omitted query sequence.
        return
    query = 0
    position = alignment.start
    borrowed = 0
    for index, (op, length) in enumerate(alignment.cigar):
        if op == 1:
            # Arriba anchors the insertion immediately on the following base.
            # That base is consumed even if the next operation is not a match.
            allele = alignment.sequence[query:query + length + 1]
            if allele:
                yield position, allele
            query += length + 1
            position += 1
            borrowed = 1
            continue
        if op == 5:
            # _from_bam supplies the full query (or padding) for hard clips.
            query += length
            continue
        count = max(0, length - borrowed)
        if op in _MATCH or (op == 4 and include_junction_clip and
                            index == (len(alignment.cigar) - 1 if alignment.reverse else 0)):
            if op == 4 and not alignment.reverse:
                position -= length
            for base in alignment.sequence[query:query + count]:
                yield position, base
                position += 1
            query += count
        elif op == 4:
            query += count
            continue
        elif op == 2:
            for coordinate in range(position, position + count):
                yield coordinate, "-"
            position += count
        elif op == 3:
            yield position, ">"
            yield position + count - 1, "<"
            if count > 2:
                yield position + 1, "+"
                yield position + count - 1, "-intron"
            position += count
        else:
            continue
        borrowed = 0


def _winning_allele(votes, reference):
    def priority(allele):
        return (votes[allele], allele == "_", allele == ">", allele == "<", allele == reference)

    winner = max(sorted(votes), key=priority)
    coverage = sum(count for allele, count in votes.items() if allele not in _SPLICE)
    if winner == reference or votes[winner] * 4 >= coverage * 3 or winner in _SPLICE and votes[winner] >= coverage:
        return winner
    return "?"


def _render_side(pileup, point, fasta):
    active_introns = 0
    ordered = []
    for position, votes in sorted(pileup.items()):
        active_introns += votes.pop("+", 0) - votes.pop("-intron", 0)
        if active_introns:
            votes["_"] += active_introns
        if votes:
            ordered.append((position, votes))
    if not ordered:
        return "", (), ""
    peak = max(sum(votes.values()) for _, votes in ordered)
    if point.direction == "upstream":
        covered = [i for i, (_, votes) in enumerate(ordered) if sum(votes.values()) * 10 > peak]
        ordered = ordered[:covered[-1] + 1]
    else:
        first = next(i for i, (_, votes) in enumerate(ordered) if sum(votes.values()) * 10 >= peak)
        ordered = ordered[max(0, first - 1):]
    spans = []
    coordinates = []
    clipped = []
    previous = None
    splice_open = False
    splice_closed = True
    for position, votes in ordered:
        if previous is not None and position > previous + 1 and not splice_open:
            spans.append("...")
            coordinates.extend((None,) * 3)
        previous = position
        reference = fasta.fetch(point.chrom, position, position + 1).upper()
        allele = _winning_allele(votes, reference)
        if allele in _SPLICE:
            if not splice_open:
                marker = "___" if allele == ">" else "...___"
                spans.append(marker)
                coordinates.extend((None,) * len(marker))
                splice_closed = False
            if allele == "<":
                splice_closed = True
            splice_open = True
            continue
        if not splice_closed:
            spans.append("...")
            coordinates.extend((None,) * 3)
        splice_open, splice_closed = False, True
        if len(allele) > 1:
            base = allele[-1]
            allele = f"[{allele[:-1].lower()}]{base if base == reference else base.lower()}"
        elif allele != reference and reference != "N":
            allele = allele.lower()
        if (position < point.position if point.direction == "upstream" else position > point.position):
            clipped.append(allele)
        else:
            spans.append(allele)
            coordinates.extend((None,) * (len(allele) - 1))
            coordinates.append(position)
    return "".join(spans), tuple(coordinates), "".join(clipped)


def _simplify(sequence, coordinates):
    cursor = 0
    while (first := sequence.find("...", cursor)) >= 0:
        second = sequence.find("...", first + 3)
        cursor = first + 3
        if second >= 0 and second - cursor < 10 and "|" not in sequence[cursor:second]:
            sequence = sequence[:cursor] + sequence[second + 3:]
            coordinates = coordinates[:cursor] + coordinates[second + 3:]
            cursor = first
    rules = (("...___|", "|"), ("|___...", "|"), ("___|", "...|"), ("|___", "|..."),
             ("______", "___"), ("___...___", "___"), ("...___...", "..."), ("......", "..."))
    # Each substitution can expose a higher-priority pattern.
    while True:
        for pattern, replacement in rules:
            start = sequence.find(pattern)
            if start >= 0:
                sequence = sequence[:start] + replacement + sequence[start + len(pattern):]
                coordinates = coordinates[:start] + coordinates[start + len(pattern) - len(replacement):]
                break
        else:
            break
    while sequence.startswith(("...", "___")):
        sequence, coordinates = sequence[3:], coordinates[3:]
    while sequence.endswith(("...", "___")):
        sequence, coordinates = sequence[:-3], coordinates[:-3]
    if sequence in ("", "|", "...|", "|...", "...|..."):
        return ".", (None,)
    return sequence.replace("N", "?").replace("n", "?"), coordinates


def assemble_consensus(fasta, points, groups, *, ignored=(), max_breakpoint_shift=5, max_tandem_length=100):
    """Build a donor-first consensus from named read groups and two fixed breakpoints."""
    fragments = {}
    for name, reads in groups.items():
        if name not in ignored and (fragment := fragment_from_reads(
            reads, points, fasta=fasta, max_breakpoint_shift=max_breakpoint_shift, max_tandem_length=max_tandem_length,
        )) is not None:
            fragments[name] = fragment
    return assemble_fragment_consensus(fasta, points, fragments)


def _junction_sequence(pieces, coordinates):
    # After orienting the arms, a run of lowercase mismatches adjacent to
    # either breakpoint belongs between the delimiters. A fully lowercase
    # arm has no reference anchor and does not get a second delimiter.
    left, right = pieces
    a, b = coordinates
    first, last = left.rstrip("acgt"), right.lstrip("acgt")
    n = len(left) - len(first) if first else 0
    m = len(right) - len(last) if last else 0
    if n:
        left = first + "|" + left[-n:]
        a = a[:-n] + (None,) * (n + 1)
    if m:
        right = right[:m] + "|" + last
        b = (None,) * (m + 1) + b[m:]
    separator = "" if n and m else "|"
    return left + separator + right, a + (None,) * len(separator) + b


def assemble_fragment_consensus(fasta, points, fragments, *, ignored=(), first_genomic_side=0,
                                donor_reverse=None, ordered_names=None):
    """Assemble already projected fragments, omitting any supplied duplicate names."""
    piles = [defaultdict(Counter), defaultdict(Counter)]
    split_names = set()
    mate_names = set()
    insert_sizes = Counter()
    winning_size = 0

    def add(side, alignment, include_clip=False):
        if alignment is not None and alignment.chrom == points[side].chrom:
            for position, allele in _observations(alignment, include_clip):
                if position >= 0:
                    piles[side][position][allele] += 1

    # Repeated ITD list entries add multiple pileup observations. The set
    # of physical names reported with the consensus remains unique.
    for name in (fragments if ordered_names is None else ordered_names):
        if name in ignored or name not in fragments:
            continue
        fragment = fragments[name]
        primary, mate, supplementary = fragment.primary, fragment.mate, fragment.supplementary
        if supplementary is not None:
            split_names.add(name)
            side = _match_side(primary, points)
            if side is None:
                continue
            if _junction_edge(primary) == _point_key(points[side]):
                add(side, primary, True)
            add(side, mate)
            if _junction_edge(supplementary, True) == _point_key(points[1 - side]):
                add(1 - side, supplementary)
            size = primary.clip(not primary.reverse) + supplementary.clip(supplementary.reverse) - len(primary.sequence)
            if size >= 0:
                insert_sizes[size] += 1
                if insert_sizes[size] > insert_sizes[winning_size]:
                    winning_size = size
        else:
            used = False
            for side, point in enumerate(points):
                for alignment in (primary, mate):
                    if alignment is not None and _proximal_mate(alignment, point):
                        add(side, alignment)
                        used = True
            if used:
                mate_names.add(name)
    sides = [_render_side(pile, point, fasta) for point, pile in zip(points, piles, strict=True)]
    # The fixed report orders the points as 5' donor and 3' acceptor.
    pieces, coordinates = [], []
    for i, ((sequence, coords, _), point) in enumerate(zip(sides, points, strict=True)):
        reverse = (point.direction == "upstream") == (i == 0)
        if i == 0 and donor_reverse is not None:
            reverse = donor_reverse
        if reverse:
            sequence = _reverse_complement(sequence)
            coords = coords[::-1]
        if not split_names:
            sequence, coords = ((sequence + "...", coords + (None,) * 3) if i == 0
                                else ("..." + sequence, (None,) * 3 + coords))
        pieces.append(sequence)
        coordinates.append(coords)
    size = winning_size
    if size:
        for i in (first_genomic_side, 1 - first_genomic_side):
            clipped = sides[i][2]
            if len(clipped) >= size:
                upstream = points[i].direction == "upstream"
                junction = clipped[-size:] if upstream else clipped[:size]
                if (donor_reverse if i == 0 and donor_reverse is not None else upstream == (i == 0)):
                    junction = _reverse_complement(junction)
                if i == 0:
                    pieces[i] += junction.lower()
                    coordinates[i] += (None,) * size
                else:
                    pieces[i] = junction.lower() + pieces[i]
                    coordinates[i] = (None,) * size + coordinates[i]
                break
    sequence, coords = _simplify(*_junction_sequence(pieces, coordinates))
    return Consensus(sequence, coords, frozenset(split_names), frozenset(mate_names))


def _coding_intervals(transcript, *, for_phase=False):
    """The reference can resume after a noncoding exon, the phase walk cannot."""
    blocks = sorted(((lo, hi) for lo, hi, _ in transcript.cds if hi > lo), reverse=transcript.reverse)
    if not transcript.exons:
        return blocks
    intervals = []
    for begin, end in sorted(transcript.exons, reverse=transcript.reverse):
        coding = [(max(begin, lo), min(end, hi)) for lo, hi in blocks if lo < end and begin < hi]
        if coding:
            intervals.extend(coding)
        elif for_phase and intervals:
            break
    return intervals


def _translation_bases(consensus, donor):
    sequence, coordinates = consensus.sequence, consensus.coordinates
    if not donor.cds or "|" not in sequence or "...|" in sequence or "|..." in sequence:
        return None
    left, right = sequence.index("|"), sequence.rindex("|")
    start = sequence.rfind("...", 0, left)
    if start < 0:
        start = 0
    else:
        while start < left and coordinates[start] is None:
            start += 1
    stop = sequence.find("...", right + 1)
    stop = stop - 1 if stop >= 0 else len(sequence) - 1
    if start >= left or stop <= start:
        return None
    intervals = _coding_intervals(donor, for_phase=True)
    # Search in transcript order. Control characters and insertions lack a
    # genomic position and do not count when walking the phase backwards.
    previous = 0
    for lo, hi in intervals:
        for i in range(start, left):
            pos = coordinates[i]
            if pos is None or not lo <= pos < hi:
                continue
            phase = previous + (hi - 1 - pos if donor.reverse else pos - lo)
            observed = sum(x is not None for x in coordinates[start:i])
            start += (observed - phase) % 3
            first = intervals[0][1] - 1 if donor.reverse else intervals[0][0]
            while start < stop:
                pos = coordinates[start]
                if pos is not None and (pos <= first if donor.reverse else pos >= first):
                    break
                start += 1
            return start, stop, left, right
        previous += hi - lo
    return None


def _triplet(codon):
    codon = codon.upper()
    if codon[:2] in {"GC", "GG", "CT", "CC", "CG", "TC", "AC", "GT"}:
        return CODE[codon[:2] + "A"]
    return CODE.get(codon, "?")


def _peptide_frame(peptide):
    if not peptide or peptide == "." or peptide.endswith("|"):
        return "."
    before, _, after = peptide.rpartition("|")
    start, stop, tail = before.rpartition("*")
    def known(sequence):
        return any("A" <= aa <= "Z" for aa in sequence)
    if stop and ("M" not in tail.upper() or known(start) and not known(tail)):
        return "stop-codon"
    return "in-frame" if known(tail) and known(after) else "out-of-frame"


def _translate_junction(consensus, donor, references=(None, None)):
    """Track the two donor/acceptor base counts through markers and codons."""
    anchored = _translation_bases(consensus, donor)
    if anchored is None:
        return None
    start, stop, left, right = anchored
    peptide, codon = [], ""
    five = three = 0
    for i in range(start, stop):
        base = consensus.sequence[i]
        if base.upper() in _BASES:
            if not codon:
                five = three = 0
            five += i < left
            three += i > right
            codon += base
        if len(codon) == 3:
            amino = _triplet(codon)
            reference = references[int(i >= left)]
            if (five != 3 and three != 3 or reference is None
                    or reference.get(consensus.coordinates[i]) != amino):
                amino = amino.lower()
            peptide.append(amino)
            codon = ""
            if three >= 2 and amino == "*":
                return "".join(peptide), True
        # Evaluate both delimiter rules even on control characters.
        donor_bar = (i == left - 1 and len(codon) <= 1) or (five == 2 and not codon)
        acceptor_bar = right > left + 1 and ((i == right - 1 and len(codon) <= 1) or (three == 1 and not codon))
        if (donor_bar or acceptor_bar) and (not peptide or peptide[-1] != "|"):
            peptide.append("|")
    return ("".join(peptide), False) if peptide else None


def _protein_fields(peptide, stopped):
    junction = peptide.find("|")
    protein = peptide.replace("|", "").upper()
    if stopped:
        protein = protein[:-1]
    return protein, junction if junction >= 0 else len(protein), stopped


def translate_consensus(consensus, donor):
    """Return the unmarked translation for consumers requiring a peptide on both sides."""
    result = _translate_junction(consensus, donor)
    if result is None or "|" not in result[0] or result[0].endswith("|"):
        return None
    return _protein_fields(*result)


def _coding_reference(fasta, transcript):
    if transcript is None or not (intervals := _coding_intervals(transcript)):
        return None
    low, high = intervals[0]
    start = high - 3 if transcript.reverse else low
    if start < 0:
        return None
    first = fasta.fetch(transcript.chrom, start, start + 3).upper()
    if (_reverse_complement(first) if transcript.reverse else first) != "ATG":
        return None
    reference, triplet = {}, ""
    for lo, hi in intervals:
        bases = fasta.fetch(transcript.chrom, lo, hi).upper()
        if transcript.reverse:
            bases = _reverse_complement(bases)
        for offset, base in enumerate(bases):
            triplet += base
            if len(triplet) == 3:
                coordinate = hi - 1 - offset if transcript.reverse else lo + offset
                reference[coordinate] = _triplet(triplet)
                triplet = ""
    return reference


def _reference_translation(fasta, donor, acceptor, consensus):
    left = _coding_reference(fasta, donor)
    if left is None:
        return None
    right = None
    if acceptor is not None and "|" in consensus.sequence:
        begin = consensus.sequence.rindex("|") + 1
        end = consensus.sequence.find("...", begin)
        arm = consensus.coordinates[begin:end if end >= 0 else None]
        if any(pos is not None and lo <= pos < hi
               for lo, hi in _coding_intervals(acceptor, for_phase=True) for pos in arm):
            right = _coding_reference(fasta, acceptor)
    return _translate_junction(consensus, donor, (left, right))


def consensus_protein(fasta, points, donor, acceptor, consensus):
    """Translate an assembled donor-first fusion and assign its reading frame."""
    if donor is None or donor.chrom != points[0].chrom or (points[0].direction == "upstream") != donor.reverse:
        return None
    if hasattr(fasta, "references") and any(p.chrom not in fasta.references for p in points):
        return None
    if (acceptor is not None and (acceptor.chrom != points[1].chrom
            or (points[1].direction == "downstream") != acceptor.reverse)):
        acceptor = None
    translated = _reference_translation(fasta, donor, acceptor, consensus)
    if translated is None:
        return None
    peptide, stopped = translated
    protein, junction, stop = _protein_fields(peptide, stopped)
    return protein, junction, _peptide_frame(peptide), stop


def format_consensus_peptide(fasta, donor, acceptor, consensus, result):
    """Retain the original case and junction markers for the public table."""
    if result is None or result[2] == "stop-codon":
        return "."
    translated = _reference_translation(fasta, donor, acceptor, consensus)
    return translated[0] if translated else "."
