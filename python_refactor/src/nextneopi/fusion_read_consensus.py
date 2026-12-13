"""Assemble an RNA fusion from the alignments of its supporting fragments."""

from collections import Counter, defaultdict
from dataclasses import dataclass, replace
import re

from .coding_sequence import COMPLEMENT, translate


_REVERSE_COMPLEMENT = {**COMPLEMENT, **str.maketrans("acgtn[]", "tgcan][")}
_MATCH = frozenset((0, 7, 8))
_REFERENCE = _MATCH | {2, 3}
_QUERY = _MATCH | {1, 4, 5}
_SPLICE = frozenset(("<", ">", "_"))
_BASES = frozenset("ACGTN?")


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
    if clip[0] not in (4, 5) or matches[0] not in _MATCH or matches[1] - trim < 10:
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


def fragment_from_reads(reads, points, *, fasta=None, max_breakpoint_shift=5, max_tandem_length=100):
    """Recover the chimeric alignment, an intron split, or a discordant pair."""
    primaries = {read.is_read1: _from_bam(read) for read in reads
                 if not (read.is_unmapped or read.is_secondary or read.is_supplementary)
                 and read.query_sequence and read.cigartuples}
    supplementary = []
    for read in reads:
        primary = primaries.get(read.is_read1)
        if not read.is_supplementary or read.is_unmapped or read.is_secondary or primary is None:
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
                                max_breakpoint_shift=5, max_tandem_length=100):
    """Select support for a fixed junction from a caller-supplied BAM region.

    Bounds are the two partner genes' half-open intervals, in donor and acceptor
    order. A distal pair can support distinct genes even when only one arm is
    close enough to contribute bases to the pileup.
    """
    selected = {}
    for name, reads in groups.items():
        fragment = fragment_from_reads(reads, points, fasta=fasta, max_breakpoint_shift=max_breakpoint_shift,
                                       max_tandem_length=max_tandem_length)
        if fragment is None:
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
    query = 0
    position = alignment.start
    insertion = ""
    for index, (op, length) in enumerate(alignment.cigar):
        if op in _MATCH or (op == 4 and include_junction_clip and
                            index == (len(alignment.cigar) - 1 if alignment.reverse else 0)):
            if op == 4 and not alignment.reverse:
                position -= length
            for base in alignment.sequence[query:query + length]:
                yield position, insertion + base
                insertion = ""
                position += 1
        elif op == 1:
            insertion += alignment.sequence[query:query + length]
        elif op == 2:
            for coordinate in range(position, position + length):
                yield coordinate, "-"
        elif op == 3:
            yield position, ">"
            yield position + length - 1, "<"
            if length > 2:
                yield position + 1, "+"
                yield position + length - 1, "-intron"
        if op in _QUERY:
            query += length
        if op in (2, 3):
            position += length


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
    rules = ((r"\.\.\.[^|]{0,9}?\.\.\.", "..."), (r"\.\.\.___\|", "|"), (r"\|___\.\.\.", "|"),
             (r"___\|", "...|"), (r"\|___", "|..."), ("______", "___"),
             (r"___\.\.\.___", "___"), (r"\.\.\.___\.\.\.", "..."), (r"\.\.\.\.\.\.", "..."))
    for pattern, replacement in rules:
        while match := re.search(pattern, sequence):
            start, stop = match.span()
            sequence = sequence[:start] + replacement + sequence[stop:]
            coordinates = coordinates[:start] + (None,) * len(replacement) + coordinates[stop:]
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


def assemble_fragment_consensus(fasta, points, fragments, *, ignored=()):
    """Assemble already projected fragments, omitting any supplied duplicate names."""
    piles = [defaultdict(Counter), defaultdict(Counter)]
    split_names = set()
    mate_names = set()
    insert_sizes = Counter()

    def add(side, alignment, include_clip=False):
        if alignment is not None and alignment.chrom == points[side].chrom:
            for position, allele in _observations(alignment, include_clip):
                if position >= 0:
                    piles[side][position][allele] += 1

    for name, fragment in fragments.items():
        if name in ignored:
            continue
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
        if (point.direction == "upstream") == (i == 0):
            sequence = _reverse_complement(sequence)
            coords = coords[::-1]
        if not split_names:
            sequence, coords = ((sequence + "...", coords + (None,) * 3) if i == 0
                                else ("..." + sequence, (None,) * 3 + coords))
        pieces.append(sequence)
        coordinates.append(coords)
    junction = "|"
    size = insert_sizes.most_common(1)[0][0] if insert_sizes else 0
    if size:
        for i, (_, _, clipped) in enumerate(sides):
            if len(clipped) >= size:
                upstream = points[i].direction == "upstream"
                junction = clipped[-size:] if upstream else clipped[:size]
                if upstream == (i == 0):
                    junction = _reverse_complement(junction)
                junction = f"|{junction.lower()}|"
                break
    sequence, coords = _simplify(junction.join(pieces),
                                 coordinates[0] + (None,) * len(junction) + coordinates[1])
    return Consensus(sequence, coords, frozenset(split_names), frozenset(mate_names))


def _translation_bases(consensus, donor):
    if donor.coding_bounds is None or "|" not in consensus.sequence:
        return None
    sequence, coordinates = consensus.sequence, consensus.coordinates
    left, right = sequence.index("|"), sequence.rindex("|")
    start = sequence.rfind("...", 0, left)
    start = start + 3 if start >= 0 else 0
    stop = sequence.find("...", right + 1)
    stop = stop - 1 if stop >= 0 else len(sequence) - 1
    if start >= left or stop <= right:
        return None
    coding_start, coding_end = donor.coding_bounds
    base_indices = [i for i in range(start, stop) if sequence[i].upper() in _BASES]
    previous_bases = 0
    first_codon = None
    for index in base_indices:
        if index >= left:
            break
        offset = donor.offset(coordinates[index]) if coordinates[index] is not None else None
        if offset is not None and coding_start <= offset < coding_end:
            phase = (offset - coding_start) % 3
            first_codon = max(0, previous_bases - (offset - coding_start), (previous_bases - phase) % 3)
            break
        previous_bases += 1
    if first_codon is None:
        return None
    return base_indices[first_codon:], left, right


def translate_consensus(consensus, donor):
    """Anchor the donor phase to matching genomic positions and translate the observed junction."""
    anchored = _translation_bases(consensus, donor)
    if anchored is None:
        return None
    indices, left, _ = anchored
    dna = "".join(consensus.sequence[i].upper().replace("?", "N") for i in indices)
    junction = (sum(i < left for i in indices) + 1) // 3
    protein, termination, _ = translate(dna).partition("*")
    return (protein, junction, bool(termination)) if len(protein) > junction else None


def _coding_reference(fasta, transcript):
    if transcript is None or (bounds := transcript.coding_bounds) is None:
        return None
    cdna = "".join(transcript.orient(fasta.fetch(transcript.chrom, lo, hi).upper())
                   for lo, hi in transcript.exons)
    start, stop = bounds
    return (cdna, start, stop) if cdna[start:start + 3] == "ATG" else None


def _phase_match(reference, transcript, codons, coordinates):
    if reference is None:
        return False
    cdna, coding_start, coding_stop = reference
    for amino_acid, indices in codons:
        if any(coordinates[i] is None for i in indices):
            continue
        offsets = tuple(transcript.offset(coordinates[i]) for i in indices)
        a, b, c = offsets
        if None not in offsets and b == a + 1 and c == a + 2 and coding_start <= a < coding_stop:
            if (a - coding_start) % 3 == 0 and translate(cdna[a:a + 3]) == amino_acid:
                return True
    return False



def consensus_protein(fasta, points, donor, acceptor, consensus):
    """Translate an assembled donor-first fusion and assign its reading frame."""
    if donor is None or donor.chrom != points[0].chrom or (points[0].direction == "upstream") != donor.reverse:
        return None
    donor_reference = _coding_reference(fasta, donor)
    if donor_reference is None or not consensus.split_fragments:
        return None
    translated = translate_consensus(consensus, donor)
    if translated is None:
        return None
    protein, junction, stop = translated
    indices, left, right = _translation_bases(consensus, donor)
    triples = zip(indices[0::3], indices[1::3], indices[2::3])
    codons = tuple(zip(protein, triples))
    frame = "out-of-frame"
    if (acceptor is not None and acceptor.chrom == points[1].chrom
            and (points[1].direction == "downstream") == acceptor.reverse
            and _phase_match(donor_reference, donor, ((aa, codon) for aa, codon in codons if codon[-1] < left),
                             consensus.coordinates)
            and _phase_match(_coding_reference(fasta, acceptor), acceptor,
                             ((aa, codon) for aa, codon in codons if codon[0] > right), consensus.coordinates)):
        frame = "in-frame"
    return protein, junction, frame, stop


def format_consensus_peptide(fasta, donor, acceptor, consensus, result):
    """Mark the fusion junction and distinguish amino acids absent from the reference."""
    if result is None:
        return "."
    protein, junction, _, stopped = result
    indices, left, right = _translation_bases(consensus, donor)
    models = donor, acceptor
    references = tuple(_coding_reference(fasta, model) for model in models)
    peptide = []
    codons = zip(indices[0::3], indices[1::3], indices[2::3])
    for amino, positions in zip(protein + ("*" if stopped else ""), codons):
        side = int(positions[-1] > right)
        model, reference = models[side], references[side]
        coordinate = consensus.coordinates[positions[-1]]
        offset = model.offset(coordinate) if reference is not None and coordinate is not None else None
        on_one_side = positions[0] > right if side else positions[-1] < left
        same_amino = False
        if on_one_side and offset is not None:
            cdna, start, stop = reference
            if start + 2 <= offset < stop and (offset - start) % 3 == 2:
                same_amino = translate(cdna[offset - 2:offset + 1]) == amino
        peptide.append(amino if same_amino else amino.lower())

    if left != right:
        acceptor_boundary = (sum(i < right for i in indices) + 1) // 3
        if acceptor_boundary > junction:
            peptide.insert(acceptor_boundary, "|")
    peptide.insert(junction, "|")
    return "".join(peptide)
