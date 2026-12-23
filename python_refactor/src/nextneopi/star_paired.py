"""Window selection and BAM reporting for paired short-read STAR profiles.

Both ordinary mapping and legacy two-segment detection consume exactly the
same retained transcripts. Window order and transcript identity survive until
HI, primary status, and the two chimeric arms have all been determined.
"""
from dataclasses import dataclass, replace

from .star_chimeric import _alignment_row
from .star_stitch import _Candidate, _Window, _COMPLEMENT, _blocks_overlap, retained_windows


@dataclass(frozen=True, slots=True, eq=False)
class _Segment:
    window: _Window
    transcript: _Candidate

    @property
    def start(self):
        # roStart used for ordering is defined using rLength, which does
        # not include an insertion or the inter-mate spacer.
        first = self.transcript.exons[0].q
        if self.window.reverse:
            return len(self.window.query) - first - self.transcript.mapped
        return first

    def extent(self):
        """Inclusive original-read interval, with the spacer removed."""
        exons = self.transcript.exons
        lo, hi = exons[0].q, exons[-1].end - 1
        if self.window.reverse:
            end = len(self.window.query) - 1
            lo, hi = end - hi, end - lo
        spacer = self.window.sizes[0]
        return lo - (lo > spacer), hi - (hi > spacer)

    def orientation(self):
        """Return 0 for a linear alignment, 1/2 for RNA sense/antisense."""
        strand = 0
        for exon in self.transcript.exons:
            if exon.op == 3:
                if not exon.strand or (strand and strand != exon.strand):
                    return None
                strand = exon.strand
        return 3 - strand if strand and self.window.reverse else strand


def _multimap(tables):
    """Select the primary by score then span, retaining allocation order for HI."""
    if not tables:
        return None, ()
    window, entries = min(tables, key=lambda item: item[1][0].key)
    top = entries[0]
    if not top.score:
        return None, ()
    selected = tuple(_Segment(w, t) for w, table in tables for t in table if t.score + 1 >= top.score)
    if len(selected) > 100_000:
        raise ValueError("STAR MAX_N_MULTMAP exceeded")
    return _Segment(window, top), selected


def _unmapped_reason(best, count, width, maximum, max_multi):
    if best is None:
        return "0"
    transcript = best.transcript
    minimum = int(0.66 * width)
    if transcript.score < minimum or transcript.matches < minimum:
        return "1"
    if transcript.edits > maximum or transcript.edits / transcript.mapped > 0.3:
        return "2"
    if count > max_multi:
        return "3"
    return None


def _compete(tables, best, selected, minimum, gap, scoring, *, main_limit=10):
    """ReadAlign_chimericDetectionOld, before rearranging the junction."""
    over_limit = len(selected) > main_limit  # chimMainSegmentMultNmax
    if best is None or (over_limit and len(selected) != 2):
        return None
    primary = best.transcript
    exons = primary.exons
    width = len(best.window.query) - 1
    if primary.mapped < minimum or (exons[0].q < minimum and exons[-1].end + minimum > width + 1):
        return None
    strand = best.orientation()
    if strand is None:
        return None
    start, end = best.extent()
    spacer = best.window.sizes[0]
    winning = runner_up = 0
    partner = None
    for window, table in tables:
        # The main window contributes every alternative, all other windows
        # contribute only their highest ranked transcript.
        local = table[0] is primary
        for candidate in (table[1:] if local else table[:1]):
            other = _Segment(window, candidate)
            other_strand = other.orientation()
            if other_strand is None or (strand and other_strand and strand != other_strand):
                continue
            lo, hi = other.extent()
            overlap = max(0, end - lo + 1 if lo > start else hi - start + 1)
            if min(end - start, hi - lo) <= minimum + overlap:
                continue
            separate = end < spacer <= lo or hi < spacer <= start
            if not separate and (end + gap + 1 < lo or hi + gap + 1 < start):
                continue
            score = primary.score + candidate.score - overlap
            # blocksOverlap compares reference diagonals in genome-wide
            # coordinates, even when the previous winner came from another window.
            shared = (local and partner is not None and partner.window.contig == window.contig
                      and _blocks_overlap(partner.transcript.exons, candidate.exons))
            if score > winning:
                if not shared:
                    runner_up = winning
                partner, winning = other, score
            elif not shared and score > runner_up:
                runner_up = score
    floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    if partner is None or winning < floor or runner_up + scoring.separation >= winning:
        return None
    if over_limit and not any(item.transcript is partner.transcript for item in selected):
        return None
    left, right = (best, partner) if best.start <= partner.start else (partner, best)
    return _junction(left, right, strand or partner.orientation(), scoring, winning, floor)


def _junction(left, right, strand, scoring, winning, floor):
    """Check the two exons facing the breakpoint and rescore the shifted arms."""
    w0, w1 = left.window, right.window
    blocks0, blocks1 = list(left.transcript.exons), list(right.transcript.exons)
    i0, i1 = (0 if w0.reverse else -1), (-1 if w1.reverse else 0)
    a, b = blocks0[i0], blocks1[i1]
    if a.side > b.side:
        return None
    if a.side == b.side:
        if min(a.length, b.length) < scoring.overhang:
            return None
        query = w0.query.translate(_COMPLEMENT)[::-1] if w0.reverse else w0.query
        start = len(query) - a.end if w0.reverse else a.q
        second = len(query) - b.end if w1.reverse else b.q
        stop = second + b.length

        def base0(pos):
            value = w0.base(a.stop - 1 - (pos - start) if w0.reverse else a.g + pos - start)
            return 3 - value if w0.reverse and value < 4 else value

        def base1(pos):
            value = w1.base(b.stop - 1 - (pos - second) if w1.reverse else b.g + pos - second)
            return 3 - value if w1.reverse and value < 4 else value

        # Each side is extrapolated along its facing exon only. Walking
        # across another splice here would change both motif and repeat runs.
        cumulative = 0
        cut = best_score = None
        canonical = False
        pos = start
        while pos < stop - 1:
            if pos - start == w0.sizes[0]:
                pos += 1
            read, x, y = query[pos], base0(pos), base1(pos)
            if max(read, x, y) > 3:  # banGenomicN
                return None
            cumulative += (read == x) - (read == y)
            motif = base0(pos + 1), base0(pos + 2), base1(pos - 1), y
            allowed = ((motif == (2, 3, 0, 2) and strand != 2)
                       or (motif == (1, 3, 0, 1) and strand != 1))
            score = cumulative if allowed else cumulative + scoring.noncanonical_penalty
            if best_score is None or score > best_score or (score == best_score and allowed):
                best_score, cut, canonical = score, pos + 1, allowed
            pos += 1
        if cut is None or (not canonical and winning + 1 + scoring.noncanonical_penalty < floor):
            return None

        def repeat(pos, step):
            for n in range(100):
                if base0(pos) != base1(pos):
                    return n
                pos += step
            return 100

        size0, size1 = cut - start, stop - cut
        if (size0 < scoring.overhang + repeat(cut - 1, -1)
                or size1 < scoring.overhang + repeat(cut, 1)):
            return None
        shift0 = a.length - size0 if w0.reverse else 0
        shift1 = 0 if w1.reverse else b.length - size1
        blocks0[i0] = replace(a, q=a.q + shift0, g=a.g + shift0, length=size0)
        blocks1[i1] = replace(b, q=b.q + shift1, g=b.g + shift1, length=size1)

    if w0.contig == w1.contig and w0.reverse == w1.reverse:
        # The configured alignIntronMax and alignMatesGapMax remain zero.
        # The original unsigned directional distance accepts backward jumps.
        jump = blocks0[i0].g - blocks1[i1].stop if w0.reverse else blocks1[i1].g - blocks0[i0].stop
        if jump == 0:
            return None
    return _Segment(w0, w0.rescore(blocks0)), _Segment(w1, w1.rescore(blocks1))


def _bam_integer(name, value):
    # bamAttrArrayWriteInt skips the most negative value of each narrow type.
    if value < 0:
        kind = "c" if value >= -127 else "s" if value >= -32767 else "i"
    else:
        kind = "C" if value <= 255 else "S" if value <= 65535 else "I"
    return name, value, kind


def _mapping_tags(count, ordinal, score, edits):
    return (_bam_integer("NH", count), _bam_integer("HI", ordinal),
            _bam_integer("AS", score), _bam_integer("nM", edits))


def _mapped_rows(bam, name, reads, segment, hits, *, with_nm, count=1, ordinal=1, primary=True,
                 supplementary=False, other=None):
    """Emit one transcript in exon order, preserving paired AS and nM."""
    index = segment.window.index
    transcript = segment.transcript
    first = transcript.exons[0].side
    for side in (first, 1 - first):
        hit = hits[side]
        if hit is None:
            continue
        mate = hits[1 - side] if transcript.paired else other
        row = _alignment_row(index, bam.header, name, reads[side], hit, mate, side, first_read=reads[0],
                             supplementary=supplementary, with_tags=False)
        if transcript.paired:
            row.flag |= 0x2
            row.template_length = transcript.span if side == first else -transcript.span
        if not primary and not supplementary:
            row.flag |= 0x100
        row.mapping_quality = (0, 255, 3, 1, 1)[count] if count < 5 else 0
        row.set_tags(_mapping_tags(count, ordinal, transcript.score, transcript.edits))
        if with_nm:
            row.set_tag(*_bam_integer("NM", _mate_nm(segment, side)))
        yield side, row


def _report_chimera(bam, name, reads, arms, placement):
    """ReadAlign_chimericDetectionOldOutput, WithinBAM SoftClip."""
    a, b = (arm.transcript for arm in arms)
    if a.paired or b.paired:
        representative = 0 if a.paired else 1
    elif a.exons[0].side != b.exons[0].side:
        representative = None  # Separate mates, both primary and TLEN zero.
    else:
        representative = 0 if a.score > b.score else 1
    hits = [arm.window.placements(arm.transcript, placement) for arm in arms]
    rows = []
    linked = []
    for i, arm in enumerate(arms):
        side = arm.transcript.exons[0].side
        supplementary = representative is not None and representative != i
        other = hits[1 - i][1 - side]
        for mate, row in _mapped_rows(bam, name, reads, arm, hits[i], with_nm=True,
                                      supplementary=supplementary, other=other):
            if representative is not None and hits[1 - i][mate] is not None:
                linked.append(row)
            rows.append(row)
    if representative is not None:
        left, right = linked
        for row, other in ((left, right), (right, left)):
            orientation = "-" if other.is_reverse else "+"
            row.set_tag("SA", f"{other.reference_name},{other.reference_start + 1},{orientation},"
                              f"{other.cigarstring},{other.mapping_quality},{other.get_tag('NM')};")
    write = getattr(bam, "write_chimeric", bam.write)
    for row in rows:
        write(row)


def _unmapped(bam, index, name, reads, side, reason, best, mate=None):
    row = _alignment_row(index, bam.header, name, reads[side], None, mate, side,
                         first_read=reads[0], with_tags=False)
    row.reference_id = row.reference_start = -1
    score, edits = (best.transcript.score, best.transcript.edits) if best is not None else (0, 0)
    row.set_tags((*_mapping_tags(0, 0, score, edits), ("uT", reason, "A")))
    bam.write(row)


def write_paired_windows(index, bam, name, reads, bases, maximum, limits, windows, pieces, placement, *,
                         segment_min, read_gap, scoring):
    """Run the short-read paired path. Return whether an ordinary pair was written."""
    chimeric = scoring is not None
    width = sum(map(len, bases))
    maximum = min(maximum, width)
    tables = [(window, table) for _, window, table in retained_windows(
        index, bases, maximum, limits, windows, pieces, chimeric=chimeric)]
    best, selected = _multimap(tables)
    reason = _unmapped_reason(best, len(selected), width, maximum, 1 if chimeric else 10)
    stats = getattr(bam, "stats", None)
    if stats is not None:
        stats.read(width, reason)
    # oneRead runs detection even if mappedFilter rejected the ordinary
    # transcript. An accepted WithinBAM chimera replaces ordinary output.
    if chimeric:
        arms = _compete(tables, best, selected, segment_min, read_gap, scoring)
        if arms is not None:
            if stats is not None:
                stats["chimeric"] += 1
            _report_chimera(bam, name, reads, arms, placement)
            return False
    # outputAlignments counts both wholly unmapped reads and primary
    # transcripts with a missing mate, independently of outSAMunmapped.
    if stats is not None and (reason is not None or not best.transcript.paired):
        stats["unmapped_all"] += 1
    if reason is not None:
        if chimeric:
            for side in (0, 1):
                _unmapped(bam, index, name, reads, side, reason, best)
        return False
    if stats is not None:
        if len(selected) == 1:
            stats.transcript(best.transcript, width + 1)
        else:
            stats["multiple"] += 1
    for ordinal, segment in enumerate(selected, 1):
        hits = segment.window.placements(segment.transcript, placement)
        primary = segment.transcript is best.transcript
        if hasattr(bam, "record_transcript"):
            bam.record_transcript(segment.window, segment.transcript, len(selected))
        for _, row in _mapped_rows(bam, name, reads, segment, hits, with_nm=chimeric, count=len(selected),
                                   ordinal=ordinal, primary=primary):
            bam.write(row)
        if chimeric and primary and not segment.transcript.paired:
            mapped = segment.transcript.exons[0].side
            _unmapped(bam, index, name, reads, 1 - mapped, "4", best, hits[mapped])
    return best.transcript.paired


def _mate_nm(segment, side):
    """Count edits on one arm as in ReadAlign::samAttrNM_MD, before BAM encoding."""
    window = segment.window
    distance = 0
    previous = None
    for exon in segment.transcript.exons:
        if exon.side != side:
            continue
        if previous is not None:
            # The incoming canonSJ category determines which gap contributes
            # to NM, even if the CIGAR contains two operations at this boundary.
            if exon.op == 2:
                distance += exon.g - previous.stop
            elif exon.op == 1:
                distance += exon.q - previous.end
        query = window.query[exon.q:exon.end]
        reference = window.genome[window.origin + exon.g:window.origin + exon.stop]
        if query == reference:
            distance += query.count(4)
        else:
            distance += sum(a != b or a == 4 for a, b in zip(query, reference, strict=True))
        previous = exon
    return distance
