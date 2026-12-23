"""Short-read STAR window recursion for the paired expression and fusion profiles.

Exons use half-open coordinates on the positive reference and on the oriented
two-mate query. The query includes one spacer between the two sequences.
"""
from dataclasses import dataclass, replace
from math import ceil, log2

from .star_junction_index import _MOTIF

try:
    from . import _star_stitch_array as _numeric
    from ._star_window_array import enumerate_window
except ImportError:
    _numeric = None

_MAX_EXONS = 20
_PAIRED_QUERY_MAX = 650  # IncludeDefine.h, short reads including the spacer
_PER_WINDOW = 100
_PER_READ = 10_000
_MOTIF_PENALTY = (-8, 0, 0, -4, -4, -8, -8)
_COMPLEMENT = bytes.maketrans(bytes(range(4)), bytes(reversed(range(4))))


@dataclass(frozen=True, slots=True)
class _Exon:
    q: int
    g: int
    length: int
    side: int
    junction: tuple | None = None
    # Information about the transition into this exon. 0 is a mate boundary.
    op: int = 0
    bonus: int = 0
    strand: int = 0
    annotated: bool = False
    left_shift: int = 0
    right_shift: int = 0
    edits: int = 0
    neutral: int = 0
    # An insertion between overlapping genomic seeds subtracts the overlap
    # from Score, but stitchAlignToTranscript counts all of seed B in nMatch.
    overlap_credit: int = 0
    motif: int = 0  # canonSJ for an incoming splice, independent of annotation strand
    # In the general stitching branch nDel is updated from the genomic gap
    # length even if a short annotated junction is ultimately reported as N.
    short_annotated_gap: bool = False

    @property
    def matches(self):
        return self.length - self.neutral - self.edits + self.overlap_credit

    @property
    def end(self):
        return self.q + self.length

    @property
    def stop(self):
        return self.g + self.length

    def resized(self, q, g, length, extra_edits=0, extra_neutral=0):
        """Copy an exon at a new boundary without inspecting fields on each recursive step."""
        return _Exon(q, g, length, self.side, self.junction, self.op, self.bonus, self.strand,
                     self.annotated, self.left_shift, self.right_shift, self.edits + extra_edits,
                     self.neutral + extra_neutral, self.overlap_credit, self.motif, self.short_annotated_gap)


@dataclass(frozen=True, slots=True)
class _Candidate:
    score: int
    span: int
    exons: tuple
    mapped: int

    @property
    def key(self):
        return -self.score, self.span

    @property
    def edits(self):
        return sum(e.edits for e in self.exons)

    @property
    def matches(self):
        return sum(e.matches for e in self.exons)

    @property
    def paired(self):
        return self.exons[0].side != self.exons[-1].side


def _blocks_overlap(first, second):
    """Count query positions placed at identical genomic coordinates."""
    i = j = total = 0
    n, m = len(first), len(second)
    while i < n and j < m:
        a, b = first[i], second[j]
        end_a, end_b = a.q + a.length, b.q + b.length
        if end_a <= b.q:
            i += 1
        elif end_b <= a.q:
            j += 1
        else:
            if a.g - a.q == b.g - b.q:
                total += min(end_a, end_b) - max(a.q, b.q)
            if end_a <= end_b:
                i += 1
            if end_b <= end_a:
                j += 1
    return total


def _covers(outer, inner):
    """Test full diagonal coverage of ordered, disjoint query blocks.

    Subset eviction never needs a partial overlap count. Reject on the
    first uncovered base, allowing an exon to span adjacent outer blocks.
    """
    if outer[0].q > inner[0].q or outer[-1].end < inner[-1].end:
        return False
    i = 0
    for exon in inner:
        pos, stop = exon.q, exon.q + exon.length
        while pos < stop:
            other = outer[i]
            end = other.q + other.length
            if end <= pos:
                i += 1
                continue
            if other.q > pos or other.g - other.q != exon.g - exon.q:
                return False
            pos = end
    return True


def _record_candidate(table, candidate, best_by_mate, chimeric, limit):
    """Implement short-read insertion, subset eviction and stable ranking."""
    exons = candidate.exons
    single = exons[0].side == exons[-1].side
    side = exons[0].side
    if single:
        best_by_mate[side] = max(best_by_mate[side], candidate.score)
    if (not chimeric and table and candidate.score + 1 < table[0].score
            and (not single or candidate.score + 1 < best_by_mate[side])):
        return
    i = 0
    while i < len(table):
        previous = table[i]
        # Equal-length mutual coverage follows the first branch when the
        # new score is lower. Strict subsets cannot cover the larger set.
        if candidate.mapped <= previous.mapped and candidate.score < previous.score:
            if _covers(previous.exons, exons):
                return
        elif previous.mapped <= candidate.mapped and _covers(exons, previous.exons):
            del table[i]
            continue
        i += 1
    position = len(table)
    for i, previous in enumerate(table):
        if (candidate.score > previous.score
                or (candidate.score == previous.score and candidate.span < previous.span)):
            position = i
            break
    table.insert(position, candidate)
    if len(table) > limit:
        table.pop()


class _Window:
    def __init__(self, index, contig, reverse, bases, maximum, limits):
        self.index = index
        self.contig = contig
        self.reverse = reverse
        self.origin = index.chromosome_offsets[contig]
        self.length = index.lengths[contig]
        self.genome = index.genome
        self.sizes = tuple(map(len, bases))
        forward = int(reverse)
        self.offsets = (len(bases[1]) + 1, 0) if reverse else (0, len(bases[0]) + 1)
        self.query = bases[forward] + b'\x05' + bases[1 - forward].translate(_COMPLEMENT)[::-1]
        self.maximum = maximum
        self.limits = limits
        self.numeric = _numeric is not None and bool(getattr(index, "_index_arrays", None))

    def base(self, pos):
        if 0 <= pos < self.length:
            return self.genome[self.origin + pos]
        return 5

    def motif(self, donor, acceptor):
        if donor < 0 or acceptor > self.length or acceptor <= donor:
            return 0
        left, right = self.origin + donor, self.origin + acceptor
        return _MOTIF.get((bytes(self.genome[left:left + 2]), bytes(self.genome[right - 2:right])), 0)

    def annotated_motif(self, donor, acceptor):
        # Preserve the database value, including zero. Older in-memory
        # indices may only expose strand and coordinates.
        key = self.origin + donor, self.origin + acceptor
        motif = getattr(self.index, 'junction_motifs', {}).get(key)
        return self.motif(donor, acceptor) if motif is None else motif

    def annotation(self, donor, acceptor, *, indexed=False):
        """Retrieve database strand and repeat offsets for the selected boundary."""
        key = self.origin + donor, self.origin + acceptor
        shifts = getattr(self.index, 'junction_repeats', {})
        if not indexed:
            shifted = getattr(self.index, 'junction_left_edges', {}).get(key)
            if shifted is not None:
                key = shifted
            elif shifts.get(key, (0, 0))[0] and not self.annotated_motif(donor, acceptor):
                # The suffix index projects a noncanonical SJ at its actual
                # coordinates. The general stitch lookup uses the stored,
                # left-flushed sjdbStart/sjdbEnd instead (Genome.cpp:499-513).
                return None
        strands = getattr(self.index, 'junction_strands', {})
        if not indexed and key not in strands:
            return None
        left, right = shifts.get(key, (0, 0))
        return key[0] - self.origin, strands.get(key, 0), left, right

    def extend(self, exon, end, previous, used, room=None):
        """Return the longest strict improvement within both mismatch budgets."""
        step = 1 if end else -1
        q, g = (exon.end, exon.stop) if end else (exon.q - 1, exon.g - 1)
        length = len(self.query) - q if end else q + 1
        # extendAlign uses its requested L, even when a spacer will end the
        # scan earlier. This is distinct from the gate for a new best score.
        requested = length if room is None else room
        if not length or not requested or self.query[q] == 5:
            return exon
        if self.numeric:
            best, distance, best_edits = _numeric.extension(
                self.query, self.index._index_arrays[0], self.origin, self.length,
                q, g, step, requested, previous, used, self.maximum)
        else:
            best, distance, best_edits = self._extension(q, g, step, length, requested, previous, used)
        if not distance:
            return exon
        shift = 0 if end else distance
        return exon.resized(exon.q - shift, exon.g - shift, exon.length + distance,
                            best_edits, distance - best - 2 * best_edits)

    def _extension(self, q, g, step, length, requested, previous, used):
        ceiling = min(self.maximum, 0.3 * (previous + requested))
        edits = score = best = distance = best_edits = 0
        for i in range(min(length, requested)):
            read, ref = self.query[q + step * i], self.base(g + step * i)
            if read == 5 or ref == 5:
                break
            if read == 4 or ref == 4:
                continue
            if read != ref:
                if used + edits >= ceiling:
                    break
                edits += 1
                score -= 1
            else:
                score += 1
                if score > best and used + edits <= min(self.maximum, 0.3 * (previous + i + 1)):
                    best, distance, best_edits = score, i + 1, edits
        return best, distance, best_edits

    def _bridge(self, exons, seed, used):
        first, last = exons[0], exons[-1]
        room = seed.g - first.g + first.q
        if room < 0 and first.g + self.origin >= first.q:
            return None
        matches = sum(e.matches for e in exons)
        left = self.extend(last, True, matches, used, _PAIRED_QUERY_MAX)
        used += left.edits - last.edits
        next_exons = (*exons[:-1], left, seed)
        matches = sum(e.matches for e in next_exons)
        right = self.extend(seed, False, matches, used, room if room >= 0 else None)
        return (*exons[:-1], left, right)

    def rescore(self, exons):
        """Transcript::alignScore rescans both arms after shifting the chimera."""
        scored = []
        for exon in exons:
            edits = neutral = 0
            for i in range(exon.length):
                read, ref = self.query[exon.q + i], self.base(exon.g + i)
                if read > 3 or ref > 3:
                    neutral += 1
                elif read != ref:
                    edits += 1
            scored.append(replace(exon, edits=edits, neutral=neutral, overlap_credit=0))
        span = scored[-1].stop - scored[0].g
        score = sum(e.matches - e.edits + e.bonus for e in scored)
        # Transcript::alignScore subtracts unsigned coordinates after the
        # chimera shift. Only the score wraps, not the reported template span.
        score += ceil(-0.25 * log2(max(1, span % (1 << 64))) - 0.5)
        return _Candidate(score, span, tuple(scored), sum(e.length for e in scored))

    def _gap_cut(self, last, seed, delta):
        """Place a genomic gap by relative match scores and motif penalties."""
        q, g = last.end - 1, last.stop - 1
        if self.numeric:
            return _numeric.gap_cut(self.query, self.index._index_arrays[0], self.origin, self.length,
                                    q, g, last.length, seed.end - last.end, delta, _MOTIF_PENALTY)
        relative = shift = 0
        while True:
            read, left, right = self.query[q + shift], self.base(g + shift), self.base(g + delta + shift)
            if read != right and right < 4 and read == left:
                relative -= 1
            if relative < -1 or last.length + shift <= 1:
                break
            shift -= 1
        relative = 0
        best = None
        for offset in range(shift, seed.end - last.end):
            read = self.query[q + offset]
            relative += (read == self.base(g + offset)) - (read == self.base(g + delta + offset))
            donor = last.stop + offset
            motif = self.motif(donor, donor + delta) if delta >= 21 else 0
            adjusted = relative + (_MOTIF_PENALTY[motif] if delta >= 21 else 0)
            if best is None or adjusted > best[0]:
                best = adjusted, offset, motif
        _, cut, motif = best
        donor = last.stop + cut
        left = right = 0
        while left <= 255 and self.base(donor - left - 1) < 4 and (
                self.base(donor - left - 1) == self.base(donor + delta - left - 1)):
            left += 1
        while right <= 255 and self.base(donor + right) < 4 and (
                self.base(donor + right) == self.base(donor + delta + right)):
            right += 1
        if not motif:
            cut -= left
            right += left
            left = 0
        return cut, motif, left, right

    def _deletion(self, exons, seed, delta, used):
        last = exons[-1]
        cut, motif, left, right = self._gap_cut(last, seed, delta)
        if last.length + cut < 1:
            return None
        donor = last.stop + cut
        annotation = self.annotation(donor, donor + delta)
        op = 3 if delta >= 21 or annotation else 2
        strand = 2 - motif % 2 if motif else 0
        bonus = _MOTIF_PENALTY[motif] if op == 3 else -2 - 2 * delta
        gap = seed.q - last.end
        if self.numeric:
            edits, neutral = _numeric.gap_edits(self.query, self.index._index_arrays[0], self.origin,
                                                 self.length, last.end, last.stop, gap, cut, delta)
        else:
            edits = neutral = 0
            for offset in range(min(0, cut), max(gap, cut)):
                read = self.query[last.end + offset]
                ref = self.base(last.stop + offset + (delta if offset >= cut else 0))
                # Outside the gap, the seed already contributed a match. Only a
                # called mismatch reverses it when the cut moves into that seed.
                if read > 3 or ref > 3:
                    neutral += int(0 <= offset < gap)
                elif read != ref:
                    edits += 1
        if annotation:
            actual, strand, db_left, db_right = annotation
            motif = self.annotated_motif(actual, actual + delta)
            if not motif:
                left, right = db_left, db_right
                if seed.length <= left or last.length <= left:
                    return None
                cut = actual - last.stop
            bonus = 2
        if used + edits > self.maximum:
            return None
        if op == 3:
            limit = self.limits[(motif + 1) // 2]
            if limit >= 0 and edits > limit:
                return None
        length = seed.end - last.end - cut
        if length <= 0:
            return None
        a = last.resized(last.q, last.g, last.length + cut) if cut else last
        b = _Exon(last.end + cut, last.stop + cut + delta, length, seed.side, seed.junction,
                  op, bonus, strand, bool(annotation), left, right, edits, neutral, seed.overlap_credit,
                  motif, short_annotated_gap=bool(annotation and delta < 21))
        return (*exons[:-1], a, b)

    def _insertion(self, exons, seed, size, used):
        last = exons[-1]
        gap = seed.g - last.stop
        relative = best = cut = 0
        for offset in range(gap):
            ref = self.base(last.stop + offset)
            if ref < 4:
                relative += (self.query[last.end + offset] == ref) - (self.query[last.end + offset + size] == ref)
            if relative > best:
                best, cut = relative, offset + 1
        edits = neutral = 0
        for offset in range(gap):
            read = self.query[last.end + offset + (size if offset >= cut else 0)]
            ref = self.base(last.stop + offset)
            if read > 3 or ref > 3:
                neutral += 1
            elif read != ref:
                edits += 1
        if used + edits > self.maximum:
            return None
        a = last.resized(last.q, last.g, last.length + cut) if cut else last
        b = replace(seed, q=last.end + cut + size, g=last.stop + cut,
                    length=seed.end - last.end - cut - size, op=1, bonus=-2 - 2 * size, edits=edits,
                    neutral=neutral, overlap_credit=max(0, -gap))
        return (*exons[:-1], a, b)

    def stitch(self, exons, seed):
        if not exons:
            return (seed,)
        if len(exons) >= _MAX_EXONS:
            return None
        last = exons[-1]
        used = sum(e.edits for e in exons)
        if seed.side != last.side:
            return self._bridge(exons, seed, used)
        if (seed.junction is not None and seed.junction == last.junction and seed.q == last.end
                and seed.g > last.stop):
            _, strand, left, right = self.annotation(last.stop, seed.g, indexed=True)
            motif = self.annotated_motif(last.stop, seed.g)
            if not motif and (seed.length <= right or last.length <= left):
                return None
            return (*exons, replace(seed, op=3, bonus=2, strand=strand, annotated=True,
                                    left_shift=left, right_shift=right, motif=motif))
        if seed.end <= last.end or seed.stop <= last.stop:
            return None
        if seed.q < last.end:
            trim = last.end - seed.q
            seed = seed.resized(last.end, seed.g + trim, seed.length - trim)
        delta = (seed.g - last.stop) - (seed.q - last.end)
        if delta > 0:
            return self._deletion(exons, seed, delta, used)
        if delta < 0:
            return self._insertion(exons, seed, -delta, used)
        # The short-read build leaves jCan at 999 for a collinear bridge.
        # The final stitch-mismatch gate only admits indels and SJ types 0..6.
        return None

    def valid(self, exons):
        strand_mask = 0
        spliced = 0
        for i, exon in enumerate(exons):
            if exon.op != 3:
                continue
            spliced |= 1 << exon.side
            strand_mask |= exon.strand
            previous = exons[i - 1]
            if exon.annotated:
                if previous.length < 3 and (previous.op == 0 or (previous.op == 3 and not previous.annotated)):
                    return False
                following = exons[i + 1] if i + 1 < len(exons) else None
                if exon.length < 3 and (following is None or following.op == 0
                                        or (following.op == 3 and not following.annotated)):
                    return False
            elif previous.length < 5 + exon.left_shift or exon.length < 5 + exon.right_shift:
                return False
        if strand_mask == 3:
            return False
        if spliced:
            for side in (0, 1):
                if (spliced & (1 << side)
                        and sum(e.length for e in exons if e.side == side) < int(0.66 * self.sizes[side])):
                    return False
        if exons[0].side == exons[-1].side:
            return True
        if exons[-1].stop <= exons[0].g:
            return False
        split = next(i for i, e in enumerate(exons) if e.side != exons[0].side)
        a, b = exons[:split], exons[split:]
        if a[-1].stop <= b[0].g:
            return True
        if a[0].g > b[0].g + a[0].q or a[-1].stop > b[-1].g + len(self.query) - b[-1].q:
            return False
        # Only compare junctions spanning the common part of the mates.
        first = ((l.stop, r.g) for l, r in zip(a, a[1:]) if r.g >= b[0].stop and r.op == 3)
        second = ((l.stop, r.g) for l, r in zip(b, b[1:]) if r.op == 3)
        return all(x == y for x, y in zip(first, second))

    def finish(self, exons):
        if not exons or exons[-1].end <= 1:
            return None
        completed = list(exons)
        used = sum(e.edits for e in exons)
        for right in (self.reverse, not self.reverse):
            at = -1 if right else 0
            prior = completed[-1].end - completed[0].q
            old = completed[at]
            completed[at] = self.extend(old, right, prior, used)
            used += completed[at].edits - old.edits
        if not self.valid(completed):
            return None
        span = completed[-1].stop - completed[0].g
        mapped = bonus = 0
        for exon in completed:
            mapped += exon.length
            bonus += exon.bonus - exon.neutral
        score = mapped - 2 * used + bonus + ceil(-0.25 * log2(span) - 0.5)
        return _Candidate(max(0, score), span, tuple(completed), mapped)

    def enumerate(self, pieces, best_by_mate, chimeric, limit):
        """Visit inclusion before exclusion and preserve the last-anchor guard."""
        seeds = []
        last_anchor = -1
        for q, g, size, side, junction, anchor in pieces:
            if size <= 0 or g < 0 or g + size > self.length:
                continue
            if q < self.offsets[side] or q + size > self.offsets[side] + self.sizes[side]:
                continue
            # The short-read source stores WlastAnchor in unsigned storage
            # initialized to -1. Its "less than new index" comparison never
            # promotes an ordinary (1) anchor. Only an explicit 2 is final.
            if anchor == 2:
                last_anchor = len(seeds)
            seeds.append((_Exon(q, g, size, side, junction), anchor))
        if (self.numeric and len(seeds) >= 4 and hasattr(self.index, "junction_left_edges")
                and len(self.limits) == 4 and 0 < limit <= _PER_WINDOW):
            compiled = enumerate_window(self, seeds, last_anchor, best_by_mate, chimeric, limit,
                                        _MOTIF_PENALTY, _PAIRED_QUERY_MAX, _MAX_EXONS, _Exon, _Candidate)
            if compiled is not None:
                return compiled
        table = []

        def visit(i, exons, anchored):
            if i == len(seeds):
                candidate = self.finish(exons)
                if candidate is not None:
                    _record_candidate(table, candidate, best_by_mate, chimeric, limit)
                return
            seed, anchor = seeds[i]
            updated = self.stitch(exons, seed)
            if updated is not None:
                visit(i + 1, updated, anchored or anchor)
            if i != last_anchor or anchored:
                visit(i + 1, exons, anchored)

        visit(0, (), False)
        del visit  # release this recursive closure's seed list and window
        return table

    def placements(self, candidate, placement):
        hits = [None, None]
        for side in (0, 1):
            mate = [e for e in candidate.exons if e.side == side]
            if not mate:
                continue
            left = mate[0].q - self.offsets[side]
            right = self.sizes[side] + self.offsets[side] - mate[-1].end
            blocks = []
            start = mate[0].g
            cigar = [(4, left)] if left else []
            gap = junction_score = 0
            has_indel = False
            for i, e in enumerate(mate):
                if i:
                    previous = mate[i - 1]
                    # alignBAM emits a query gap before a reference gap. A
                    # single incoming junction code need not describe both.
                    query_gap = e.q - previous.end
                    reference_gap = e.g - previous.stop
                    if query_gap > 0:
                        cigar.append((1, query_gap))
                        has_indel = True
                    if e.op == 3 or e.annotated:
                        cigar.append((3, reference_gap))
                        blocks.append((start, previous.stop))
                        start = e.g
                        junction_score += e.bonus
                    else:
                        if reference_gap > 0:
                            cigar.append((2, reference_gap))
                            has_indel = True
                        gap += (reference_gap if e.op == 2 else 0) - e.bonus
                cigar.append((0, e.length))
            blocks.append((start, mate[-1].stop))
            if right:
                cigar.append((4, right))
            hits[side] = placement(self.contig, tuple(blocks), self.reverse != bool(side),
                                   junction_score=None if junction_score == 2 * (len(blocks) - 1) else junction_score,
                                   mismatches=sum(e.edits for e in mate), clip_left=left, clip_right=right,
                                   gap_cost=gap, gap_cigar=tuple(cigar) if has_indel else ())
        return tuple(hits)


def retained_windows(index, bases, maximum, limits, windows, pieces, *, chimeric,
                     per_window=_PER_WINDOW, per_read=_PER_READ):
    """Apply transcript budgets in window allocation order, before output filtering."""
    if not pieces:
        return
    contexts = {rank: key for key, bins in windows.items() for rank in bins.values()}
    best_by_mate = [0, 0]
    total = 0
    for rank in sorted(pieces):
        if total + per_window >= per_read:
            break
        if rank not in contexts or not pieces[rank]:
            continue
        contig, reverse = contexts[rank]
        window = _Window(index, contig, reverse, bases, maximum, limits)
        table = window.enumerate(pieces[rank], best_by_mate, chimeric, per_window)
        total += len(table)
        if table:
            yield rank, window, table


def stitch_windows(index, bases, maximum, limits, windows, pieces, placement, *, chimeric,
                   include_secondary=False, only_window=None, all_alternates=False,
                   per_window=_PER_WINDOW, per_read=_PER_READ):
    """Return flattened placements for callers that do not need per-window identity."""
    ordered = []
    for rank, window, table in retained_windows(index, bases, maximum, limits, windows, pieces,
                                               chimeric=chimeric, per_window=per_window, per_read=per_read):
        if only_window is not None and rank != only_window:
            continue
        for i, candidate in enumerate(table):
            if i and not all_alternates and (not include_secondary or candidate.score < table[0].score - 1):
                break
            hits = window.placements(candidate, placement)
            ordered.append((candidate.score, candidate.span, rank, hits))
    ordered.sort(key=lambda item: (-item[0], item[1], item[2]))
    if ordered and ordered[0][0] == 0:
        return []
    return ordered
