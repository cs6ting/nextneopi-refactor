"""Coordinate-ordered short-read mpileup for VarScan and Sequenza."""

from argparse import ArgumentParser
from bisect import bisect_right
from contextlib import ExitStack, closing
from collections import deque
from dataclasses import dataclass
from heapq import heappop, heappush
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

from .base_alignment_quality import MATCH_OPS, extended_baq


ENGINES = ("samtools", "python")
FILTERED_FLAGS = 0x4 | 0x100 | 0x200 | 0x400
REFERENCE_OPS = (*MATCH_OPS, 2, 3)
EMPTY = ("0", "*", "*")
_EMPTY_COUNTS = (0, (0, 0, 0, 0), (0, 0, 0, 0))
_BASE_INDEX = {base: i for i, base in enumerate("ACGT")}
_QUALITY_SYMBOLS = tuple(chr(min(126, 33 + value)) for value in range(256))
_HIGH_QUALITY_RUN = re.compile(b"\x01+")


def pileup_engine(options, branch: str | None = None, *, default: str = "samtools") -> str:
    """Select a branch-specific engine while retaining the shared override."""
    branch_engine = options.get(f"{branch}_mpileup_engine") if branch is not None else None
    engine = branch_engine or options.get("mpileup_engine", default)
    if engine not in ENGINES:
        raise ValueError(f"Unknown mpileup engine: {engine}")
    return engine


@dataclass(frozen=True)
class TargetIntervals:
    starts: tuple[int, ...]
    ends: tuple[int, ...]

    def overlaps(self, begin: int, end: int) -> bool:
        index = bisect_right(self.ends, begin)
        return index < len(self.starts) and self.starts[index] < end

    def fetch_spans(self):
        """Coalesce nearby targets so short gaps do not trigger repeated BAM seeks."""
        first, last = self.starts[0], self.ends[0]
        for start, stop in zip(self.starts[1:], self.ends[1:], strict=True):
            if start - last >= 128 * 1024:
                yield first, last
                first = start
            last = stop
        yield first, last


def _read_bed(path: Path) -> dict[str, TargetIntervals]:
    pending = {}
    with path.open() as source:
        for line_number, line in enumerate(source, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            chrom, first, last, *_ = line.split()
            start, end = int(first), int(last)
            if not 0 <= start <= end:
                raise ValueError(f"Invalid BED interval at {path}:{line_number}")
            if start < end:
                pending.setdefault(chrom, []).append((start, end))
    result = {}
    for chrom, intervals in pending.items():
        merged = []
        for first, last in sorted(intervals):
            if merged and first <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], last))
            else:
                merged.append((first, last))
        starts, ends = zip(*merged, strict=True)
        result[chrom] = TargetIntervals(starts, ends)
    return result


@dataclass(frozen=True, slots=True)
class CigarBlock:
    start: int
    stop: int
    query_start: int
    op: int
    insertion: str
    deletion: int
    follows_deletion: bool


def _cigar_blocks(start: int, sequence: str, cigar) -> tuple[CigarBlock, ...]:
    cursor = 0
    blocks = []
    for i, (op, length) in enumerate(cigar):
        if op in REFERENCE_OPS:
            query_end = cursor + length if op in MATCH_OPS else cursor
            following = i + 1
            insert_offset = query_end
            insertion = []
            while following < len(cigar) and cigar[following][0] in (1, 6):
                next_op, size = cigar[following]
                if next_op == 1:
                    bases = sequence[insert_offset:insert_offset + size]
                    insertion.append(bases.ljust(size, "N"))
                    insert_offset += size
                else:
                    insertion.append("*" * size)
                following += 1
            inserted = "".join(insertion) if insert_offset > query_end else ""
            deletion = 0
            if (following == i + 1 and op != 2) or inserted:
                while following < len(cigar) and cigar[following][0] == 2:
                    deletion += cigar[following][1]
                    following += 1
            blocks.append(CigarBlock(start, start + length, cursor, op, inserted, deletion,
                                     i > 0 and cigar[i - 1][0] == 2))
            start += length
            cursor = query_end
        elif op in (1, 4):
            cursor += length
    return tuple(blocks)


@dataclass(slots=True)
class PileupRead:
    name: str
    start: int
    end: int
    sequence: str
    qualities: list[int]
    blocks: tuple[CigarBlock, ...]
    reverse: bool
    mapq: int
    block_index: int = 0
    deferred_baq: object | None = None
    matching_offset: int | None = None
    substitutions: tuple[tuple[int, int], ...] | None = None

    def apply_baq(self, upper: str, redo: bool) -> None:
        if self.deferred_baq is not None:
            self.qualities = extended_baq(self.deferred_baq, upper, self.qualities, redo=redo)
            self.deferred_baq = None

    def base_index_at(self, pos: int, ref_index: int, min_baseq: int):
        blocks = self.blocks
        while blocks[self.block_index].stop <= pos:
            self.block_index += 1
        block = blocks[self.block_index]
        aligned = block.op in MATCH_OPS
        query = block.query_start + (pos - block.start if aligned else 0)
        quality = self.qualities[query] if query < len(self.qualities) else 0
        if quality < min_baseq:
            return -1
        if not aligned or query >= len(self.sequence):
            return 4
        base = self.sequence[query]
        return ref_index if base == "=" else _BASE_INDEX.get(base, 4)

    def at(self, pos: int, ref_base: str, reference: str, min_baseq: int):
        if self.matching_offset is not None:
            quality = self.qualities[pos + self.matching_offset]
            if quality < min_baseq:
                return None
            symbol = "," if self.reverse else "."
            if self.start < pos < self.end - 1:
                return symbol, _QUALITY_SYMBOLS[quality]
            if pos == self.start:
                symbol = "^" + _QUALITY_SYMBOLS[self.mapq] + symbol
            if pos + 1 == self.end:
                symbol += "$"
            return symbol, _QUALITY_SYMBOLS[quality]

        while self.blocks[self.block_index].stop <= pos:
            self.block_index += 1
        block = self.blocks[self.block_index]
        query = block.query_start
        if block.op in MATCH_OPS:
            query += pos - block.start
        quality = self.qualities[query] if query < len(self.qualities) else 0
        if quality < min_baseq:
            return None
        if block.op == 2:
            symbol = "*"
        elif block.op == 3:
            symbol = "<" if self.reverse else ">"
        else:
            base = self.sequence[query] if query < len(self.sequence) else "N"
            if base == ref_base or base == "=":
                symbol = "," if self.reverse else "."
            else:
                symbol = base.lower() if self.reverse else base

        if pos + 1 == block.stop:
            insertion = block.insertion
            if insertion:
                symbol += f"+{len(insertion)}" + (insertion.lower() if self.reverse else insertion)
            if block.deletion:
                deleted = reference[pos + 1:pos + 1 + block.deletion].upper().ljust(block.deletion, "N")
                symbol += f"-{block.deletion}" + (deleted.lower() if self.reverse else deleted)
        if pos == self.start:
            symbol = "^" + _QUALITY_SYMBOLS[self.mapq] + symbol
        if pos + 1 == self.end:
            symbol += "$"
        return symbol, _QUALITY_SYMBOLS[quality]


def _substitutions(first, bases, reference):
    """List sparse single-block differences. Keep '=' as the reference."""
    if not 0 < len(bases) == len(reference) <= 1000:
        return None
    bits = int.from_bytes(bases.encode("ascii"), "little") ^ int.from_bytes(reference.encode("ascii"), "little")
    events = []
    while bits:
        if len(events) >= 8:
            return None
        i = ((bits & -bits).bit_length() - 1) // 8
        bits &= ~(255 << (8 * i))
        if bases[i] != "=":
            events.append((first + i, _BASE_INDEX.get(bases[i], 4)))
    return tuple(events)


class _MatchingDepth:
    """Count exact-match reads using start and end events for quality-passing runs."""

    def __init__(self, minimum_quality):
        self.quality_mask = bytes(int(quality >= minimum_quality) for quality in range(256))
        self.frontier = []
        self.events = {}
        self.strands = [0, 0]
        self.corrections = {}

    def update(self, read: PileupRead, current: int, delta: int) -> None:
        first = max(current, read.start)
        if first >= read.end:
            return
        offset = read.matching_offset
        if read.substitutions is not None:
            # Preserve the mismatch-aware overlap algorithm. Apply deltas again
            # after a mate changes quality, never before the current position.
            offset = read.blocks[0].query_start - read.start
            for position, base in read.substitutions:
                if position >= first and self.quality_mask[read.qualities[position + offset]]:
                    self.corrections.setdefault(position, []).append((base, read.reverse, delta))
        assert offset is not None
        qual = bytes(read.qualities[first + offset:read.end + offset]).translate(self.quality_mask)
        for run in _HIGH_QUALITY_RUN.finditer(qual):
            start, stop = run.span()
            self._event(first + start, read.reverse, delta)
            self._event(first + stop, read.reverse, -delta)

    def _event(self, position, reverse, delta):
        change = self.events.get(position)
        if change is None:
            change = self.events[position] = [0, 0]
            heappush(self.frontier, position)
        change[reverse] += delta

    def at(self, position: int) -> tuple[int, int]:
        while self.frontier and self.frontier[0] <= position:
            forward, reverse = self.events.pop(heappop(self.frontier))
            self.strands[0] += forward
            self.strands[1] += reverse
        return self.strands[0], self.strands[1]


def _prefer_first(name: str) -> bool:
    mask = 0xFFFFFFFF
    key = 0
    for value in name.encode("ascii"):
        key = (31 * key + value) & mask
    key = (key + ~(key << 15)) & mask
    key ^= key >> 10
    key = (key + (key << 3)) & mask
    key ^= key >> 6
    key = (key + ~(key << 11)) & mask
    key ^= key >> 16
    return bool(key & 1)


def _overlap_bases(read: PileupRead, begin: int):
    for block in read.blocks:
        if block.op not in MATCH_OPS:
            continue
        for pos in range(max(begin, block.start), block.stop):
            query = block.query_start + pos - block.start
            if query >= len(read.qualities):
                return
            yield pos, query, block.follows_deletion


def _combine_base_qualities(left: PileupRead, right: PileupRead, qa: int, qb: int,
                            prefer_left: bool) -> None:
    a_base, b_base = left.sequence[qa], right.sequence[qb]
    a_quality, b_quality = left.qualities[qa], right.qualities[qb]
    if a_base == b_base:
        keep_left = prefer_left
        quality = min(200, a_quality + b_quality)
    else:
        keep_left = prefer_left if a_quality == b_quality else a_quality > b_quality
        quality = int(max(a_quality, b_quality) * 0.8)
    left.qualities[qa] = quality if keep_left else 0
    right.qualities[qb] = 0 if keep_left else quality


def _combine_overlap(left: PileupRead, right: PileupRead) -> None:
    if left.end <= right.start or not left.sequence or not right.sequence:
        return
    prefer_left = _prefer_first(left.name)
    if len(left.blocks) == len(right.blocks) == 1:
        lb, rb = left.blocks[0], right.blocks[0]
        if lb.op in MATCH_OPS and rb.op in MATCH_OPS and lb.start <= right.start and rb.start == right.start:
            first = max(lb.start, rb.start, right.start)
            qa, qb = lb.query_start + first - lb.start, rb.query_start + first - rb.start
            width = min(lb.stop - first, rb.stop - first, len(left.qualities) - qa, len(right.qualities) - qb)
            if width > 0 and left.matching_offset is not None and right.matching_offset is not None:
                a = slice(qa, qa + width)
                b = slice(qb, qb + width)
                combined = [min(200, x + y) for x, y in zip(left.qualities[a], right.qualities[b], strict=True)]
                cleared = [0] * width
                left.qualities[a], right.qualities[b] = (combined, cleared) if prefer_left else (cleared, combined)
                return
            for offset in range(width):
                _combine_base_qualities(left, right, qa + offset, qb + offset, prefer_left)
            return
    first, second = _overlap_bases(left, right.start), _overlap_bases(right, right.start)
    a, b = next(first, None), next(second, None)
    position = right.start
    while a is not None and b is not None:
        while a is not None and a[0] < position:
            a = next(first, None)
        while b is not None and b[0] < position:
            b = next(second, None)
        if a is None or b is None:
            break
        pa, _, after_a = a
        pb, qb, after_b = b
        position = max(pa, pb) + 1
        if pa != pb:
            if pa < pb and after_b:
                while a is not None and a[0] < pb:
                    qa = a[1]
                    left.qualities[qa] = int(left.qualities[qa] * 0.8) if prefer_left else 0
                    a = next(first, None)
            elif after_a:
                # HTSlib applies this branch once even if the right cursor
                # is already ahead, then compares the resulting cursors.
                right.qualities[qb] = int(right.qualities[qb] * 0.8) if not prefer_left else 0
                b = next(second, None)
                while b is not None and b[0] < pa:
                    qb = b[1]
                    right.qualities[qb] = int(right.qualities[qb] * 0.8) if not prefer_left else 0
                    b = next(second, None)
            else:
                continue
        if a is None or b is None:
            break
        _combine_base_qualities(left, right, a[1], b[1], prefer_left)


def _target_reads(source, chrom, start, stop, targets):
    if targets is None:
        yield from source.fetch(chrom, start, stop)
        return
    previous_end = -1
    for begin, end in targets.fetch_spans():
        # A read reaching this span from before the preceding span's end
        # was already returned by that query, even if it failed the filters.
        for read in source.fetch(chrom, begin, end):
            if read.reference_start >= previous_end:
                yield read
        previous_end = end


def _eligible_reads(source, chrom, start, stop, targets, min_mapq, count_orphans):
    for read in _target_reads(source, chrom, start, stop, targets):
        flag = read.flag
        if flag & FILTERED_FLAGS or (not count_orphans and (flag & 3) == 1) or read.mapping_quality < min_mapq:
            continue
        begin, end = read.reference_start, read.reference_end
        if end is not None and end > begin and (targets is None or targets.overlaps(begin, end)):
            yield read, begin, end


def _candidate_positions(inputs, chrom, upper, targets, min_mapq, count_orphans, minimum):
    """Find an upper bound on SNP support and all possible indel anchors."""
    start = targets.starts[0] if targets else 0
    stop = targets.ends[-1] if targets else len(upper)
    candidates = bytearray(stop - start)
    for source in inputs:
        counts = bytearray(len(candidates))
        reads = _eligible_reads(source, chrom, start, stop, targets, min_mapq, count_orphans)
        for read, begin, _ in reads:
            sequence = (read.query_sequence or "").upper()
            for block in _cigar_blocks(begin, sequence, read.cigartuples or ()):
                anchor = block.stop - 1
                if start <= anchor < stop and (block.insertion or block.deletion):
                    candidates[anchor - start] = 1
                if block.op not in MATCH_OPS:
                    continue
                first, last = max(start, block.start), min(stop, block.stop)
                if first >= last:
                    continue
                query = block.query_start + first - block.start
                bases = sequence[query:query + last - first]
                reference = upper[first:last].ljust(last - first, "N")
                if bases == reference:
                    continue
                query_word = int.from_bytes(bases.encode("ascii"), "little")
                ref_word = int.from_bytes(reference[:len(bases)].encode("ascii"), "little")
                differences = query_word ^ ref_word
                while differences:
                    offset = (differences & -differences).bit_length() - 1
                    byte = offset // 8
                    differences &= ~(255 << (byte * 8))
                    i = first - start + byte
                    if bases[byte] in "ACGT" and not candidates[i]:
                        counts[i] += 1
                        if counts[i] == minimum:
                            candidates[i] = 1
    return candidates


def _sample_pileup(source, chrom, reference, upper, targets, options, candidates=None, *, summarize=False,
                   seqz=False):
    min_mapq, min_baseq, max_depth, baq, redo_baq, count_orphans, overlaps = options
    start = targets.starts[0] if targets else 0
    stop = targets.ends[-1] if targets else len(reference)
    filtered = _eligible_reads(source, chrom, start, stop, targets, min_mapq, count_orphans)
    active = []
    complex_reads = []
    matching = _MatchingDepth(min_baseq) if summarize else None
    pending = {}
    vector = None
    expiring = seqz and summarize
    starts = deque() if expiring else None
    serial = 0
    pos = 0
    last_start = -1
    next_end = stop
    target_index = 0
    lazy_baq = baq and candidates is not None
    fast = None
    if seqz and summarize and baq and not lazy_baq and not redo_baq:
        from .base_alignment_quality import ERROR_PROBABILITY, GAP_EXTEND, GAP_OPEN
        try:
            from ._baq_array import single_block_qualities as fast
        except ImportError:
            pass
        from ._seqz_batch import kernel, prepare
        vector = kernel() if fast is not None else None
        if vector is not None:
            filtered = prepare(filtered, upper, vector)
    arriving = next(filtered, None)
    while (arriving is not None or active) and pos < stop:
        if not active and arriving is not None:
            pos = max(pos, arriving[0][1] if vector is not None else arriving[1])
        # Buffer the first read beyond this position before emitting it.
        # Its mate may already contribute a deletion whose quality comes
        # from the next aligned base.
        while arriving is not None and last_start <= pos:
            if vector is not None:
                (bam, read_start, end), adjusted = arriving
            else:
                bam, read_start, end = arriving
                adjusted = None
            arriving = next(filtered, None)
            name = bam.query_name
            # The depth cap applies when the new start is the emission
            # position. The lookahead can make the next position deeper.
            if max_depth and read_start == pos and len(active) >= max_depth:
                pending.pop(name, None)
                continue
            last_start = read_start
            sequence = (bam.query_sequence or "").upper()
            stored_qualities = bam.query_qualities
            cigar = bam.cigartuples or ()
            if adjusted is not None:
                qualities = adjusted
                blocks = (CigarBlock(read_start, end, 0, cigar[0][0], "", 0, False),)
            elif (fast is not None and len(cigar) == 1 and cigar[0][0] in MATCH_OPS
                    and 0 < len(sequence) == cigar[0][1] <= 1000 and end <= len(upper)
                    and stored_qualities is not None and stored_qualities[0] != 255
                    and not bam.has_tag("BQ") and not bam.has_tag("ZQ")):
                # One continuous match block gives band 7 and three flanking
                # bases on each side. Keep the original forward/backward math.
                begin = max(0, read_start - 3)
                qualities = fast(upper[begin:end + 3], sequence, stored_qualities, ERROR_PROBABILITY,
                                 GAP_OPEN, GAP_EXTEND, read_start - begin)
                blocks = (CigarBlock(read_start, end, 0, cigar[0][0], "", 0, False),)
            else:
                qualities = list(stored_qualities) if stored_qualities is not None else [255] * len(sequence)
                if baq and not lazy_baq:
                    qualities = extended_baq(bam, upper, qualities, redo=redo_baq)
                blocks = _cigar_blocks(read_start, sequence, cigar)
            if not blocks:
                continue
            offset = None
            substitutions = None
            if len(blocks) == 1:
                block = blocks[0]
                width = end - read_start
                query = block.query_start
                if (block.op in MATCH_OPS and not (block.insertion or block.deletion)
                        and query + width <= len(qualities) and end <= len(upper)):
                    bases, ref_segment = sequence[query:query + width], upper[read_start:end]
                    if bases == ref_segment:
                        offset = query - read_start
                    elif seqz and summarize and (targets is None or len(targets.starts) == 1):
                        substitutions = _substitutions(read_start, bases, ref_segment)
            read = PileupRead(name, read_start, end, sequence, qualities, blocks, bam.is_reverse, bam.mapping_quality,
                              deferred_baq=bam if lazy_baq else None, matching_offset=offset, substitutions=substitutions)
            if expiring:
                # Retire by end, but preserve the original start order for
                # gaps and the exact pre-retirement depth cap.
                serial += 1
                heappush(active, (end, serial, read.name))
                starts.append((read_start, end))
            else:
                active.append(read)
            next_end = min(next_end, end)
            if (overlaps and not bam.mate_is_unmapped and bam.is_proper_pair
                    and bam.next_reference_id in (-1, bam.reference_id)
                    and (abs(bam.template_length) < 2 * len(sequence) or bam.next_reference_start < end)):
                left = pending.pop(name, None)
                if left is not None:
                    if lazy_baq and left.end > read.start and left.sequence and read.sequence:
                        left.apply_baq(upper, redo_baq)
                        read.apply_baq(upper, redo_baq)
                    if (matching is not None and left.end > read.start
                            and (left.matching_offset is not None or left.substitutions is not None)):
                        # Earlier columns have already been emitted. Refresh only
                        # the mate's contribution from this column onward.
                        matching.update(left, pos, -1)
                        _combine_overlap(left, read)
                        matching.update(left, pos, 1)
                    else:
                        _combine_overlap(left, read)
                elif bam.next_reference_start >= read_start or (bam.is_paired and bam.next_reference_start == -1):
                    pending[name] = read
            if matching is not None:
                if offset is None and substitutions is None:
                    complex_reads.append(read)
                else:
                    matching.update(read, pos, 1)

        if pos >= next_end:
            if expiring:
                while active and active[0][0] <= pos:
                    pending.pop(heappop(active)[2], None)
                while starts and starts[0][1] <= pos:
                    starts.popleft()
                next_end = active[0][0] if active else stop
            else:
                alive = []
                next_end = stop
                for read in active:
                    if read.end > pos:
                        alive.append(read)
                        next_end = min(next_end, read.end)
                    else:
                        pending.pop(read.name, None)
                active = alive
            if matching is not None and complex_reads:
                complex_reads = [read for read in complex_reads if read.end > pos]
        if active:
            earliest = starts[0][0] if expiring else active[0].start
            if pos < earliest:
                pos = earliest
                continue
        if targets is not None:
            while target_index < len(targets.ends) and pos >= targets.ends[target_index]:
                target_index += 1
            if target_index == len(targets.ends):
                break
        if (active and (targets is None or pos >= targets.starts[target_index])
                and (candidates is None or candidates[pos - start])):
            ref_base = upper[pos] if pos < len(upper) else "N"
            if summarize:
                counts, forward = [0] * 4, [0] * 4
                ref_index = _BASE_INDEX.get(ref_base, 4)
                matching_forward, matching_reverse = matching.at(pos)
                depth = matching_forward + matching_reverse
                if ref_index < 4:
                    counts[ref_index] = depth
                    forward[ref_index] = matching_forward
                if matching.corrections:
                    for base, reverse, delta in matching.corrections.pop(pos, ()):
                        if ref_index < 4:
                            counts[ref_index] -= delta
                            if not reverse:
                                forward[ref_index] -= delta
                        if base < 4:
                            counts[base] += delta
                            if not reverse:
                                forward[base] += delta
                for read in complex_reads:
                    if read.start > pos:
                        break
                    base = read.base_index_at(pos, ref_index, min_baseq)
                    if base < 0:
                        continue
                    depth += 1
                    if base < 4:
                        counts[base] += 1
                        forward[base] += not read.reverse
                yield pos, (depth, counts, forward)
                pos += 1
                continue
            bases, quals = [], []
            for read in active:
                if read.start > pos:
                    break
                if read.deferred_baq is not None:
                    read.apply_baq(upper, redo_baq)
                value = read.at(pos, ref_base, reference, min_baseq)
                if value is not None:
                    base, quality = value
                    bases.append(base)
                    quals.append(quality)
            yield pos, (str(len(bases)), "".join(bases) or "*", "".join(quals) or "*")
        pos += 1


def mpileup_fields(bams, fasta: Path, *, chrom: str | None = None, bed: Path | None = None,
                   min_mapq: int = 0, min_baseq: int = 13, max_depth: int = 8000, baq: bool = True,
                   redo_baq: bool = False, count_orphans: bool = False, overlaps: bool = True,
                   minimum_alt_observations: int | None = None):
    """Yield grouped pileup columns for indexed coordinate-sorted BAMs."""
    options = min_mapq, min_baseq, max_depth, baq, redo_baq, count_orphans, overlaps
    positions = _mpileup_positions(bams, fasta, chrom, bed, options, minimum_alt_observations, summarize=False)
    with closing(positions):
        for name, pos, reference, samples in positions:
            fields = [name, str(pos), reference]
            for values in samples:
                fields.extend(values)
            yield fields


def mpileup_base_counts(bams, fasta: Path, *, chrom: str | None = None, bed: Path | None = None,
                        min_mapq: int = 20, min_baseq: int = 20, seqz: bool = False):
    """Yield reference positions and A/C/G/T allele observations for Sequenza."""
    options = min_mapq, min_baseq, 8000, True, False, False, True
    yield from _mpileup_positions(bams, fasta, chrom, bed, options, None, summarize=True, seqz=seqz)


def _mpileup_positions(bams, fasta, chrom, bed, options, minimum_alt_observations, *, summarize, seqz=False):
    from pysam import AlignmentFile, FastaFile

    min_mapq, min_baseq, max_depth, _, _, count_orphans, _ = options
    if not bams or min(min_mapq, min_baseq, max_depth) < 0:
        raise ValueError("mpileup requires at least one BAM and nonnegative quality and depth limits")
    if minimum_alt_observations is not None and not 1 <= minimum_alt_observations <= 255:
        raise ValueError("Candidate screening requires an alternate observation count from 1 through 255")
    empty = _EMPTY_COUNTS if summarize else EMPTY
    targets = _read_bed(bed) if bed is not None else None
    with ExitStack() as resources:
        inputs = [resources.enter_context(AlignmentFile(str(path), "rb", require_index=True)) for path in bams]
        reference = resources.enter_context(FastaFile(str(fasta)))
        contigs = inputs[0].references
        if any(source.references != contigs or source.lengths != inputs[0].lengths for source in inputs[1:]):
            raise ValueError("mpileup requires matching BAM sequence dictionaries")
        if chrom is not None and chrom not in contigs:
            raise ValueError(f"Unknown BAM reference sequence: {chrom}")
        names = (chrom,) if chrom is not None else contigs
        refs = set(reference.references)
        for name in names:
            positions = targets.get(name) if targets is not None else None
            if targets is not None and positions is None:
                continue
            if name not in refs:
                raise ValueError(f"No FASTA entry for BAM reference sequence: {name}")
            ref = reference.fetch(name)
            upper = ref.upper()
            candidates = None if minimum_alt_observations is None else _candidate_positions(
                inputs, name, upper, positions, min_mapq, count_orphans, minimum_alt_observations)
            columns = [_sample_pileup(source, name, ref, upper, positions, options, candidates, summarize=summarize, seqz=seqz)
                       for source in inputs]
            states = [next(column, None) for column in columns]
            if seqz and summarize and len(columns) == 2:
                # Merge the ordered streams without constructing generators for
                # each base. Keep one-sided columns to advance the GC stream.
                a, b = states
                left, right = columns
                while a is not None or b is not None:
                    if b is None or (a is not None and a[0] < b[0]):
                        pos, values = a[0], (a[1], empty)
                        a = next(left, None)
                    elif a is None or b[0] < a[0]:
                        pos, values = b[0], (empty, b[1])
                        b = next(right, None)
                    else:
                        pos, values = a[0], (a[1], b[1])
                        a, b = next(left, None), next(right, None)
                    yield name, pos + 1, ref[pos] if pos < len(ref) else "N", values
                continue
            while any(state is not None for state in states):
                pos = min(state[0] for state in states if state is not None)
                samples = []
                for i, state in enumerate(states):
                    if state is not None and state[0] == pos:
                        samples.append(state[1])
                        states[i] = next(columns[i], None)
                    else:
                        samples.append(empty)
                yield name, pos + 1, ref[pos] if pos < len(ref) else "N", tuple(samples)


def write_mpileup(bams, fasta: Path, output: Path, *, chrom: str | None = None, bed: Path | None = None,
                  min_mapq: int = 0, min_baseq: int = 13, max_depth: int = 8000, baq: bool = True,
                  redo_baq: bool = False, count_orphans: bool = False, overlaps: bool = True) -> None:
    """Write grouped pileup text for indexed coordinate-sorted BAMs."""
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    rows = mpileup_fields(bams, fasta, chrom=chrom, bed=bed, min_mapq=min_mapq, min_baseq=min_baseq,
                          max_depth=max_depth, baq=baq, redo_baq=redo_baq, count_orphans=count_orphans,
                          overlaps=overlaps)
    with ExitStack() as resources, closing(rows):
        with NamedTemporaryFile(mode="w", encoding="ascii", dir=output.parent, delete=False) as stream:
            temporary = Path(stream.name)
            resources.callback(temporary.unlink, missing_ok=True)
            stream.writelines("\t".join(fields) + "\n" for fields in rows)
        temporary.replace(output)


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("bams", type=Path, nargs="+")
    parser.add_argument("-f", "--reference", type=Path, required=True)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("-r", "--chromosome")
    parser.add_argument("-l", "--bed", type=Path)
    parser.add_argument("-q", "--min-mapq", type=int, default=0)
    parser.add_argument("-Q", "--min-baseq", type=int, default=13)
    parser.add_argument("-d", "--max-depth", type=int, default=8000)
    parser.add_argument("-B", "--no-baq", action="store_true")
    parser.add_argument("-E", "--redo-baq", action="store_true")
    parser.add_argument("-A", "--count-orphans", action="store_true")
    parser.add_argument("-x", "--no-overlap-adjustment", action="store_true")
    args = parser.parse_args()
    write_mpileup(args.bams, args.reference, args.output, chrom=args.chromosome, bed=args.bed,
                  min_mapq=args.min_mapq, min_baseq=args.min_baseq, max_depth=args.max_depth,
                  baq=not args.no_baq, redo_baq=args.redo_baq, count_orphans=args.count_orphans,
                  overlaps=not args.no_overlap_adjustment)


if __name__ == "__main__":
    main()
