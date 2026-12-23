"""Apply the local single-indel realignment model to a coordinate BAM shard."""

from bisect import bisect_right
from collections import defaultdict
from contextlib import ExitStack
from itertools import accumulate, groupby
from operator import itemgetter
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from .alignment_merge import _five_prime, _set_mates
from .alignment_tags import annotate_read
from .genome_intervals import load_targets
from .dna_native import native_scores
from .realignment_consensus import Indel, LocalRead, choose_realignment


MAX_READS = 20_000
MAX_INSERT = 3000
MAX_POSITION_MOVE = 200
PADDING = 30


def _intervals(path: Path) -> dict:
    rows = defaultdict(list)
    with path.open(encoding="utf-8") as stream:
        for text in stream:
            chrom, _, positions = text.strip().rpartition(":")
            if not positions:
                continue
            first, sep, last = positions.partition("-")
            rows[chrom].append((int(first) - 1, int(last if sep else first)))
    for name, regions in rows.items():
        merged: list[tuple[int, int]] = []
        for first, last in sorted(regions):
            if merged and first <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(last, merged[-1][1]))
            else:
                merged.append((first, last))
        rows[name] = merged
    return rows


def _known_indels(chrom, first, last, origin, variants, reads=()):
    ends = tuple(accumulate((read.reference_end for read in reads), max))
    discovered = []
    for source in variants:
        if chrom not in source.header.contigs:
            continue
        for record in source.fetch(chrom, first, last):
            if not record.alts or len(record.alts) != 1:
                continue
            ref, alt = record.ref.upper(), record.alts[0].upper()
            if not alt or ref[0] != alt[0] or not set(alt) <= set("ACGTN"):
                continue
            position = record.pos - origin
            if len(ref) == 1 and len(alt) > 1:
                indel = Indel(position, inserted=alt[1:].encode("ascii"))
            elif len(ref) > 1 and len(alt) == 1:
                indel = Indel(position, deleted=len(ref) - 1)
            else:
                continue
            if not ends:
                yield indel
                continue
            # A known allele enters the candidate set when an eligible read first overlaps it.
            first_overlap = bisect_right(ends, record.start)
            if first_overlap < len(ends) and reads[first_overlap].reference_start < record.stop:
                discovered.append((first_overlap, indel))
    for _, indel in sorted(discovered, key=itemgetter(0)):
        yield indel


def _eligible(read, platforms) -> bool:
    if read.flag & (0x4 | 0x100 | 0x200) or not read.mapping_quality or read.reference_end is None or not read.cigartuples:
        return False
    if read.next_reference_id != read.reference_id and read.is_paired and not read.mate_is_unmapped:
        return False
    if abs(read.template_length) > MAX_INSERT:
        return False
    if read.has_tag("RG"):
        platform = platforms.get(read.get_tag("RG"), "")
        if "454" in platform or "ION" in platform:
            return False
    return read.query_sequence is not None and read.query_qualities is not None


def _soft_edges(read):
    left = right = 0
    for op, size in read.cigartuples:
        if op not in (4, 5, 6):
            break
        left += size if op == 4 else 0
    for op, size in reversed(read.cigartuples):
        if op not in (4, 5, 6):
            break
        right += size if op == 4 else 0
    return read.reference_start - left, read.reference_end + right


def _apply_window(reads, reference, variants, chrom, platforms, contig_length):
    if not reads or len(reads) >= MAX_READS:
        return
    selected = [read for read in reads if _eligible(read, platforms)]
    if not selected:
        return
    boundaries = [_soft_edges(read) for read in selected]
    # The bin starts at its first coordinate-ordered read, even if a later read soft-clips farther left.
    origin = max(0, boundaries[0][0] - PADDING)
    end = min(contig_length, max(last for _, last in boundaries) + PADDING)
    bases = reference.fetch(chrom, origin, end).upper().encode("ascii")
    qualities = bytes if native_scores() is not None else tuple
    local = [LocalRead(read.reference_start - origin, read.query_sequence.upper().encode("ascii"),
                       qualities(read.query_qualities), tuple(read.cigartuples), read.is_duplicate) for read in selected]
    known = _known_indels(chrom, min(read.reference_start for read in selected),
                          max(read.reference_end for read in selected), origin, variants, selected)
    decision = choose_realignment(bases, local, known)
    for index, placement in decision.placements.items():
        read = selected[index]
        old_start, old_cigar = read.reference_start, read.cigarstring
        read.reference_start = origin + placement.position
        read.cigartuples = list(placement.cigar)
        read.set_tag("OC", old_cigar)
        if read.reference_start != old_start:
            read.set_tag("OP", old_start + 1)
        if read.mapping_quality != 255:
            read.mapping_quality = min(254, read.mapping_quality + 10)
        keep_nm, keep_uq = read.has_tag("NM"), read.has_tag("UQ")
        if keep_nm or keep_uq:
            annotate_read(read, reference.fetch)
            if not keep_nm:
                read.set_tag("NM", None)
            if not keep_uq:
                read.set_tag("UQ", None)
        read.set_tag("MD", None)


def _write_records(source, reference, variants, output, allowed, targets, platforms):
    for chrom, regions in allowed.items():
        starts, stops = zip(*regions, strict=True)
        windows = targets.get(chrom, ())
        window_ends = [end for _, end in windows]
        # The first overlapping target owns the alignment, including reads spanning several targets.
        group = []
        current = None
        for read in source.fetch(chrom, starts[0], stops[-1]):
            first = read.reference_start
            last = read.reference_end or first + 1
            i = bisect_right(stops, first)
            if i == len(starts) or starts[i] >= last:
                continue
            if current is not None and first >= windows[current][1]:
                _apply_window(group, reference, variants, chrom, platforms, source.get_reference_length(chrom))
                for entry in group:
                    output.write(entry)
                group = []
                current = None
            hit = bisect_right(window_ends, first)
            if hit < len(windows) and windows[hit][0] < last:
                group.append(read)
                current = hit
            else:
                output.write(read)
        _apply_window(group, reference, variants, chrom, platforms, source.get_reference_length(chrom))
        for read in group:
            output.write(read)


def _repair_group(reads):
    paired = [read for read in reads if read.is_paired and not (read.is_secondary or read.is_supplementary)]
    pending = None
    for read in sorted(paired, key=lambda read: (read.reference_id, read.reference_start, read.is_reverse)):
        if (pending is not None and pending.reference_id == read.reference_id
                and read.reference_start <= max(pending.reference_start, pending.next_reference_start) + 2 * MAX_POSITION_MOVE):
            if read.is_read1 == pending.is_read1 or read.has_tag("OC") or pending.has_tag("OC"):
                # GATK consumes successive records with the same name, including two copies of one end.
                _set_mates(read, pending, True)
            elif (not (read.is_unmapped or pending.is_unmapped) and read.reference_end is not None
                  and pending.reference_end is not None and _five_prime(read) == _five_prime(pending)):
                pending.template_length, read.template_length = 1, -1
            pending = None
        else:
            movable = abs(read.template_length) <= MAX_INSERT and (
                read.mate_is_unmapped or read.reference_id == read.next_reference_id)
            pending = read if movable else None


def _repair_mates(source, output, work, header, *, threads, memory, coordinate_engine):
    import pysam

    names, repaired = (work / name for name in ("name.bam", "mates.bam"))
    options = ("--no-PG", "-@", str(threads), "-m", memory)
    if coordinate_engine == "python":
        from .alignment_order import sort_alignments
        from .coordinate_order import sort_coordinate_bam

        sort_alignments(source, names, work, memory, threads, record_program=False)
    else:
        pysam.sort("-n", *options, "-o", str(names), str(source))
    with pysam.AlignmentFile(str(names), "rb") as grouped:
        with pysam.AlignmentFile(str(repaired), "wb", header=header, threads=threads) as stream:
            for _, items in groupby(grouped.fetch(until_eof=True), key=lambda read: read.query_name):
                batch = list(items)
                _repair_group(batch)
                for read in batch:
                    stream.write(read)
    if coordinate_engine == "python":
        sort_coordinate_bam((repaired,), output, work, threads)
    else:
        pysam.sort(*options, "-o", str(output), str(repaired))


class _ShardBuffer:
    """Keep a single sortable run, then spill in original order if it grows too large."""

    def __init__(self, stack, raw, header, threads, memory):
        from .alignment_order import _records_per_run

        self.records = []
        self.limit = _records_per_run(memory)
        self.spill = None
        self.stack = stack
        self.args = (str(raw), "wb")
        self.options = dict(header=header, threads=threads)

    def write(self, read):
        if self.spill is None:
            self.records.append(read)
            if len(self.records) < self.limit:
                return
            import pysam

            self.spill = self.stack.enter_context(pysam.AlignmentFile(*self.args, **self.options))
            for entry in self.records:
                self.spill.write(entry)
            self.records.clear()
        else:
            self.spill.write(read)


def _buffered_repair(records, output, work, header, threads):
    import pysam
    from .alignment_order import _record_key
    from .coordinate_order import sort_coordinate_bam

    # Use exactly the same stable name/flag/HI ordering and pairing code.
    records.sort(key=_record_key)
    repaired = work / "mates.bam"
    with pysam.AlignmentFile(str(repaired), "wb", header=header, threads=threads,
                             format_options=[b"level=1"]) as stream:
        for _, items in groupby(records, key=lambda read: read.query_name):
            batch = list(items)
            _repair_group(batch)
            for read in batch:
                stream.write(read)
    records.clear()
    sort_coordinate_bam((repaired,), output, work, threads)


def write_realigned_bam(bam: Path, sequence: Path, selection: Path, target_list: Path, known: tuple[Path, ...],
                        output: Path, *, threads: int, memory: str, coordinate_engine: str = "samtools") -> None:
    import pysam

    output.parent.mkdir(parents=True, exist_ok=True)
    targets = _intervals(target_list)
    with TemporaryDirectory(prefix="realignment-", dir=output.parent) as directory, ExitStack() as files:
        work = Path(directory)
        raw, staged = (work / name for name in ("raw.bam", "final.bam"))
        source = files.enter_context(pysam.AlignmentFile(str(bam), "rb", threads=threads, require_index=True))
        reference = files.enter_context(pysam.FastaFile(str(sequence)))
        variants = [files.enter_context(pysam.VariantFile(str(path))) for path in known]
        header = source.header.to_dict()
        header.setdefault("HD", {}).update(SO="unsorted")
        header.setdefault("PG", []).append({"ID": "nextneopi.realign", "PN": "nextneopi"})
        platforms = {group["ID"]: group.get("PL", "").upper() for group in header.get("RG", ())}
        lengths = dict(zip(source.references, source.lengths, strict=True))
        allowed = defaultdict(list)
        for chrom, start, end in load_targets(selection, lengths):
            allowed[chrom].append((start - 1, end))
        buffered = coordinate_engine == "python" and os.environ.get("NEXTNEOPI_REALIGN_BUFFER", "native") == "native"
        with ExitStack() as writers:
            if buffered:
                stream = _ShardBuffer(writers, raw, header, threads, memory)
            else:
                stream = writers.enter_context(pysam.AlignmentFile(str(raw), "wb", header=header, threads=threads))
            _write_records(source, reference, variants, stream, allowed, targets, platforms)
        if buffered and stream.spill is None:
            _buffered_repair(stream.records, staged, work, header, threads)
            print("native-realign-buffer completed", flush=True)
        else:
            _repair_mates(raw, staged, work, header, threads=threads, memory=memory, coordinate_engine=coordinate_engine)
        staged.replace(output)
