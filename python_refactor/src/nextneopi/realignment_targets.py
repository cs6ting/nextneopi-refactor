"""Collect default GATK 3.8 local realignment target intervals."""

from bisect import bisect_right
from collections import defaultdict, deque
from contextlib import ExitStack
from dataclasses import dataclass
from heapq import heapify, heappop, heappush
from itertools import groupby
from pathlib import Path
from tempfile import NamedTemporaryFile

from .bqsr_estimate import adaptor_boundary
from .genome_intervals import load_targets
from .java_random import JavaRandom


MATCH_OPS = (0, 7, 8)
REJECTED_FLAGS = 0x4 | 0x100 | 0x200 | 0x400


@dataclass
class Site:
    indel: bool = False
    insert: bool = False
    point: bool = False
    known_end: int = -1


@dataclass
class Cluster:
    extension: int
    first: int = -1
    last: int = -1
    point: int = -1

    def extend(self, pos: int, site: Site, extension: int, window: int) -> None:
        if site.indel:
            if self.first < 0:
                self.first = pos
            self.last = pos + int(site.insert)
            self.extension = extension
        if site.point:
            if self.point >= 0 and pos - self.point < window:
                self.first = self.point if self.first < 0 else min(self.first, self.point)
                self.last = max(self.last, pos)
                self.extension = extension
            self.point = pos


def _variant_type(record):
    ref = record.ref
    types = set()
    insertion = False
    for alt in record.alts or ():
        if alt.startswith("<") or alt == "*" or any(char in alt for char in "[]"):
            types.add("symbolic")
        elif len(alt) != len(ref):
            types.add("indel")
            insertion |= len(ref) == 1 and len(alt) > 1 and alt[0] == ref[0]
        elif len(ref) == 1:
            types.add("snp")
        else:
            types.add("mnp")
    mixed = len(types) > 1
    return mixed or "indel" in types, insertion and len(record.alts) == 1, mixed or "snp" in types


def _read_cigar(read, add_site, add_coverage, contains, cutoff=None):
    cigar = read.cigartuples or ()
    if not cigar or read.reference_end is None or not any(op in MATCH_OPS for op, _ in cigar):
        return
    # Consecutive indels and terminal deletions are rejected by the locus iterator.
    operations = [op for op, _ in cigar if op not in (4, 5, 6)]
    if operations[0] == 2 or operations[-1] == 2 or any(a in (1, 2) and b in (1, 2) for a, b in zip(operations, operations[1:])):
        return
    start, end = read.reference_start, read.reference_end
    boundary = adaptor_boundary(read, end)
    left, right = start, min(end, cutoff) if cutoff is not None else end
    if boundary is not None and read.template_length <= 100:
        if read.is_reverse:
            left = boundary + 1
        else:
            right = min(right, boundary)
    cursor = block_start = start
    for i, (op, length) in enumerate(cigar):
        if op in MATCH_OPS:
            cursor += length
            if i + 1 < len(cigar) and cigar[i + 1][0] == 1 and left <= cursor - 1 < right and contains(cursor - 1):
                add_site(cursor - 1, True)
        elif op == 2:
            for position in range(max(left, cursor), min(cursor + length, right)):
                if contains(position):
                    add_site(position, False)
            cursor += length
        elif op == 3:
            if max(left, block_start) < min(right, cursor):
                add_coverage(max(left, block_start), min(right, cursor), end - 1)
            cursor += length
            block_start = cursor
    if max(left, block_start) < min(right, cursor):
        add_coverage(max(left, block_start), min(right, cursor), end - 1)


@dataclass(slots=True)
class _ActiveTargetRead:
    read: object
    stop: int
    done: bool = False


def _limit_read_depth(records, depth: int, random: JavaRandom):
    """Apply GATK's per-start reservoir and level overlapping read starts."""
    if depth < 1:
        yield from ((read, None) for read, _ in records)
        return

    active = defaultdict(dict)
    expiry = []
    pending = deque()
    serial = 0
    for position, batch in groupby(records, key=lambda item: item[0].reference_start):
        while expiry and expiry[0][0] <= position:
            _, key, sample = heappop(expiry)
            entry = active[sample].pop(key, None)
            if entry is not None:
                entry.done = True
        starts = defaultdict(list)
        seen = defaultdict(int)
        for read, sample in batch:
            retained = starts[sample]
            seen[sample] += 1
            if len(retained) < depth:
                retained.append(read)
            else:
                slot = random.integer(seen[sample])
                if slot < depth:
                    retained[slot] = read
        for sample, retained in sorted(starts.items(), key=lambda item: item[0] or ""):
            sample_active = active[sample]
            for read in retained:
                entry = _ActiveTargetRead(read, read.reference_end)
                sample_active[serial] = entry
                heappush(expiry, (entry.stop, serial, sample))
                pending.append(entry)
                serial += 1
            if len(sample_active) > depth:
                _level_active_reads(sample_active, depth, position, random)
        while pending and pending[0].done:
            entry = pending.popleft()
            yield entry.read, entry.stop
    yield from ((entry.read, entry.stop) for entry in pending)


def _level_active_reads(active, depth, position, random):
    stacks = [list(group) for _, group in groupby(active.items(), key=lambda item: item[1].read.reference_start)]
    sizes = [len(group) for group in stacks]
    remaining = len(active) - depth
    while remaining:
        before = remaining
        for index, size in enumerate(sizes):
            if size > 1:
                sizes[index] -= 1
                remaining -= 1
                if not remaining:
                    break
        if before == remaining:
            break
    for stack, size in zip(stacks, sizes, strict=True):
        if size == len(stack):
            continue
        order = list(range(len(stack)))
        for end in range(len(order) - 1, 0, -1):
            index = random.integer(end + 1)
            order[end], order[index] = order[index], order[end]
        for removed in order[size:]:
            key, entry = stack[removed]
            entry.stop = position
            entry.done = True
            del active[key]


def _target_rows(bam, variants, chrom, spans, length, groups, window, maximum, depth, random):
    starts, stops = zip(*spans, strict=True)

    def contains(pos):
        i = bisect_right(starts, pos) - 1
        return i >= 0 and pos < stops[i]

    sites = {}
    for source in variants:
        if chrom not in source.header.contigs:
            continue
        for record in source.fetch(chrom, starts[0], stops[-1]):
            indel, insert, point = _variant_type(record)
            for pos in range(max(starts[0], record.start), min(stops[-1], record.stop)):
                if not contains(pos):
                    continue
                if not (indel or point or pos in sites):
                    continue
                site = sites.setdefault(pos, Site())
                site.indel |= indel
                site.insert |= insert
                site.point |= point
                if site.indel:
                    site.known_end = record.stop - 1

    events = list(sites)
    heapify(events)
    upcoming, coverage = [], []

    def add_site(pos, insertion):
        if pos not in sites:
            heappush(events, pos)
            sites[pos] = Site()
        sites[pos].indel = True
        sites[pos].insert |= insertion

    def add_coverage(start, stop, extension):
        heappush(upcoming, (start, stop, extension))

    cluster = None

    def drain(before):
        nonlocal cluster, coverage
        while events and events[0] < before:
            pos = heappop(events)
            site = sites.pop(pos)
            while upcoming and upcoming[0][0] <= pos:
                _, stop, extension = heappop(upcoming)
                if stop > pos:
                    heappush(coverage, (-extension, stop))
            while coverage and coverage[0][1] <= pos:
                heappop(coverage)
            extension = max(site.known_end, -coverage[0][0] if coverage else -1)
            if extension < 0:
                continue
            if cluster is None or cluster.extension < pos:
                if cluster is not None and 0 <= cluster.first <= cluster.last < length and cluster.last - cluster.first < maximum:
                    yield cluster.first, cluster.last
                cluster = Cluster(extension)
            cluster.extend(pos, site, extension, window)
        # Recently arrived blocks remain eligible for a site exactly at the next start.
        while upcoming and upcoming[0][0] < before:
            _, stop, extension = heappop(upcoming)
            if stop > before:
                heappush(coverage, (-extension, stop))
        if len(coverage) > 4096:
            coverage = [item for item in coverage if item[1] > before]
            heapify(coverage)

    def input_reads():
        for read in bam.fetch(chrom, starts[0], stops[-1]):
            if read.flag & REJECTED_FLAGS or read.mapping_quality in (0, 255) or not read.reference_end:
                continue
            if read.is_paired and not read.mate_is_unmapped and read.next_reference_id != read.reference_id:
                continue
            sample, platform = groups.get(read.get_tag("RG"), (None, "")) if read.has_tag("RG") else (None, "")
            if "454" in platform:
                continue
            span = bisect_right(stops, read.reference_start)
            if span < len(starts) and starts[span] < read.reference_end:
                yield read, sample

    last_start = -1
    for read, cutoff in _limit_read_depth(input_reads(), depth, random):
        start = read.reference_start
        if start != last_start:
            yield from drain(start)
            last_start = start
        _read_cigar(read, add_site, add_coverage, contains, cutoff)
    yield from drain(length)
    if cluster is not None and 0 <= cluster.first <= cluster.last < length and cluster.last - cluster.first < maximum:
        yield cluster.first, cluster.last


def write_realignment_targets(bam: Path, interval_list: Path, known: tuple[Path, ...], output: Path, *,
                              window: int = 10, maximum: int = 500, depth: int = 1000) -> None:
    from pysam import AlignmentFile, VariantFile

    if window < 2 or maximum <= 0 or depth < 0:
        raise ValueError("Invalid realignment window, maximum interval size or coverage limit")
    output.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as files:
        reads = files.enter_context(AlignmentFile(str(bam), "rb", require_index=True))
        variants = [files.enter_context(VariantFile(str(source))) for source in known]
        lengths = dict(zip(reads.references, reads.lengths, strict=True))
        groups = {group["ID"]: (group.get("SM"), group.get("PL", "").upper())
                  for group in reads.header.to_dict().get("RG", ())}
        contigs = defaultdict(list)
        for chrom, start, end in load_targets(interval_list, lengths):
            contigs[chrom].append((start - 1, end))
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=output.parent, delete=False) as stream:
            temporary = Path(stream.name)
            files.callback(temporary.unlink, missing_ok=True)
            random = JavaRandom()
            for chrom, spans in contigs.items():
                for start, end in _target_rows(reads, variants, chrom, spans, lengths[chrom], groups,
                                               window, maximum, depth, random):
                    position = str(start + 1) if start == end else f"{start + 1}-{end + 1}"
                    stream.write(f"{chrom}:{position}\n")
        temporary.replace(output)
