"""Single-pass STAR junction counts for the two short-read presets."""
from dataclasses import dataclass
from .star_junction_index import _MOTIF
from .star_statistics import MappingStats


_COLLAPSED_LIMIT = 1_000_000
_ONE_READ_RESERVE = 1_000


@dataclass(slots=True)
class Junction:
    motif: int
    annotated: int
    unique: int = 0
    multiple: int = 0
    overhang: int = 0

    @property
    def group(self):
        return (self.motif + 1) // 2

    def passes(self, length):
        if self.annotated:
            return True
        total = self.unique + self.multiple
        # The two presets have identical minimum unique and total counts.
        return (total >= (3, 1, 1, 1)[self.group]
                and self.overhang >= (30, 12, 12, 12)[self.group]
                and (total > 3 or length <= (50000, 100000, 200000)[total - 1]))


class JunctionWriter:
    """Collapse mates and all alignments before merging batches.

    Advance on each input molecule before sorting. Consecutive molecules
    can have the same name and must still contribute separately.
    """
    def __init__(self, stream, index, output, *, progress=None, capacity=None):
        self.stream = stream
        self.header = stream.header
        self.index = index
        self.output = output
        self.stats = MappingStats()
        self.progress = progress
        self.capacity = capacity
        self.buffered = capacity.buffered if capacity is not None else 0
        self.junctions = {}
        self.pending = {}
        self.chimeric = False
        self.from_transcript = False

    def record_transcript(self, window, transcript, count):
        """Collect retained splice annotations before projecting onto BAM rows."""
        self.from_transcript = True
        for before, after in zip(transcript.exons, transcript.exons[1:]):
            if after.op == 3:
                key = window.contig, window.origin + before.stop, window.origin + after.g
                self._record(key, count == 1, min(before.length, after.length),
                             after.motif, int(after.annotated))

    def _record(self, key, unique, overhang, motif, annotated):
        # outputTranscriptSJ keeps the first occurrence's annotation and
        # updates only the shorter flank length on duplicate occurrences.
        first, flank, kind, known = self.pending.get(key, (unique, 0, motif, annotated))
        self.pending[key] = first, max(flank, overhang), kind, known

    def write_chimeric(self, row):
        # oneRead returns before normal SJ recording even when the two
        # chimeric ends are separate mates with neither an SA nor a 0x800 flag.
        self.chimeric = True
        return self.stream.write(row)

    def write(self, row):
        if not row.is_unmapped:
            if row.is_supplementary or row.has_tag("SA"):
                self.chimeric = True
            elif not self.chimeric and not self.from_transcript and "N" in (row.cigarstring or ""):
                self._collect(row)
        return self.stream.write(row)

    def _collect(self, row):
        start = self.index.chromosome_offsets[row.reference_id] + row.reference_start
        cigar = row.cigartuples
        unique = not row.has_tag("NH") or row.get_tag("NH") == 1
        for i, (operation, size) in enumerate(cigar):
            if operation == 3:
                left = next((n for op, n in reversed(cigar[:i]) if op in (0, 7, 8)), 0)
                right = next((n for op, n in cigar[i+1:] if op in (0, 7, 8)), 0)
                key = row.reference_id, start, start + size
                genome = self.index.genome
                end = start + size
                motif = getattr(self.index, "junction_motifs", {}).get((start, end))
                if motif is None:
                    motif = _MOTIF.get((bytes(genome[start:start+2]), bytes(genome[end-2:end])), 0)
                self._record(key, unique, min(left, right), motif, int((start, end) in self.index.junction_strands))
            if operation in (0, 2, 3, 7, 8):
                start += size

    def advance(self, *, final=False):
        if self.progress is not None:
            self.progress.report(self.stats)
        if not self.chimeric:
            self.buffered += len(self.pending)
            if self.buffered > _COLLAPSED_LIMIT:
                raise ValueError("STAR limitOutSJoneRead is too small")
            for key, (unique, overhang, motif, annotated) in self.pending.items():
                if key not in self.junctions:
                    self.junctions[key] = Junction(motif, annotated)
                    if self.capacity is not None:
                        self.capacity.remember(key[1], key[2])
                j = self.junctions[key]
                if j.motif != motif or j.annotated < annotated:
                    raise ValueError("Inconsistent STAR junction annotation within a batch")
                j.unique += int(unique)
                j.multiple += int(not unique)
                j.overhang = max(j.overhang, overhang)
        # The dictionary is collapsed eagerly. Track the corresponding number
        # of raw entries until mapChunk would have collapsed its buffer.
        full = self.buffered + _ONE_READ_RESERVE > _COLLAPSED_LIMIT
        if final or full:
            distinct = len(self.junctions) if self.capacity is None else len(self.capacity.seen)
            if distinct + 2 * _ONE_READ_RESERVE > _COLLAPSED_LIMIT:
                raise ValueError("STAR limitOutSJcollapsed is too small")
            # A worker may receive more shards. Its distinct count can only
            # grow, so the EOF bound is safe to check after each shard, but
            # only an actual capacity flush resets the raw occupancy.
            if full or self.capacity is None:
                self.buffered = distinct
            if final and self.capacity is not None:
                self.capacity.buffered = self.buffered
        self.pending.clear()
        self.chimeric = False
        self.from_transcript = False

    def finish(self):
        self.advance(final=True)
        self.stats.save(self.output.with_suffix(".stats.json"))
        with self.output.open("w") as stream:
            for key, j in self.junctions.items():
                print(*key, j.motif, j.annotated, j.unique, j.multiple, j.overhang, file=stream)


class JunctionCapacity:
    """Track one worker's SJ capacity across independently written shards."""

    def __init__(self):
        self.buffered = 0
        self.seen = set()

    def remember(self, start, end):
        # The donor is genome-wide. STAR stores the intron length as uint32.
        self.seen.add((int(start) << 32) | int(end - start))


def collapse(paths):
    merged = {}
    for path in paths:
        with path.open() as stream:
            for row in stream:
                chrom, start, end, motif, annot, unique, multiple, overhang = map(int, row.split())
                key = chrom, start, end
                if key not in merged:
                    merged[key] = Junction(motif, annot)
                j = merged[key]
                if j.motif != motif or j.annotated < annot:
                    raise ValueError("Inconsistent STAR junction annotation between batches")
                j.unique += unique
                j.multiple += multiple
                j.overhang = max(j.overhang, overhang)
    return merged


def filtered(junctions, *, limit=_COLLAPSED_LIMIT):
    # Both distance checks use all preliminary survivors, including annotated
    # junctions and junctions rejected at the opposite endpoint.
    candidates = sorted(k for k, j in junctions.items() if j.passes(k[2] - k[1]))
    if len(candidates) >= limit * 5:
        raise ValueError("STAR limitOutSJcollapsed is too small")
    rejected = set()
    for axis in (1, 2):
        ordered = candidates if axis == 1 else sorted(candidates, key=lambda k: k[2])
        for i, key in enumerate(ordered):
            j = junctions[key]
            if j.annotated:
                continue
            previous = ordered[i-1][axis] if i else 0
            following = ordered[i+1][axis] if i+1 < len(ordered) else 2**64 - 1
            if min(key[axis] - previous, following - key[axis]) < (10, 0, 5, 10)[j.group]:
                rejected.add(key)
    for key in candidates:
        if key not in rejected:
            yield key, junctions[key]


def write_table(index, batches, output):
    names = (index / "chrName.txt").read_text().splitlines()
    offsets = list(map(int, (index / "chrStart.txt").read_text().split()))
    merged = collapse(path.with_suffix(".sj") for path in batches)
    with output.open("w") as stream:
        for (chrom, start, end), j in filtered(merged):
            strand = 2 - j.motif % 2 if j.motif else 0
            print(names[chrom], start + 1 - offsets[chrom], end - offsets[chrom],
                  strand, j.motif, j.annotated, j.unique, j.multiple, j.overhang,
                  sep="\t", file=stream)
