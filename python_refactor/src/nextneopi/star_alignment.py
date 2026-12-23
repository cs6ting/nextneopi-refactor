"""Search a STAR 2.7.1a index for exact genomic and annotated-splice placements."""

import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass, replace
from functools import cache, cached_property, lru_cache, partial
from gc import collect
from heapq import heapify, heappop, heappush
from itertools import combinations, groupby, islice, pairwise, product, takewhile
import json
from math import ceil, log2
from mmap import ACCESS_READ, mmap
from pathlib import Path
import re
from struct import unpack_from

from pysam import AlignedSegment, AlignmentFile, FastxFile, qualitystring_to_array

from .star_chimeric import (
    ChimeraScoring, _alignment_row, _legacy_join_has_exon_overhang, _raw_chimeric_bounds, _trim_legacy_window_chimera,
    _REVERSE as _RC, _failed_qc, _search_bases, _write_exact_paired_legacy_chimera,
    alignment_edit_distance, fallback_records,
)
from .star_junction_index import _MOTIF
from .star_paired import write_paired_windows
from .star_seed_search import longest_interval
from .star_stitch import _PAIRED_QUERY_MAX, stitch_windows

try:
    import numpy as np

    from ._star_seed_array import clipped_substitution_seeds as _array_clipped_substitution_seeds
    from ._star_seed_array import exact_range as _array_exact_range
    from ._star_seed_array import longest_prefix as _array_longest_prefix
    from ._star_seed_array import project_exact_hits as _array_project_exact_hits
    from ._star_seed_array import seed_events as _array_seed_events
    from ._star_seed_array import substitution_seeds as _array_substitution_seeds
    from ._star_seed_array import terminal_ranges as _array_terminal_ranges
    from ._star_seed_array import forward_reference_hits as _array_forward_reference_hits
    from ._star_seed_window import project_anchors as _project_anchors
    from ._star_seed_window import restrict_to_windows as _restrict_to_windows
    from ._star_splice_array import walk_exact_splices as _array_walk_exact_splices
    from ._star_splice_array import walk_splice_prefixes as _array_walk_splice_prefixes
except ImportError:
    _array_clipped_substitution_seeds = None
    _array_exact_range = None
    _array_longest_prefix = None
    _array_project_exact_hits = None
    _array_seed_events = None
    _array_substitution_seeds = None
    _array_terminal_ranges = None
    _array_forward_reference_hits = None
    _project_anchors = _restrict_to_windows = None
    _array_walk_exact_splices = None
    _array_walk_splice_prefixes = None


_ENCODE = bytes.maketrans(b"ACGTacgt", bytes((*range(4), *range(4))))
_COMPLEMENT = bytes.maketrans(bytes(range(4)), bytes(reversed(range(4))))
_REVERSE_BASES = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
_BASES = b"ACGTacgt"
_BASES_WITH_UNKNOWN = _BASES + b"Nn"
_BASE_CODE = {base: number % 4 for number, base in enumerate(_BASES)}
_ENCODE_UNKNOWN = bytes(_BASE_CODE.get(symbol, 4) for symbol in range(256))
_SPACER = 5
_ANNOTATED_OVERHANG_MIN = 3
_NOVEL_OVERHANG_MIN = 5
_INTRON_MIN = 21
_MAX_WINDOW_GAP = 589_824
_WINDOW_BITS = 16
_WINDOW_ANCHOR_BINS = 9
_WINDOW_FLANK_BINS = 4
_WINDOW_ANCHOR_LIMIT = 50
_WINDOW_SEED_LIMIT = 50
_WINDOWS_PER_READ = 10_000
_SEEDS_PER_READ = 1_000
_MAX_SHARED_INSERTION = 12
_EXPRESSION_STITCH_MISMATCHES = (0, -1, 0, 0)
_CHIMERIC_STITCH_MISMATCHES = (5, -1, 5, 5)
_NOVEL_SCORING = (0, 0, -4, -4, -8, -8)
_SEED_RUN = re.compile(rb"[ACGTacgt]{12,}")
_NOVEL_MOTIFS = {}
for (_donor, _acceptor), _motif in _MOTIF.items():
    _NOVEL_MOTIFS.setdefault(_donor, []).append((_acceptor, _NOVEL_SCORING[_motif - 1]))


def _queries_with_known_bases(read: bytes):
    if b"N" not in read and b"n" not in read:
        yield read
        return
    unknown = [i for i, base in enumerate(read) if base in b"Nn"]
    if len(unknown) <= 2:
        modified = bytearray(read)
        for bases in product(b"ACGT", repeat=len(unknown)):
            for i, base in zip(unknown, bases, strict=True):
                modified[i] = base
            yield bytes(modified)


class _ExactSplicePrefix:
    """Reuse exact extension along the same reference diagonal for terminal cuts."""

    def __init__(self, read):
        self.query = read.translate(_ENCODE)
        self.lengths = {}

    def length(self, genome, position, boundary, offset):
        key = position, boundary, offset
        if key not in self.lengths:
            query = self.query[offset:]
            subject = genome[position:min(boundary, position + len(query))]
            if b"\x04" in subject:
                length = next((i for i, (a, b) in enumerate(zip(query, subject)) if a != b and b != 4),
                              len(subject))
            else:
                difference = int.from_bytes(query[:len(subject)], "big") ^ int.from_bytes(subject, "big")
                length = len(subject) - (difference.bit_length() + 7) // 8
            self.lengths[key] = length
        return self.lengths[key]


def _close_index_mapping(mapping):
    try:
        mapping.close()
    except BufferError:
        # First-time JIT dispatch can leave unreachable frames holding array views.
        collect()
        mapping.close()


class _PackedArray:
    def __init__(self, source, bits: int, *, offset: int = 0):
        self.source = source
        self.bits = bits
        self.offset = offset
        self.mask = (1 << bits) - 1
        self.size = ((len(source) - offset) * 8) // bits

    def __getitem__(self, index: int) -> int:
        byte, shift = divmod(index * self.bits, 8)
        begin = self.offset + byte
        if begin + 8 <= len(self.source):
            word, = unpack_from("<Q", self.source, begin)
        else:
            word = int.from_bytes(self.source[begin:], "little")
        return (word >> shift) & self.mask


@dataclass(frozen=True, slots=True)
class StarPlacement:
    contig: int
    blocks: tuple[tuple[int, int], ...]
    reverse: bool
    junction_score: int | None = None
    mismatches: int = 0
    clip_left: int = 0
    clip_right: int = 0
    clipped_ambiguous: int = 0
    gap_cost: int = 0
    gap_cigar: tuple[tuple[int, int], ...] = ()

    @property
    def start(self) -> int:
        return self.blocks[0][0]

    @property
    def end(self) -> int:
        return self.blocks[-1][1]

    @property
    def cigar(self) -> tuple[tuple[int, int], ...]:
        if self.gap_cigar:
            return self.gap_cigar
        operations = [(4, self.clip_left)] if self.clip_left else []
        cursor = self.start
        for first, last in self.blocks:
            if first > cursor:
                operations.append((3, first - cursor))
            operations.append((0, last - first))
            cursor = last
        if self.clip_right:
            operations.append((4, self.clip_right))
        return tuple(operations)


@dataclass(frozen=True, slots=True)
class _IndexedAcceptorSeed:
    query_start: int
    start: int
    width: int
    upstream: tuple[int, int]


def _best_end_clip(scores, limit: int, *, prefer_short_extension: bool = False) -> int:
    best = total = size = 0
    for clipped, score in enumerate(scores, 1):
        if clipped > limit:
            break
        total += score
        # STAR extends from the seed and records only a strictly better score.
        # Scanning from the terminal base reverses the order of equal scores.
        if total < best or (prefer_short_extension and total == best):
            best, size = total, clipped
    return size


def _bounded_mismatches(query: bytes, target: bytes, maximum: int) -> int:
    if query == target:
        return 0
    count = 0
    for a, b in zip(query, target, strict=True):
        if a != b and a < 4 and b < 4:
            count += 1
            if count > maximum:
                break
    return count


def _same_prefix(first: bytes, second: bytes) -> int:
    for i, (a, b) in enumerate(zip(first, second)):
        if a != b:
            return i
    return min(len(first), len(second))


def _one_gap(query: bytes, subject: bytes):
    shared = min(len(query), len(subject))
    right = _same_prefix(query[::-1], subject[::-1])
    split = max(1, shared - right)
    if split >= shared or split > _same_prefix(query, subject):
        return None
    difference = len(query) - len(subject)
    operation = 1 if difference > 0 else 2
    return (0, split), (operation, abs(difference)), (0, shared - split)


def _insertion_split(placement: StarPlacement, cigar, query, subject, anchors):
    (_, minimum), (_, length), (_, _) = cigar
    maximum = min(len(subject) - 1, _same_prefix(query, subject))
    leading, trailing = [], []
    for query_start, genomic_start, size in anchors:
        offset = 0
        for start, end in placement.blocks:
            if start <= genomic_start < end:
                genomic = offset + genomic_start - start
                if query_start == genomic and minimum <= query_start + size <= maximum:
                    leading.append(query_start + size)
                elif query_start - genomic == length and minimum <= query_start <= maximum:
                    trailing.append(query_start)
                break
            offset += end - start
    split = max(leading) if leading else min(trailing, default=maximum)
    return (0, split), (1, length), (0, len(subject) - split)


def _add_splice_to_gap_cigar(cigar, blocks):
    if len(blocks) == 1:
        return cigar
    boundary = blocks[0][1] - blocks[0][0]
    intron = blocks[1][0] - blocks[0][1]
    position = 0
    result = []
    for operation, size in cigar:
        next_position = position + (size if operation != 1 else 0)
        if position == boundary:
            result.append((3, intron))
            boundary = -1
        if position < boundary < next_position:
            if operation != 0:
                return ()
            result.extend(((0, boundary - position), (3, intron), (0, next_position - boundary)))
            boundary = -1
        else:
            result.append((operation, size))
        position = next_position
    return tuple(result)


def _append_operation(cigar, operation: int, length: int):
    if not length:
        return cigar
    if cigar and cigar[-1][0] == operation:
        return (*cigar[:-1], (operation, cigar[-1][1] + length))
    return (*cigar, (operation, length))


@dataclass(frozen=True, slots=True)
class StarSeed:
    start: int
    length: int
    first: int
    last: int
    backwards: bool


@dataclass(frozen=True, slots=True)
class _AcceptorWindow:
    first: int
    stop: int
    hits: tuple[int, ...]


def _compare_seed(index, suffixes, query, size, rank, strand, known):
    """Scalar equivalent of the packed reader's suffix comparison."""
    subject = index._suffix_sequence(rank, size)
    for i in range(known, size):
        if subject[i] != query[i]:
            return (-1 if subject[i] < query[i] else 1), i
    return 0, size


class _SeedWindowBins(defaultdict):
    """Only live window IDs are exposed to downstream transcript searches."""
    overflow_bins = frozenset()
    anchor_seeds = None


_INDEX_KEYS = frozenset("""
versionGenome genomeFastaFiles genomeSAindexNbases genomeChrBinNbits genomeSAsparseD
sjdbOverhang sjdbFileChrStartEnd sjdbGTFfile sjdbGTFchrPrefix sjdbGTFfeatureExon
sjdbGTFtagExonParentTranscript sjdbGTFtagExonParentGene sjdbInsertSave genomeFileSizes
""".split())


def _index_parameters(directory: Path, genome_size: int, sa_size: int):
    """Read the level-3 metadata produced by genomeParametersWrite.cpp."""
    settings = {}
    for row in (directory / "genomeParameters.txt").read_text().splitlines():
        fields = row.split()
        if fields[:2] == ["###", "GstrandBit"] and len(fields) >= 3:
            settings["GstrandBit"] = fields[2]
        if not fields or fields[0].startswith(("#", "//")):
            continue
        key = fields[0]
        if key not in _INDEX_KEYS:
            raise ValueError(f"Unsupported STAR 2.7.1a index parameter {key}")
        if len(fields) < 2:
            raise ValueError(f"Missing STAR index parameter value for {key}")
        if key in settings:
            raise ValueError(f"Duplicate STAR index parameter {key}")
        settings[key] = fields[1]
        if key == "genomeFileSizes":
            for value, size in zip(fields[1:3], (genome_size, sa_size)):
                if int(value) > 0 and int(value) != size:
                    raise ValueError("STAR genomeFileSizes differs from the mapped index files")
    if settings.get("versionGenome") != "2.7.1a":
        raise ValueError("STAR versionGenome 2.7.1a required")
    strand_bit = int(settings.get("GstrandBit", 0)) or max(32, genome_size.bit_length())
    return settings, strand_bit


def star_sort_limit(directory: Path) -> int:
    """Default limitBAMsortRAM without opening the index in the parent process."""
    genome_size = (directory / "Genome").stat().st_size
    sa_size = (directory / "SA").stat().st_size
    _, strand_bit = _index_parameters(directory, genome_size, sa_size)
    with (directory / "SAindex").open("rb") as stream:
        width, = unpack_from("<Q", stream.read(8))
        if not 1 <= width <= 16:
            raise ValueError(f"Unsupported STAR suffix prefix width: {width}")
        stream.seek(8 * (width + 1))
        prefixes, = unpack_from("<Q", stream.read(8))
    suffixes = sa_size * 8 // (strand_bit + 1)
    if min(prefixes, suffixes) < 1:
        raise ValueError("Empty STAR suffix or prefix index")
    # PackedArray::defineBits counts the full final 64-bit load.
    return (genome_size + (suffixes - 1) * (strand_bit + 1) // 8 + 8
            + (prefixes - 1) * (strand_bit + 3) // 8 + 8)


class StarSuffixIndex:
    def __init__(self, directory: Path, genome, suffixes, prefixes):
        self.names = tuple(takewhile(bool, (directory / "chrName.txt").read_text().splitlines()))
        self.lengths = tuple(map(int, (directory / "chrLength.txt").read_text().split()))
        self.chromosome_offsets = tuple(map(int, (directory / "chrStart.txt").read_text().split()))
        if (not self.names or len(self.names) != len(self.lengths)
                or len(self.chromosome_offsets) != len(self.names) + 1
                or self.chromosome_offsets[0] or self.chromosome_offsets[-1] > len(genome)):
            raise ValueError("Invalid STAR genome coordinates")
        settings, self.strand_bit = _index_parameters(directory, len(genome), len(suffixes))
        self.sparse = int(settings.get("genomeSAsparseD", 1))
        self.window_bits = min(_WINDOW_BITS, int(settings.get("genomeChrBinNbits", 18)))
        if self.sparse < 1 or self.window_bits < 0:
            raise ValueError("Invalid STAR genome sampling or chromosome bin size")
        self.strand_flag = 1 << self.strand_bit
        self.genome = genome
        self.suffixes = _PackedArray(suffixes, self.strand_bit + 1)
        prefix_width, = unpack_from("<Q", prefixes)
        if not 1 <= prefix_width <= 16:
            raise ValueError(f"Unsupported STAR suffix prefix width: {prefix_width}")
        self.prefix_offsets = unpack_from(f"<{prefix_width + 1}Q", prefixes, 8)
        self._index_arrays = None
        self._suffix_ranges = lru_cache(maxsize=1024)(self._query_suffix_range)
        self._exact_hits = lru_cache(maxsize=256)(self._query_exact_placements)
        self._forward_splice_seeds = lru_cache(maxsize=256)(self._query_forward_splice_seeds)
        self._retained_seed_windows = lru_cache(maxsize=4)(lambda reads: _build_rescue_seed_windows(self, reads))
        self.seed_pieces = lru_cache(maxsize=4)(self.seed_pieces)
        self.alignment_windows = lru_cache(maxsize=4)(self.alignment_windows)
        self._cached_window_transcripts = lru_cache(maxsize=8)(partial(_build_legacy_window_transcripts, self))
        self.prefixes = _PackedArray(prefixes, self.strand_bit + 3, offset=8 * (prefix_width + 2))
        if self.prefix_offsets[-1] > self.prefixes.size:
            raise ValueError("Truncated STAR SAindex")
        self.prefix_width = prefix_width
        self.suffix_mask = (self.strand_flag << 1) - 1
        self.ambiguous_prefix = self.strand_flag << 1
        self.absent_prefix = self.strand_flag << 2
        self.overhang = 0
        self.junctions = ()
        self.junction_strands = {}
        self.junction_motifs = {}
        self.junction_repeats = {}
        self.junction_left_edges = {}
        self._donor_graph = None
        self._splice_arrays = None
        if self.chromosome_offsets[-1] < len(genome):
            with (directory / "sjdbInfo.txt").open() as table:
                count, self.overhang = map(int, table.readline().split())
                # STAR stores noncanonical indices at the left edge of the equivalent repeat.
                annotated = []
                for begin, end, motif, left, right, strand in (map(int, row.split()) for row in table if row.strip()):
                    # Genome::genomeLoad stores these four fields in uint8 arrays.
                    motif, left, right, strand = (x & 0xff for x in (motif, left, right, strand))
                    offset = left if not motif else 0
                    coordinates = begin + offset, end + 1 + offset
                    annotated.append(coordinates)
                    self.junction_strands[coordinates] = strand
                    self.junction_motifs[coordinates] = motif
                    if left or right:
                        self.junction_repeats[coordinates] = left, right
                        if not motif and left:
                            self.junction_left_edges[begin, end + 1] = coordinates
                self.junctions = tuple(annotated)
            if len(self.junctions) != count or len(genome) - self.chromosome_offsets[-1] != count * self.junction_length:
                raise ValueError("Inconsistent STAR splice-junction index")

    @classmethod
    @contextmanager
    def open(cls, directory: Path):
        with ExitStack() as resources:
            arrays = []
            for name in ("Genome", "SA", "SAindex"):
                raw = resources.enter_context((directory / name).open("rb"))
                mapping = mmap(raw.fileno(), 0, access=ACCESS_READ)
                resources.callback(_close_index_mapping, mapping)
                arrays.append(mapping)
            index = cls(directory, *arrays)
            if _array_longest_prefix is not None:
                index._index_arrays = (*[np.frombuffer(mapping, dtype=np.uint8) for mapping in arrays],
                                       np.asarray(index.prefix_offsets, dtype=np.int64))
            try:
                yield index
            finally:
                index._splice_arrays = None
                index._index_arrays = None

    @property
    def junction_length(self) -> int:
        return 2 * self.overhang + 1

    def known_splice(self, contig: int, donor: int, acceptor: int) -> bool:
        if self._donor_graph is None:
            self._donor_graph = sorted(self.junctions)
        start = self.chromosome_offsets[contig]
        junction = start + donor, start + acceptor
        at = bisect_left(self._donor_graph, junction)
        return at < len(self._donor_graph) and self._donor_graph[at] == junction

    def splice_strands(self, placement: StarPlacement) -> int:
        origin = self.chromosome_offsets[placement.contig]
        strands = 0
        for (_, donor), (acceptor, _) in pairwise(placement.blocks):
            start, end = origin + donor, origin + acceptor
            direction = self.junction_strands.get((start, end))
            if direction is None:
                motif = _MOTIF.get((self.genome[start:start + 2], self.genome[end - 2:end]), 0)
                direction = 2 - motif % 2 if motif else 0
            strands |= direction
        return strands

    def valid_splice_overhangs(self, placement: StarPlacement) -> bool:
        origin = self.chromosome_offsets[placement.contig]
        if placement.gap_cigar:
            junctions = []
            coordinate = origin + placement.start
            cigar = placement.cigar
            for i, (op, width) in enumerate(cigar):
                if op == 3:
                    left = cigar[i - 1][1] if i and cigar[i - 1][0] in (0, 7, 8) else 0
                    right = cigar[i + 1][1] if i + 1 < len(cigar) and cigar[i + 1][0] in (0, 7, 8) else 0
                    junctions.append((coordinate, coordinate + width, left, right))
                if op in (0, 2, 3, 7, 8):
                    coordinate += width
        else:
            junctions = [(origin + donor, origin + acceptor, donor - left, right - acceptor)
                         for (left, donor), (acceptor, right) in pairwise(placement.blocks)]
        chrom_end = origin + self.lengths[placement.contig]
        for donor, acceptor, left, right in junctions:
            if (donor, acceptor) in self.junction_strands:
                continue
            if min(left, right) < _NOVEL_OVERHANG_MIN:
                return False
            # Repeated bases on both sides make the splice boundary ambiguous.
            # STAR requires the minimum overhang past the entire repeated run.
            left_shift = right_shift = 0
            while left_shift <= left and donor > origin + left_shift:
                if not self.genome[donor - 1 - left_shift] == self.genome[acceptor - 1 - left_shift] < 4:
                    break
                left_shift += 1
            while right_shift <= right and acceptor + right_shift < chrom_end:
                if not self.genome[donor + right_shift] == self.genome[acceptor + right_shift] < 4:
                    break
                right_shift += 1
            if (self.genome[donor:donor + 2], self.genome[acceptor - 2:acceptor]) not in _MOTIF:
                right_shift += left_shift
                left_shift = 0
            if left < _NOVEL_OVERHANG_MIN + left_shift or right < _NOVEL_OVERHANG_MIN + right_shift:
                return False
        return True

    def _prefix_flags(self, query: bytes) -> tuple[int, int, bool]:
        width = min(len(query), self.prefix_width)
        rank = 0
        for base in query[:width]:
            rank = (rank << 2) | base
        rank += self.prefix_offsets[width - 1]
        low = self.prefixes[rank]
        if low & self.absent_prefix:
            return 0, 0, False
        high = (self.prefixes[rank + 1] & self.suffix_mask
                if rank + 1 < self.prefix_offsets[width] else self.suffixes.size)
        return low & self.suffix_mask, high, bool(low & self.ambiguous_prefix)

    def _prefix_range(self, query: bytes) -> tuple[int, int]:
        first, last, _ = self._prefix_flags(query)
        return first, last

    def _suffix_sequence(self, index: int, width: int) -> bytes:
        packed = self.suffixes[index]
        if packed & self.strand_flag:
            end = len(self.genome) - (packed & (self.strand_flag - 1))
            result = self.genome[max(0, end - width):end][::-1].translate(_COMPLEMENT)
        else:
            result = self.genome[packed:packed + width]
        return result.ljust(width, bytes((_SPACER,)))

    def suffix_range(self, read: bytes) -> tuple[int, int]:
        """Return the half-open suffix interval for an exact non-ambiguous seed."""
        return self._suffix_ranges(read)

    def _query_suffix_range(self, read: bytes) -> tuple[int, int]:
        if not read or read.translate(None, _BASES):
            return 0, 0
        query = read.translate(_ENCODE)
        if self._index_arrays is not None:
            return _array_exact_range(*self._index_arrays, np.frombuffer(query, dtype=np.uint8),
                                      self.strand_bit, self.suffixes.size)
        first, last = self._prefix_range(query)

        low = self._lower_suffix(query, first, last)
        first = low
        high = last
        while low < high:
            middle = (low + high) // 2
            if self._suffix_sequence(middle, len(query)) <= query:
                low = middle + 1
            else:
                high = middle
        return first, low

    def _lower_suffix(self, query: bytes, low: int, high: int) -> int:
        while low < high:
            middle = (low + high) // 2
            if self._suffix_sequence(middle, len(query)) < query:
                low = middle + 1
            else:
                high = middle
        return low

    def longest_seed(self, read: bytes) -> tuple[int, int, int]:
        """Find the longest exact prefix and every index suffix that supports it."""
        if not read or read.translate(None, _BASES):
            return 0, 0, 0
        query = read.translate(_ENCODE)
        if self._index_arrays is not None:
            return _array_longest_prefix(*self._index_arrays, np.frombuffer(query, dtype=np.uint8),
                                         self.strand_bit, self.suffixes.size)
        width = min(self.prefix_width, len(query))
        while width > 0:
            first, last, marked = self._prefix_flags(query[:width])
            if first < last:
                if not marked and width < self.prefix_width:
                    return width, first, last
                if not marked and first + 1 == last:
                    _, size = _compare_seed(self, self.suffixes, query, len(query), first, self.strand_bit, width)
                    return size, first, last
                return longest_interval(_compare_seed, self, self.suffixes, query, self.strand_bit,
                                        first, last, 0 if marked else width)
            width -= 1
        return 0, 0, 0

    def seed_pieces(self, reads: tuple[bytes, bytes]) -> tuple[StarSeed, ...]:
        """Reproduce the ordinary short-read prefix/suffix seed search in read order."""
        combined = reads[0] + b"N" + reads[1].translate(_REVERSE_BASES)[::-1]
        pieces = {}
        sparse = getattr(self, "sparse", 1)
        if self._index_arrays is not None:
            encoded = np.frombuffer(combined.translate(_ENCODE_UNKNOWN), dtype=np.uint8)
            events = _array_seed_events(*self._index_arrays, encoded, self.strand_bit, self.suffixes.size, sparse)
            for start, size, first, last, backwards in events:
                key = start, -size
                if key in pieces:
                    continue
                pieces[key] = StarSeed(start, size, first, last, bool(backwards))
                if len(pieces) > _SEEDS_PER_READ:
                    raise ValueError("STAR seedPerReadNmax exceeded by distinct seed pieces")
            return tuple(pieces[key] for key in sorted(pieces))
        for match_number, match in enumerate(_SEED_RUN.finditer(combined)):
            if match_number == 10:
                break
            segment = match[0]
            rest = segment.translate(_REVERSE_BASES)[::-1]
            starts = len(segment) // 50 + 1 if len(segment) > 50 else 1
            stride = len(segment) // starts
            forward_complete = False
            for backwards, query in enumerate((segment, rest)):
                for start in range(starts):
                    if backwards and start == 0 and forward_complete:
                        continue
                    position = start * stride
                    while position + 5 < len(query):
                        offsets = [(distance, *self.longest_seed(query[position + distance:]))
                                   for distance in range(min(sparse, len(query) - position))]
                        best = max(distance + size for distance, size, _, _ in offsets)
                        for distance, size, first, last in offsets:
                            if not size or distance + size != best or last - first > 10_000:
                                continue
                            original = (match.end() - position - best if backwards
                                        else match.start() + position + distance)
                            pieces.setdefault((original, size), StarSeed(original, size, first, last, bool(backwards)))
                            if len(pieces) > _SEEDS_PER_READ:
                                raise ValueError("STAR seedPerReadNmax exceeded by distinct seed pieces")
                        if not backwards and not position and match.start() + best == len(segment):
                            forward_complete = True
                        position += max(1, best)
        return tuple(pieces[key] for key in sorted(pieces, key=lambda x: (x[0], -x[1])))

    def indel_anchors(self, reads: tuple[bytes, bytes], *, acceptor_anchors=None):
        """Retain the short-read seed geometry used to place equivalent insertions."""
        by_mate = defaultdict(set), defaultdict(set)
        for seed in self.seed_pieces(reads):
            if seed.last - seed.first > 300:
                continue
            mate = 0 if seed.start < len(reads[0]) else 1
            read_offset = seed.start - (len(reads[0]) + 1 if mate else 0)
            for raw in range(seed.first, seed.last):
                hit = self._placement(self.suffixes[raw], seed.length, minimum_overhang=1)
                if hit is None:
                    continue
                reverse_template = hit.reverse != seed.backwards
                reverse_mate = reverse_template != bool(mate)
                offset = len(reads[mate]) - read_offset - seed.length if reverse_template else read_offset
                by_mate[mate][(hit.contig, reverse_mate)].add((offset, hit.start, seed.length))
                if acceptor_anchors is not None and len(hit.blocks) == 2:
                    (first, donor), (acceptor, last) = hit.blocks
                    acceptor_anchors[mate][(hit.contig, reverse_mate)].add(
                        _IndexedAcceptorSeed(offset + donor - first, acceptor, last - acceptor, (first, donor)))
        return by_mate

    def alignment_windows(self, reads: tuple[bytes, bytes]):
        """Return STAR's seed-window creation order for short paired reads."""
        occupied = _SeedWindowBins(dict)
        windows = {}
        next_id = 0
        bits = getattr(self, "window_bits", _WINDOW_BITS)
        overflow = _WINDOWS_PER_READ - 1
        seeds = self.seed_pieces(reads)
        if getattr(self, "_index_arrays", None) is not None:
            # Retention visits these anchors again, in the original seed order.
            # Keep the complete projection even if window allocation stops early.
            occupied.anchor_seeds = seeds
            occupied.anchor_hits = _anchor_window_hits(self, seeds)
        for i, seed in enumerate(seeds):
            if seed.last - seed.first > _WINDOW_ANCHOR_LIMIT:
                continue
            hits = occupied.anchor_hits[i] if occupied.anchor_seeds is not None else _seed_window_hits(self, seed)
            for contig, strand, blocks in hits:
                key = contig, strand
                bins = occupied[key]
                for start, _ in blocks:
                    center = start >> bits
                    if center in bins:
                        continue
                    near_left = next((center - j for j in range(1, _WINDOW_ANCHOR_BINS + 1)
                                      if center - j in bins), None)
                    near_right = next((center + j for j in range(1, _WINDOW_ANCHOR_BINS + 1)
                                       if center + j in bins), None)
                    left, right = bins.get(near_left), bins.get(near_right)
                    if left is None and right is None:
                        # Write WC and the bin before testing capacity. Each
                        # overflow overwrites the same WC slot, leaving older
                        # occupied bins pointing at that shared slot.
                        windows[next_id] = key, center, center
                        bins[center] = next_id
                        if next_id == overflow:
                            break
                        next_id += 1
                        continue
                    current = left if left is not None else right
                    low = windows[left][1] if left is not None else center
                    high = near_right if right is not None else center
                    if right is not None:
                        # The right boundary is the end of this occupied run,
                        # even when WC now refers to a later overflowing bin.
                        while bins.get(high + 1) == right:
                            high += 1
                    # A stale WC start is metadata only. The bins that change
                    # begin immediately after the observed left neighbor.
                    begin = near_left + 1 if left is not None else center
                    for position in range(begin, high + 1):
                        bins[position] = current
                    windows[current] = windows[current][0], low, high
                    if left is not None and right is not None:
                        windows[right] = windows[right][0], 1, 0
                else:
                    continue
                # Stop this seed's suffix scan (including an acceptor after
                # an overflowing donor). Later seeds may extend older windows.
                break
        for rank, (key, low, high) in sorted(windows.items()):
            if rank == overflow or low > high:
                continue
            bins = occupied[key]
            end = (self.lengths[key[0]] - 1) >> bits
            for position in range(max(0, low - _WINDOW_FLANK_BINS), low):
                bins[position] = rank
            for position in range(high + 1, min(end, high + _WINDOW_FLANK_BINS) + 1):
                bins[position] = rank
        if overflow in windows:
            # createExtendWindowsWithAlign reduces nW, but does not clear
            # winBin. Keep only the spill bins still present after merges and
            # flank expansion. They receive seeds but have no recursive window.
            occupied.overflow_bins = frozenset(
                (key, position) for key, bins in occupied.items()
                for position, rank in bins.items() if rank == overflow)
            for key, position in occupied.overflow_bins:
                del occupied[key][position]
        return occupied

    def _placement(self, packed: int, width: int, *,
                   minimum_overhang: int = _ANNOTATED_OVERHANG_MIN) -> StarPlacement | None:
        reverse = bool(packed & self.strand_flag)
        start = len(self.genome) - (packed & (self.strand_flag - 1)) - width if reverse else packed
        if start < 0 or start + width > len(self.genome):
            return None
        if start >= self.chromosome_offsets[-1]:
            row, relative = divmod(start - self.chromosome_offsets[-1], self.junction_length)
            left = self.overhang - relative
            if min(left, width - left) < minimum_overhang or relative + width >= self.junction_length:
                return None
            donor, acceptor = self.junctions[row]
            blocks = ((donor - left, donor), (acceptor, acceptor + width - left))
        else:
            blocks = ((start, start + width),)
        chrom = bisect_right(self.chromosome_offsets, blocks[0][0]) - 1
        offset = self.chromosome_offsets[chrom]
        if chrom < 0 or blocks[-1][1] > offset + self.lengths[chrom]:
            return None
        return StarPlacement(chrom, tuple((a - offset, b - offset) for a, b in blocks), reverse)

    def exact_placements(self, read: bytes, *, max_suffixes: int = 1000) -> tuple[StarPlacement, ...]:
        return self._exact_hits(read, max_suffixes)

    def _query_exact_placements(self, read: bytes, max_suffixes: int) -> tuple[StarPlacement, ...]:
        first, last = self.suffix_range(read)
        return self._placements_in_range(first, last, len(read), max_suffixes)

    def _placements_in_range(self, first, last, width, max_suffixes, *, unique_limit=None):
        if last - first > max_suffixes:
            return ()
        if self._index_arrays is not None and last - first >= 4:
            rows = _array_project_exact_hits(
                self._index_arrays[1], len(self.genome), self.strand_bit, first, last, width,
                *self._placement_arrays, self.overhang, self.junction_length, _ANNOTATED_OVERHANG_MIN,
            )
            if unique_limit is None:
                placements = {(chrom, lo, reverse, hi, second, end)
                              for chrom, lo, hi, second, end, reverse in rows.tolist()}
            else:
                placements = set()
                for chrom, lo, hi, second, end, reverse in rows.tolist():
                    placements.add((chrom, lo, reverse, hi, second, end))
                    if len(placements) > unique_limit:
                        break
            return tuple(StarPlacement(chrom, ((lo, hi), (second, end)) if second >= 0 else ((lo, hi),),
                                       bool(reverse)) for chrom, lo, reverse, hi, second, end in sorted(placements))
        else:
            matches = {placement for i in range(first, last)
                       if (placement := self._placement(self.suffixes[i], width)) is not None}
        return tuple(sorted(matches, key=lambda x: (x.contig, x.start, x.reverse, x.blocks)))

    @cached_property
    def _placement_arrays(self):
        return (np.asarray(self.chromosome_offsets, dtype=np.int64),
                np.asarray(self.lengths, dtype=np.int64),
                np.asarray(self.junctions, dtype=np.int64).reshape(-1, 2))

    def ambiguity_tolerant_placements(self, read: bytes, *, max_suffixes: int = 1000) -> set[StarPlacement]:
        """Allow up to two ambiguous read bases without scoring them as matches."""
        placements = set()
        for concrete in _queries_with_known_bases(read):
            placements.update(self.exact_placements(concrete, max_suffixes=max_suffixes))
        return placements

    def _capped_chimeric_exact(self, read, maximum, prepared):
        if prepared is not None:
            first, last = prepared
            if last - first <= maximum:
                return set()  # The lower cutoff was already projected.
            return set(self._placements_in_range(first, last, len(read), 1000, unique_limit=maximum))
        hits = set()
        for concrete in _queries_with_known_bases(read):
            first, last = self.suffix_range(concrete)
            # A fragment with at most maximum index matches needs the same
            # projection as an ordinary exact lookup. Wider intervals only
            # need proof that more than maximum distinct placements exist.
            if last - first <= maximum:
                hits.update(self.exact_placements(concrete))
            else:
                hits.update(self._placements_in_range(first, last, len(concrete), 1000, unique_limit=maximum))
            if len(hits) > maximum:
                break
        return hits

    def substitution_placements(self, read: bytes, maximum: int, *, clip_ends: int = 0,
                                rescue_ends: int | None = None) -> set[StarPlacement]:
        """Verify Hamming alignments in contiguous or single-junction index text."""
        size = len(read)
        pieces = min(maximum + 1, size // 14)
        if pieces < 1:
            return set()
        prefer_short_extension = rescue_ends is not None
        encoded = read.translate(_ENCODE).replace(b"N", b"\x04").replace(b"n", b"\x04")
        oriented = encoded, encoded[::-1].translate(_COMPLEMENT)
        if self._index_arrays is not None and not clip_ends and rescue_ends is None:
            return self._ungapped_seed_placements(read, oriented, pieces, maximum)
        if self._index_arrays is not None and clip_ends > 0 and _array_clipped_substitution_seeds is not None:
            return self._clipped_seed_placements(read, oriented, pieces, maximum, clip_ends, rescue_ends)
        checked, hits = set(), set()
        for piece in range(pieces):
            begin, end = size * piece // pieces, size * (piece + 1) // pieces
            for exact_seed in _queries_with_known_bases(read[begin:end]):
                first, last = self.suffix_range(exact_seed)
                if last - first > 300:
                    continue
                for candidate in range(first, last):
                    suffix = self.suffixes[candidate]
                    reverse = bool(suffix & self.strand_flag)
                    offset = (suffix & (self.strand_flag - 1)) - begin
                    if offset < 0:
                        continue
                    packed = offset | (self.strand_flag if reverse else 0)
                    anchor = (packed, begin) if rescue_ends is not None else packed
                    if anchor in checked:
                        continue
                    checked.add(anchor)
                    start = len(self.genome) - offset - size if reverse else offset
                    if start < 0 or start + size > len(self.genome):
                        continue
                    subject = self.genome[start:start + size]
                    if _SPACER in subject:
                        continue
                    query = oriented[reverse]
                    left_limit = right_limit = clip_ends
                    if rescue_ends is not None:
                        # The exact seed must remain inside the clipped alignment.
                        left_limit = min(left_limit, size - end if reverse else begin)
                        right_limit = min(right_limit, begin if reverse else size - end)
                    interior_end = size - right_limit
                    edits = _bounded_mismatches(query[left_limit:interior_end], subject[left_limit:interior_end], maximum)
                    if edits > maximum:
                        continue
                    placement = self._placement(packed, size)
                    if placement is None:
                        continue
                    if clip_ends:
                        scores = tuple((1 if a == b else -1) if a < 4 and b < 4 else 0
                                       for a, b in zip(query, subject, strict=True))
                        minimum = _ANNOTATED_OVERHANG_MIN if len(placement.blocks) > 1 else 1
                        first, last = placement.blocks[0], placement.blocks[-1]
                        left = _best_end_clip(scores, min(left_limit, first[1] - first[0] - minimum),
                                              prefer_short_extension=prefer_short_extension)
                        room = last[1] - last[0] - minimum - (left if len(placement.blocks) == 1 else 0)
                        right = _best_end_clip(reversed(scores), min(right_limit, room),
                                               prefer_short_extension=prefer_short_extension)
                        if rescue_ends is not None and max(left, right) <= rescue_ends:
                            continue
                        edits = scores[left:size - right].count(-1)
                        if left or right:
                            blocks = list(placement.blocks)
                            blocks[0] = blocks[0][0] + left, blocks[0][1]
                            blocks[-1] = blocks[-1][0], blocks[-1][1] - right
                            missing = query[:left].count(4) + query[size - right:].count(4)
                            placement = replace(placement, blocks=tuple(blocks), clip_left=left, clip_right=right,
                                                clipped_ambiguous=missing)
                    if edits <= maximum:
                        hits.add(replace(placement, mismatches=edits))
        return hits

    def _clipped_seed_placements(self, read, oriented, pieces, maximum, clip_ends, rescue_ends):
        size = len(read)
        ranges = []
        for piece in range(pieces):
            begin, end = size * piece // pieces, size * (piece + 1) // pieces
            for exact_seed in _queries_with_known_bases(read[begin:end]):
                first, last = self.suffix_range(exact_seed)
                if 0 < last - first <= 300:
                    ranges.append((first, last, begin, end))
        if not ranges:
            return set()
        genome, suffixes = self._index_arrays[:2]
        forward, backward = (np.frombuffer(bases, dtype=np.uint8) for bases in oriented)
        candidates = _array_clipped_substitution_seeds(
            genome, suffixes, self.strand_bit, forward, backward, np.asarray(ranges, dtype=np.int64), maximum,
            clip_ends, -1 if rescue_ends is None else rescue_ends, *self._placement_arrays,
            self.overhang, self.junction_length, _ANNOTATED_OVERHANG_MIN)
        hits = set()
        for chrom, lo, hi, second, stop, reverse, edits, left, right, missing in candidates.tolist():
            blocks = ((lo, hi), (second, stop)) if second >= 0 else ((lo, hi),)
            hits.add(StarPlacement(chrom, blocks, bool(reverse), mismatches=edits, clip_left=left,
                                   clip_right=right, clipped_ambiguous=missing))
        return hits

    def _ungapped_seed_placements(self, read, oriented, pieces, maximum):
        size = len(read)
        ranges = []
        for piece in range(pieces):
            begin, end = size * piece // pieces, size * (piece + 1) // pieces
            for exact_seed in _queries_with_known_bases(read[begin:end]):
                first, last = self.suffix_range(exact_seed)
                if 0 < last - first <= 300:
                    ranges.append((first, last, begin))
        if not ranges:
            return set()
        genome, suffixes = self._index_arrays[:2]
        forward, backward = (np.frombuffer(bases, dtype=np.uint8) for bases in oriented)
        candidates = _array_substitution_seeds(
            genome, suffixes, self.strand_bit, forward, backward, np.asarray(ranges, dtype=np.int64), maximum,
        )
        hits = set()
        for packed, edits in candidates.tolist():
            if (placement := self._placement(packed, size)) is not None:
                hits.add(replace(placement, mismatches=edits))
        return hits

    def one_indel_placements(self, read: bytes, maximum: int, *, anchors=None) -> set[StarPlacement]:
        """Verify one short insertion or deletion using exact seeds on the same template."""
        size = len(read)
        if size < 42 or not 0 < maximum < _INTRON_MIN or read.translate(None, _BASES):
            return set()
        query = read.translate(_ENCODE)
        orientations = query, query[::-1].translate(_COMPLEMENT)
        starts = set()
        for piece in range(3):
            begin, end = piece * size // 3, (piece + 1) * size // 3
            left, right = self.suffix_range(read[begin:end])
            if right - left > 300:
                continue
            for i in range(left, right):
                suffix = self.suffixes[i]
                offset = (suffix & (self.strand_flag - 1)) - begin
                reverse = bool(suffix & self.strand_flag)
                starts.update((coordinate, reverse) for coordinate in range(max(0, offset - maximum),
                                                                             offset + maximum + 1))
        placements = set()
        for offset, reverse in starts:
            oriented = orientations[reverse]
            for width in range(size - maximum, size + maximum + 1):
                if width == size:
                    continue
                start = len(self.genome) - offset - width if reverse else offset
                if start < 0 or start + width > len(self.genome):
                    continue
                subject = self.genome[start:start + width]
                if _SPACER in subject:
                    continue
                cigar = _one_gap(oriented, subject)
                if cigar is None:
                    continue
                packed = offset | (self.strand_flag if reverse else 0)
                placement = self._placement(packed, width)
                if placement is None:
                    continue
                if width < size and anchors is not None:
                    cigar = _insertion_split(placement, cigar, oriented, subject,
                                             anchors.get((placement.contig, placement.reverse), ()))
                projected = _add_splice_to_gap_cigar(cigar, placement.blocks)
                if projected:
                    cost = 2 + 2 * abs(width - size) + max(0, width - size)
                    placements.add(replace(placement, gap_cost=cost, gap_cigar=projected))
        return placements

    def anchored_deletion_placements(self, read, anchors, mate, maximum, max_mismatches, *,
                                     require_equivalent_splits=False, minimum_seed=14):
        """Stitch same-template seeds separated by a genomic deletion."""
        if read.translate(None, _BASES):
            return set()
        reverse = not mate.reverse
        query = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(_ENCODE)
        origin = self.chromosome_offsets[mate.contig]
        diagonals = defaultdict(list)
        for offset, position, width in anchors.get((mate.contig, reverse), ()):
            start = position - offset
            if width >= minimum_seed and 0 <= start and abs(start - mate.start) <= _MAX_WINDOW_GAP:
                diagonals[start].append((offset, offset + width))
        placements = set()
        for start, left in diagonals.items():
            for deletion in range(1, maximum + 1):
                right = diagonals.get(start + deletion)
                stop = start + len(query) + deletion
                if not right or stop > self.lengths[mate.contig]:
                    continue
                if reverse and (start < mate.start or stop < mate.end):
                    continue
                if not reverse and (start > mate.start or stop > mate.end):
                    continue
                first = min(end for _, end in left)
                last = max(offset for offset, _ in right)
                if first > last:
                    continue
                subject = self.genome[origin + start:origin + stop]
                scores = [_bounded_mismatches(query[:split], subject[:split], max_mismatches)
                          + _bounded_mismatches(query[split:], subject[split + deletion:], max_mismatches)
                          for split in range(first, last + 1)]
                edits = min(scores)
                split = first + scores.index(edits)
                if require_equivalent_splits:
                    last_best = last - scores[::-1].index(edits)
                    # STAR left-aligns deletions across identical reference bases.
                    # Distinct equal-score paths need the original seed traversal.
                    if subject[split:last_best] != subject[split + deletion:last_best + deletion]:
                        continue
                if edits <= max_mismatches:
                    cigar = (0, split), (2, deletion), (0, len(query) - split)
                    placements.add(StarPlacement(mate.contig, ((start, stop),), reverse, mismatches=edits,
                                                 gap_cost=2 + 3 * deletion, gap_cigar=cigar))
        return placements


    def anchored_insertion_placements(self, read, anchors, mate, maximum, max_mismatches, *, minimum_seed=14):
        """Stitch two genomic seeds across a short insertion, then extend the outer ends."""
        reverse = not mate.reverse
        return self.retained_insertion_placements(
            read, anchors.get((mate.contig, reverse), ()), mate.contig, reverse, maximum, max_mismatches,
            minimum_seed=minimum_seed, near=mate.start)

    def retained_insertion_placements(self, read, seeds, contig, reverse, maximum, max_mismatches, *,
                                      minimum_seed=14, near=None, allow_both_clips=False, allow_unknown=False):
        if read.translate(None, _BASES_WITH_UNKNOWN if allow_unknown else _BASES):
            return set()
        encoding = _ENCODE_UNKNOWN if allow_unknown else _ENCODE
        query = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(encoding)
        origin = self.chromosome_offsets[contig]
        contig_size = self.lengths[contig]
        diagonals = defaultdict(list)
        for offset, position, width in seeds:
            start = position - offset
            if width >= minimum_seed and (near is None or abs(start - near) <= _MAX_WINDOW_GAP):
                diagonals[start].append((offset, offset + width))
        placements = set()
        for start, leading in diagonals.items():
            left_end = max(end for _, end in leading)
            left_start = min(offset for offset, _ in leading)
            for insertion in range(1, maximum + 1):
                trailing = diagonals.get(start - insertion, ())
                trailing = [(a, b) for a, b in trailing if b - max(a, left_end + insertion) >= minimum_seed]
                if not trailing:
                    continue
                right_start = min(a for a, _ in trailing)
                right_end = max(b for _, b in trailing)
                subject = self.genome[origin + start + left_start:origin + start - insertion + right_end]
                if _SPACER in subject:
                    continue
                # STAR 2.7.1a preserves the left seed boundary for adjacent or
                # overlapping pieces. For separated seeds it searches the gap.
                edits, split = min(
                    (_bounded_mismatches(query[left_start:k], subject[:k - left_start], max_mismatches)
                     + _bounded_mismatches(query[k + insertion:right_end], subject[k - left_start:],
                                           max_mismatches), k)
                    for k in range(left_end, 1 + max(left_end, right_start - insertion))
                )
                if edits > max_mismatches:
                    continue
                left_pos, right_pos = start + left_start, start - insertion + right_end
                left_extension, left_edits = _extend_seed_end(
                    query[:left_start][::-1],
                    self.genome[origin + max(0, start):origin + left_pos][::-1], max_mismatches - edits)
                right_extension, right_edits = _extend_seed_end(
                    query[right_end:],
                    self.genome[origin + right_pos:origin + min(contig_size, start - insertion + len(query))],
                    max_mismatches - edits - left_edits)
                clip_left = left_start - left_extension
                clip_right = len(query) - right_end - right_extension
                if clip_left and clip_right and not allow_both_clips:
                    continue
                blocks = ((left_pos - left_extension, right_pos + right_extension),)
                cigar = (0, split - clip_left), (1, insertion), (0, len(query) - clip_right - split - insertion)
                if clip_left:
                    cigar = ((4, clip_left),) + cigar
                if clip_right:
                    cigar += ((4, clip_right),)
                placements.add(StarPlacement(contig, blocks, reverse,
                    mismatches=edits + left_edits + right_edits, clip_left=clip_left, clip_right=clip_right,
                    gap_cost=2 + 2 * insertion, gap_cigar=cigar))
        return placements

    def anchored_annotated_insertions(self, read, anchors, acceptor_seeds, mate, maximum, max_mismatches):
        """Stitch an indexed splice seed to an exon seed across one short read insertion."""
        if read.translate(None, _BASES):
            return set()
        reverse = not mate.reverse
        query = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(_ENCODE)
        origin = self.chromosome_offsets[mate.contig]
        contig_end = self.lengths[mate.contig]
        placements = set()
        for acceptor in acceptor_seeds:
            first, donor = acceptor.upstream
            if acceptor.query_start != donor - first or abs(first - mate.start) > _MAX_WINDOW_GAP:
                continue
            left_end = acceptor.query_start + acceptor.width
            diagonal = acceptor.start - acceptor.query_start
            for offset, position, width in anchors:
                insertion = diagonal - (position - offset)
                if not 0 < insertion <= maximum:
                    continue
                if offset + width - max(offset, left_end + insertion) < 14:
                    continue
                end = diagonal + len(query) - insertion
                if end > contig_end:
                    continue
                blocks = (acceptor.upstream, (acceptor.start, end))
                subject = (self.genome[origin + first:origin + donor] +
                           self.genome[origin + acceptor.start:origin + end])
                if _SPACER in subject:
                    continue
                edits, split = min(
                    (_bounded_mismatches(query[:cut], subject[:cut], max_mismatches)
                     + _bounded_mismatches(query[cut + insertion:], subject[cut:], max_mismatches), cut)
                    for cut in range(left_end, max(left_end, offset - insertion) + 1))
                if edits > max_mismatches:
                    continue
                cigar = _add_splice_to_gap_cigar(
                    ((0, split), (1, insertion), (0, len(query) - split - insertion)), blocks)
                if cigar:
                    placements.add(StarPlacement(mate.contig, blocks, reverse, mismatches=edits,
                                                 gap_cost=2 + 2 * insertion, gap_cigar=cigar))
        return placements

    def _find_acceptor_starts(self, pattern: bytes, first: int, stop: int):
        if first < stop:
            upper = stop + len(pattern) - 1
            found = self.genome.find(pattern, first, upper)
            while found >= 0:
                yield found
                found = self.genome.find(pattern, found + 1, upper)

    def _acceptor_seeds(self, pattern: bytes, lower: int, upper: int, cache):
        if upper - lower < len(pattern):
            return
        stop = upper - len(pattern) + 1
        if pattern not in cache:
            first, last = self._prefix_range(pattern)
            if len(pattern) >= 11 and last - first <= 1600:
                if self._index_arrays is not None and _array_forward_reference_hits is not None:
                    candidates = _array_forward_reference_hits(
                        *self._index_arrays[:2], self.strand_bit, first, last,
                        np.frombuffer(pattern, dtype=np.uint8), self.chromosome_offsets[-1])
                else:
                    candidates = []
                    for i in range(first, last):
                        packed = self.suffixes[i]
                        if not packed & self.strand_flag and packed < self.chromosome_offsets[-1]:
                            if self.genome[packed:packed + len(pattern)] == pattern:
                                candidates.append(packed)
                cache[pattern] = tuple(sorted(candidates))
            else:
                cache[pattern] = _AcceptorWindow(0, 0, ())
        positions = cache[pattern]
        if isinstance(positions, tuple):
            yield from positions[bisect_left(positions, lower):bisect_left(positions, stop)]
            return
        if positions.first <= lower and stop <= positions.stop:
            yield from positions.hits[bisect_left(positions.hits, lower):bisect_left(positions.hits, stop)]
            return
        # Repetitive seeds use a local genome search. Reuse the overlap with
        # the previous window and keep only the current window in the cache.
        overlap_start = max(lower, positions.first)
        overlap_stop = min(stop, positions.stop)
        if overlap_start < overlap_stop:
            first = bisect_left(positions.hits, overlap_start)
            last = bisect_left(positions.hits, overlap_stop)
            matches = (*self._find_acceptor_starts(pattern, lower, overlap_start),
                       *positions.hits[first:last],
                       *self._find_acceptor_starts(pattern, overlap_stop, stop))
        else:
            matches = tuple(self._find_acceptor_starts(pattern, lower, stop))
        cache[pattern] = _AcceptorWindow(lower, stop, matches)
        yield from matches

    def _novel_junctions(self, read: bytes, offset: int, position: int, earliest: int, latest: int, boundary: int,
                         cache, *, noncanonical: bool):
        emitted = set()
        for donor in range(earliest, latest + 1):
            next_offset = offset + donor - position
            motif_left = self.genome[donor:donor + 2]
            if not noncanonical and motif_left not in _NOVEL_MOTIFS:
                continue
            seed = read[next_offset:next_offset + (14 if noncanonical else 12)]
            minimum_seed = 10 if noncanonical else _NOVEL_OVERHANG_MIN
            if len(seed) < minimum_seed or 4 in seed:
                continue
            last = min(boundary, donor + _MAX_WINDOW_GAP + len(seed))
            if noncanonical:
                for hit in self._acceptor_seeds(seed, donor + _INTRON_MIN, last, cache):
                    if (motif_left, self.genome[hit - 2:hit]) not in _MOTIF:
                        shift = 0
                        while (donor - shift > earliest
                               and self.genome[donor - 1 - shift] == self.genome[hit - 1 - shift] < 4):
                            shift += 1
                        junction = donor - shift, hit - shift, next_offset - shift
                        if junction not in emitted:
                            emitted.add(junction)
                            yield *junction, -8
            for prefix, penalty in _NOVEL_MOTIFS.get(motif_left, ()):
                pattern = prefix + seed
                for hit in self._acceptor_seeds(pattern, donor + _INTRON_MIN - 2, last, cache):
                    yield donor, hit + 2, next_offset, penalty

    def _follow_junctions(self, read: bytes, initial: StarPlacement, size: int, reverse: bool, *,
                          novel: bool, noncanonical: bool, cache, limit: int | None = None,
                          max_mismatches: int = 0, exact_prefix=None):
        if self._donor_graph is None:
            self._donor_graph = sorted(self.junctions)
        graph = self._donor_graph
        origin = self.chromosome_offsets[initial.contig]
        boundary = origin + self.lengths[initial.contig]
        if limit is not None:
            boundary = min(boundary, origin + limit)
        blocks = tuple((a + origin, b + origin) for a, b in initial.blocks)
        pending = [(size, blocks, 2 * (len(blocks) - 1), _ANNOTATED_OVERHANG_MIN, 0)]
        visits = 0
        while pending:
            offset, blocks, score, overhang, edits = pending.pop()
            visits += 1
            if visits > 1000:
                return
            start, position = blocks[-1]
            remaining = read[offset:]
            differences = []
            if exact_prefix is not None:
                matched = min(len(remaining), exact_prefix.length(self.genome, position, boundary, offset))
            else:
                target = self.genome[position:min(boundary, position + len(remaining))]
                if target == remaining:
                    matched = len(remaining)
                elif not max_mismatches and b"\x04" not in remaining and b"\x04" not in target:
                    length = len(target)
                    difference = int.from_bytes(remaining[:length], "big") ^ int.from_bytes(target, "big")
                    matched = length - (difference.bit_length() + 7) // 8
                else:
                    matched = 0
                    for query, base in zip(remaining, target):
                        if query != base and query != 4 and base != 4:
                            if edits + len(differences) == max_mismatches:
                                break
                            differences.append(matched)
                        matched += 1
            end = position + matched
            if matched == len(remaining) and (len(blocks) == 1 or end - start >= overhang):
                alleles = (*blocks[:-1], (start, end))
                tag = score if score != 2 * (len(blocks) - 1) else None
                yield StarPlacement(initial.contig, tuple((a - origin, b - origin) for a, b in alleles), reverse, tag,
                                    mismatches=edits + len(differences))

            earliest = max(position, start + overhang)
            latest = min(end, position + len(remaining) - _ANNOTATED_OVERHANG_MIN)
            if latest < earliest:
                continue
            i = bisect_left(graph, (earliest, 0))
            while i < len(graph) and graph[i][0] <= latest:
                donor, acceptor = graph[i]
                if donor < acceptor < boundary:
                    donor_offset = donor - position
                    pending.append((offset + donor - position, (*blocks[:-1], (start, donor), (acceptor, acceptor)),
                                    score + 2, _ANNOTATED_OVERHANG_MIN,
                                    edits + bisect_left(differences, donor_offset)))
                i += 1
            if novel:
                first = (max(earliest, end - 8, start + 18) if noncanonical
                         else max(earliest, end - 12, start + _NOVEL_OVERHANG_MIN))
                last = min(end, position + len(remaining) - _NOVEL_OVERHANG_MIN)
                for donor, acceptor, next_offset, penalty in self._novel_junctions(
                    read, offset, position, first, last, boundary, cache, noncanonical=noncanonical,
                ):
                    pending.append((next_offset, (*blocks[:-1], (start, donor), (acceptor, acceptor)),
                                    score + penalty, _NOVEL_OVERHANG_MIN,
                                    edits + bisect_left(differences, donor - position)))

    def _query_forward_splice_seeds(self, seed):
        batches = []
        for concrete in _queries_with_known_bases(seed):
            first, last = self.suffix_range(concrete)
            if not 0 < last - first <= 300:
                continue
            rows = _array_project_exact_hits(
                self._index_arrays[1], len(self.genome), self.strand_bit, first, last, len(seed),
                *self._placement_arrays, self.overhang, self.junction_length, _ANNOTATED_OVERHANG_MIN, True,
            )
            if len(rows):
                batches.append(rows[:, :5])
        if not batches:
            return np.empty((0, 5), dtype=np.int64)
        return batches[0] if len(batches) == 1 else np.concatenate(batches)

    def _exact_splice_arrays(self):
        if self._splice_arrays is None:
            if self._donor_graph is None:
                self._donor_graph = sorted(self.junctions)
            pairs = np.asarray(self._donor_graph, dtype=np.int64).reshape(-1, 2)
            ends = np.asarray([origin + length for origin, length in
                               zip(self.chromosome_offsets, self.lengths)], dtype=np.int64)
            self._splice_arrays = (self._index_arrays[0], pairs[:, 0].copy(), pairs[:, 1].copy(), ends)
        return self._splice_arrays

    def _splice_placement(self, chrom, blocks, reverse):
        offset = self.chromosome_offsets[chrom]
        path = tuple((lo - offset, hi - offset) for lo, hi in reversed(blocks))
        return StarPlacement(chrom, path, reverse)

    def _exact_seed_paths(self, seed, encoded, reverse):
        seeds = self._forward_splice_seeds(seed)
        if not len(seeds):
            return
        query = np.frombuffer(encoded, dtype=np.uint8)
        terminals, blocks = _array_walk_exact_splices(*self._exact_splice_arrays(), query, seeds, len(seed))
        for ordinal, start, stop in terminals:
            yield self._splice_placement(int(seeds[ordinal, 0]), blocks[start:stop], reverse)

    def annotated_placements(self, read: bytes, *, novel: bool = False, noncanonical: bool = False,
                             mates=(), max_mismatches: int = 0, _terminal=None,
                             _max_exact_hits=None, _prefix_paths=None, _prepared_exact=None) -> set[StarPlacement]:
        """Extend exact seeds through indexed splice junctions, with optional mismatch rescue."""
        if max_mismatches:
            matches = set()
        elif _max_exact_hits is not None:
            matches = self._capped_chimeric_exact(read, _max_exact_hits, _prepared_exact)
        else:
            matches = self.ambiguity_tolerant_placements(read)
        if _max_exact_hits is not None and len(matches) > _max_exact_hits:
            return matches
        if len(read) < 14 or not self.junctions or read.translate(None, _BASES_WITH_UNKNOWN):
            return matches
        cache = {}
        for reverse, oriented in enumerate((read, read.translate(_REVERSE_BASES)[::-1])):
            encoded = oriented.translate(_ENCODE).replace(b"N", b"\x04").replace(b"n", b"\x04")
            exact_prefix = _terminal[reverse] if _terminal is not None else None
            for seed_size in dict.fromkeys((min(len(oriented), 18), 14)):
                anchored = set()
                unique = len(matches)
                paths = _prefix_paths[reverse] if _prefix_paths is not None else None
                extensions = paths(seed_size, len(read)) if paths is not None else None
                seed = oriented[:seed_size]
                if extensions is None and self._index_arrays is not None and _array_walk_exact_splices is not None and not (
                    novel or max_mismatches or mates
                ):
                    extensions = self._exact_seed_paths(seed, encoded, bool(reverse))
                elif extensions is None:
                    def walk_selected():
                        hits = (hit for hit in self.ambiguity_tolerant_placements(seed, max_suffixes=300)
                                if not hit.reverse)
                        for hit in hits:
                            limit = None
                            if mates:
                                ceilings = [mate.start + _MAX_WINDOW_GAP if reverse else mate.end for mate in mates
                                            if mate.contig == hit.contig and mate.reverse != bool(reverse)
                                            and (0 <= hit.start - mate.start < _MAX_WINDOW_GAP if reverse
                                                 else 0 <= mate.start - hit.start < _MAX_WINDOW_GAP)]
                                if not ceilings:
                                    continue
                                limit = max(ceilings)
                            yield from self._follow_junctions(
                                encoded, hit, seed_size, bool(reverse), novel=novel, noncanonical=noncanonical,
                                cache=cache, limit=limit, max_mismatches=max_mismatches, exact_prefix=exact_prefix,
                            )
                    extensions = walk_selected()
                if _max_exact_hits is None:
                    anchored.update(extensions)
                else:
                    for extension in extensions:
                        if extension not in anchored and extension not in matches:
                            unique += 1
                        anchored.add(extension)
                        if unique > _max_exact_hits:
                            return matches | anchored
                if max_mismatches:
                    anchored = {hit for hit in anchored if len(hit.blocks) > 2 and hit.mismatches}
                if anchored:
                    matches.update(anchored)
                    break
        return matches

    def _chimeric_splice_prefixes(self, sequence, widths, reverse):
        encoded = np.frombuffer(sequence.translate(_ENCODE), dtype=np.uint8)

        @cache
        def by_seed(seed_size):
            # Short queries use their own full-length seed. They do not
            # share the 18-base seed, but still share a 14-base retry.
            selected = [width for width in widths if width >= seed_size and (seed_size in (14, 18) or width == seed_size)]
            if len(selected) < 2:
                return None
            seeds = self._forward_splice_seeds(sequence[:seed_size])
            if not len(seeds):
                return {}
            terminals, blocks, overflow = _array_walk_splice_prefixes(
                *self._exact_splice_arrays(), encoded[:selected[-1]], seeds, seed_size, np.asarray(selected, dtype=np.int64))
            if overflow:
                return None
            grouped = defaultdict(list)
            for width, ordinal, start, stop in terminals:
                grouped[width].append((ordinal, start, stop))
            return grouped, blocks, seeds

        def placements(seed_size, width):
            if width not in widths:
                return None
            batch = by_seed(seed_size)
            if batch is None or not batch:
                return None if batch is None else ()
            grouped, blocks, seeds = batch
            return (self._splice_placement(int(seeds[ordinal, 0]), blocks[start:stop], reverse)
                    for ordinal, start, stop in grouped.get(width, ()))

        return placements

    def chimeric_terminal_ranges(self, read, leading, trailing):
        """Look up terminal exact intervals together for one non-ambiguous read."""
        if self._index_arrays is None or _array_terminal_ranges is None or read.translate(None, _BASES):
            return {}
        query = np.frombuffer(read.translate(_ENCODE), dtype=np.uint8)
        ranges = _array_terminal_ranges(*self._index_arrays, query, np.asarray(leading, dtype=np.int64),
                                        np.asarray(trailing, dtype=np.int64), self.strand_bit, self.suffixes.size)
        size = len(read)
        cuts = (*((0, width) for width in leading), *((start, size) for start in trailing))
        return {cut: tuple(bounds) for cut, bounds in zip(cuts, ranges.tolist(), strict=True)}

    def chimeric_exact_placements(self, first, last, size, maximum):
        return self._placements_in_range(first, last, size, maximum)

    def chimeric_annotation(self, read, oriented, *, leading=(), trailing=()):
        """Build per-read extension caches shared by adjacent breakpoint cuts."""
        forward = reverse = batch_forward = batch_reverse = None
        # Preserve the ordinary ambiguity-aware walk for reads with unknown bases.
        if not read.translate(None, _BASES):
            forward, reverse = _ExactSplicePrefix(read), _ExactSplicePrefix(oriented)
            if self._index_arrays is not None and _array_walk_splice_prefixes is not None:
                if leading:
                    batch_forward = self._chimeric_splice_prefixes(read, leading, False)
                if trailing:
                    batch_reverse = self._chimeric_splice_prefixes(oriented, trailing, True)

        def placements(fragment, first, last, prepared=None):
            return self.annotated_placements(fragment, _max_exact_hits=50,
                                             _terminal=(forward if first == 0 else None,
                                                        reverse if last == len(read) else None),
                                             _prefix_paths=(batch_forward if first == 0 else None,
                                                            batch_reverse if last == len(read) else None),
                                             _prepared_exact=prepared)

        return placements

    def _gapped_annotated_path(self, query, seed, seed_size, reverse, maximum, limit, minimum_junctions):
        origin = self.chromosome_offsets[seed.contig]
        boundary = origin + limit
        normal = tuple((a + origin, b + origin) for a, b in seed.blocks)
        stack = [(seed_size, normal, seed.cigar, 0)]
        visits = 0
        while stack:
            q, blocks, cigar, cost = stack.pop()
            visits += 1
            if visits > 1000:
                return
            start, cursor = blocks[-1]
            remaining = query[q:]
            subject = self.genome[cursor:min(boundary, cursor + len(remaining))]
            matched = _same_prefix(remaining, subject)
            stop = cursor + matched
            if (matched == len(remaining) and cost and len(blocks) > minimum_junctions
                    and stop - start >= _ANNOTATED_OVERHANG_MIN):
                extended = (*blocks[:-1], (start, stop))
                yield StarPlacement(seed.contig, tuple((a - origin, b - origin) for a, b in extended), reverse,
                                    gap_cost=cost, gap_cigar=_append_operation(cigar, 0, matched))
            earliest = max(cursor, start + _ANNOTATED_OVERHANG_MIN)
            latest = min(stop, cursor + len(remaining) - _ANNOTATED_OVERHANG_MIN)
            index = bisect_left(self._donor_graph, (earliest, 0))
            while index < len(self._donor_graph) and self._donor_graph[index][0] <= latest:
                donor, acceptor = self._donor_graph[index]
                if donor < acceptor < boundary:
                    new_cigar = _append_operation(_append_operation(cigar, 0, donor - cursor), 3, acceptor - donor)
                    stack.append((q + donor - cursor, (*blocks[:-1], (start, donor), (acceptor, acceptor)),
                                  new_cigar, cost))
                index += 1
            if cost or matched == len(remaining):
                continue
            next_query = q + matched
            for size in range(1, maximum + 1):
                for operation in (1, 2):
                    after_query = next_query + (size if operation == 1 else 0)
                    after_genome = stop + (size if operation == 2 else 0)
                    if after_query + 3 > len(query) or after_genome + 3 > boundary:
                        continue
                    if query[after_query:after_query + 3] != self.genome[after_genome:after_genome + 3]:
                        continue
                    shift = 0
                    if operation == 2:
                        while shift < matched and self.genome[stop - shift - 1] == self.genome[after_genome - shift - 1]:
                            shift += 1
                    new_cigar = _append_operation(_append_operation(cigar, 0, matched - shift), operation, size)
                    penalty = 2 + 2 * size + (size if operation == 2 else 0)
                    stack.append((after_query - shift, (*blocks[:-1], (start, after_genome - shift)),
                                  new_cigar, penalty))

    def annotated_indel_placements(self, read: bytes, maximum: int, mates, *, minimum_junctions=2) -> set[StarPlacement]:
        """Extend a mate-anchored read through annotated junctions and one indel."""
        if not mates or len(read) < 18 or read.translate(None, _BASES):
            return set()
        if self._donor_graph is None:
            self._donor_graph = sorted(self.junctions)
        placements = set()
        for reverse, oriented in enumerate((read, read.translate(_REVERSE_BASES)[::-1])):
            query = oriented.translate(_ENCODE)
            for seed in self.exact_placements(oriented[:18], max_suffixes=300):
                if seed.reverse:
                    continue
                ceilings = [mate.start + _MAX_WINDOW_GAP if reverse else mate.end for mate in mates
                            if mate.contig == seed.contig and mate.reverse != bool(reverse)
                            and (0 <= seed.start - mate.start < _MAX_WINDOW_GAP if reverse
                                 else 0 <= mate.start - seed.start < _MAX_WINDOW_GAP)]
                if ceilings:
                    limit = min(self.lengths[seed.contig], max(ceilings))
                    placements.update(self._gapped_annotated_path(query, seed, 18, bool(reverse), maximum, limit,
                                                                    minimum_junctions))
        return placements


def _mates_agree_on_junctions(forward: StarPlacement, reverse: StarPlacement, *,
                             index: StarSuffixIndex | None = None) -> bool:
    if index is not None and (len(forward.blocks) > 1 or len(reverse.blocks) > 1):
        # Discard a transcript with splice junctions on both strands before
        # comparing it with other alignments from its seed window.
        if (index.splice_strands(forward) | index.splice_strands(reverse)) == 3:
            return False
    if forward.end <= reverse.start:
        return True
    boundary = reverse.blocks[0][1]
    first = ((a[1], b[0]) for a, b in pairwise(forward.blocks) if b[0] >= boundary)
    second = ((a[1], b[0]) for a, b in pairwise(reverse.blocks))
    return all(a == b for a, b in zip(first, second))


def _genomic_span_penalty(span: int) -> int:
    return ceil(-0.25 * log2(span) - 0.5)


def _placement_score(hit):
    junction_score = 2 * (len(hit.blocks) - 1) if hit.junction_score is None else hit.junction_score
    return (sum(last - start for start, last in hit.blocks) + hit.clipped_ambiguous
            - 2 * hit.mismatches - hit.gap_cost + junction_score)


def _neutral_reference_bases(index, read, hit):
    """Count aligned reference Ns whose query bases would otherwise score."""
    genome = getattr(index, "genome", None)
    if genome is None:
        return 0
    reference = index.chromosome_offsets[hit.contig] + hit.start
    query = 0
    count = 0
    for operation, length in hit.cigar:
        if operation in (0, 7, 8):
            subject = genome[reference:reference + length]
            at = subject.find(b"\x04")
            while at >= 0:
                position = query + at
                if read[len(read) - 1 - position if hit.reverse else position] in _BASES:
                    count += 1
                at = subject.find(b"\x04", at + 1)
        if operation in (0, 1, 4, 7, 8):
            query += length
        if operation in (0, 2, 3, 7, 8):
            reference += length
    return count


def _neutral_query_bases(read, hit):
    """Count uncalled query bases within aligned match operations."""
    if hit.reverse:
        read = read[::-1]
    cursor = count = 0
    for operation, width in hit.cigar:
        if operation in (0, 7, 8):
            count += len(read[cursor:cursor + width].translate(None, _BASES))
        if operation in (0, 1, 4, 7, 8):
            cursor += width
    return count


def _pair_ranges(first, second, max_gap, *, windows=None, right_scores=None):
    # Reverse mates are indexed by end; forward mates are indexed by start.
    # Ranking uses score groups so each range can be traversed by decreasing score.
    buckets = defaultdict(lambda: defaultdict(list))
    for ordinal, hit in enumerate(second):
        key = hit.contig, not hit.reverse
        if windows is not None and not hit.reverse and hit.start >> _WINDOW_BITS not in windows.get(key, {}):
            continue
        score = right_scores[hit] if right_scores is not None else (_placement_score(hit) if windows is not None else 0)
        buckets[key][score].append((hit.end if hit.reverse else hit.start, ordinal, hit))
    for groups in buckets.values():
        for hits in groups.values():
            hits.sort()
    for ordinal, hit in enumerate(first):
        key = hit.contig, hit.reverse
        if windows is not None and not hit.reverse and hit.start >> _WINDOW_BITS not in windows.get(key, {}):
            continue
        lower, upper = (hit.end - max_gap, hit.start) if hit.reverse else (hit.end, hit.start + max_gap)
        for score, hits in buckets.get(key, {}).items():
            begin = bisect_left(hits, (lower,))
            end = bisect_left(hits, (upper + 1,))
            if begin < end:
                yield ordinal, hit, score, hits, begin, end


def _range_candidates(first, second, max_gap, max_mismatches=None, *, index=None):
    for left_ordinal, a, _, hits, begin, end in _pair_ranges(first, second, max_gap):
        for position in range(begin, end):
            _, right_ordinal, b = hits[position]
            if max_mismatches is not None and a.mismatches + b.mismatches > max_mismatches:
                continue
            forward, reverse = (b, a) if a.reverse else (a, b)
            if (forward.start <= reverse.start and forward.end <= reverse.end
                    and _mates_agree_on_junctions(forward, reverse, index=index)):
                yield left_ordinal, right_ordinal, reverse.end - forward.start, a, b


def paired_candidates(first, second, *, max_gap: int = _MAX_WINDOW_GAP, ambiguous_bases: int = 0,
                      max_mismatches: int | None = None, index: StarSuffixIndex | None = None):
    first, second = tuple(first), tuple(second)
    if len(first) * len(second) > 4096:
        pairs = sorted(_range_candidates(first, second, max_gap, max_mismatches, index=index), key=lambda pair: pair[:2])
        return [(_placement_score(a) + _placement_score(b) - ambiguous_bases + _genomic_span_penalty(span), span, a, b)
                for _, _, span, a, b in pairs]
    candidates = []
    for a, b in product(first, second):
        if max_mismatches is not None and a.mismatches + b.mismatches > max_mismatches:
            continue
        forward, reverse = (b, a) if a.reverse else (a, b)
        if a.contig != b.contig or a.reverse == b.reverse or forward.start > reverse.start or forward.end > reverse.end:
            continue
        span = reverse.end - forward.start
        if span > max_gap or not _mates_agree_on_junctions(forward, reverse, index=index):
            continue
        score = _placement_score(a) + _placement_score(b) - ambiguous_bases + _genomic_span_penalty(span)
        candidates.append((score, span, a, b))
    return candidates


def _unique_exact_pair(first, second, *, max_gap: int = _MAX_WINDOW_GAP, ambiguous_bases: int = 0,
                       max_mismatches: int | None = None):
    candidates = paired_candidates(first, second, max_gap=max_gap, ambiguous_bases=ambiguous_bases,
                                   max_mismatches=max_mismatches)
    if not candidates:
        return None
    score = max(item[0] for item in candidates)
    selected = [item for item in candidates if item[0] == score]
    return selected[0] if len(selected) == 1 else None


def _rank_large_pairs(index, reads, first, second, ambiguous_bases, max_mismatches=None):
    windows = index.alignment_windows(reads)
    ranges = []
    heap = []

    def entry(number, position):
        _, a, hits, base, _, _ = ranges[number]
        coordinate = hits[position][0]
        span = a.end - coordinate if a.reverse else coordinate - a.start
        return -(base + _genomic_span_penalty(span)), number, position, span

    left_scores = {hit: _placement_score(hit) - _neutral_reference_bases(index, reads[0], hit) for hit in first}
    right_scores = {hit: _placement_score(hit) - _neutral_reference_bases(index, reads[1], hit) for hit in second}
    for ordinal, a, right_score, hits, begin, end in _pair_ranges(
            first, second, _MAX_WINDOW_GAP, windows=windows, right_scores=right_scores):
        number = len(ranges)
        step = -1 if a.reverse else 1
        stop = begin - 1 if a.reverse else end
        ranges.append((ordinal, a, hits, left_scores[a] + right_score - ambiguous_bases, step, stop))
        heap.append(entry(number, end - 1 if a.reverse else begin))
    heapify(heap)

    # Within a range, the end nearest the other mate has the best span penalty.
    # Thus the first compatible pair removed from the heap establishes the final cutoff.
    best = None
    compatible_count = 0
    alternatives = {}
    while heap:
        negative_score, number, position, span = heappop(heap)
        score = -negative_score
        if best is not None and score < best - 1:
            break
        left_ordinal, a, hits, _, step, stop = ranges[number]
        _, right_ordinal, b = hits[position]
        if position + step != stop:
            heappush(heap, entry(number, position + step))
        if max_mismatches is not None and a.mismatches + b.mismatches > max_mismatches:
            continue
        forward, reverse = (b, a) if a.reverse else (a, b)
        if (forward.start > reverse.start or forward.end > reverse.end
                or not _mates_agree_on_junctions(forward, reverse, index=index)):
            continue
        compatible_count += 1
        best = score if best is None else best
        rank = windows[(a.contig, a.reverse)][forward.start >> _WINDOW_BITS]
        key = rank, a.blocks, a.cigar, b.blocks, b.cigar
        order = left_ordinal, right_ordinal
        pair = score, span, a, b
        current = alternatives.get(key)
        if current is None or score > current[0][0] or (score == current[0][0] and order < current[1]):
            alternatives[key] = pair, order
            if len(alternatives) > 10:
                return [], 0
    # The ordinary path allows a sole compatible pair outside seed windows.
    # Two compatible pairs already found during ranking rule out that exception.
    if compatible_count < 2:
        initial = list(islice(_range_candidates(first, second, _MAX_WINDOW_GAP, max_mismatches, index=index), 2))
        if len(initial) < 2:
            return [(left_scores[a] + right_scores[b] - ambiguous_bases + _genomic_span_penalty(span),
                     span, a, b) for _, _, span, a, b in initial], 0
    if not alternatives:
        return [], 0

    # The ordinary path retains the first insertion order of each CIGAR key,
    # including when a later placement with the same key supplies a higher score.
    def original_order(hit, placements):
        return next(i for i, p in enumerate(placements)
                    if (p.contig, p.reverse, p.blocks, p.cigar) == (hit.contig, hit.reverse, hit.blocks, hit.cigar))

    rows = [(key[0], pair, original_order(pair[2], first), original_order(pair[3], second))
            for key, (pair, _) in alternatives.items()]
    rows.sort(key=lambda item: (item[0], item[2], item[3]))
    # Heap traversal changes only candidate discovery. Apply the same
    # retained-seed tie order as the small Cartesian product path.
    ordered = []
    for rank, group in groupby(rows, key=lambda item: item[0]):
        ordered.extend(_order_window_pairs(index, reads, rank, (item[1] for item in group)))
    primary = min(range(len(ordered)), key=lambda i: (-ordered[i][0], ordered[i][1]))
    return ordered, primary


def _spliced_mate_has_coverage(hit, read_length):
    return (len(hit.blocks) == 1
            or sum(size for op, size in hit.cigar if op in (0, 7, 8)) >= int(0.66 * read_length))


def ranked_paired_candidates(index: StarSuffixIndex, reads: tuple[bytes, bytes], first, second, *,
                            ambiguous_bases: int = 0, max_mismatches: int | None = None):
    """Select close-scoring pairs in seed-window order and mark their primary index."""
    overhangs = tuple(tuple(hit for hit in hits if len(hit.blocks) == 1 or index.valid_splice_overhangs(hit))
                      for hits in (first, second))
    retained = tuple(tuple(hit for hit in hits if _spliced_mate_has_coverage(hit, len(read)))
                     for hits, read in zip(overhangs, reads, strict=True))
    selected, primary = _rank_candidate_pairs(index, reads, *retained, ambiguous_bases, max_mismatches)
    if not max_mismatches or overhangs == retained:
        return selected, primary

    # A short splice placement can supply the first part of a longer path.
    # Try joining it to a compatible indexed junction before rejecting it by length.
    partial, _ = _rank_candidate_pairs(index, reads, *overhangs, ambiguous_bases, max_mismatches)
    if len(partial) == 1:
        chain = _chain_spliced_mate(index, reads, partial[0], max_mismatches, 0)
        if (chain is not None and (not selected or chain[0] > selected[primary][0] + 1)
                and all(_spliced_mate_has_coverage(hit, len(read)) and index.valid_splice_overhangs(hit)
                        for hit, read in zip(chain[2:], reads, strict=True))):
            return [chain], 0
    return selected, primary


def _stable_placement_order(hit):
    return (hit.contig, hit.start, hit.reverse, hit.blocks, hit.cigar, hit.mismatches,
            hit.gap_cost, hit.clipped_ambiguous, hit.junction_score is not None, hit.junction_score or 0)


def _complete_linear_pair(pair):
    return all(len(hit.blocks) == 1 and not (hit.mismatches or hit.gap_cost or hit.clip_left or hit.clip_right)
               for hit in pair[2:])


def _order_by_retained_anchors(reads, pairs, pieces):
    anchors = tuple(piece for piece in pieces if piece[-1] and piece[-2] is None)
    if not anchors or len(pairs) < 2:
        return pairs

    def visit_order(pair):
        placements = pair[2:]
        offsets = tuple(len(reads[1 - side]) + 1 if hit.reverse else 0
                        for side, hit in enumerate(placements))
        # Window traversal includes a matching anchor before exploring the
        # branch without it.
        return tuple(not (query - offsets[side] == position - placements[side].start
                          and 0 <= query - offsets[side] <= len(reads[side]) - width)
                     for query, position, width, side, _, _ in anchors)

    return sorted(pairs, key=visit_order)


def _last_full_linear_visit(index, reads, pair, pieces):
    """Return the final seed visit able to recreate a full ungapped pair."""
    latest = []
    anchored = []
    for side, hit in enumerate(pair[2:]):
        read = reads[side]
        offset = len(reads[1 - side]) + 1 if hit.reverse else 0
        subject = None
        last = last_anchor = None
        for position in range(len(pieces) - 1, -1, -1):
            query_start, genomic_start, width, arm, junction, anchor = pieces[position]
            query_start -= offset
            if (arm != side or junction is not None or genomic_start - query_start != hit.start
                    or not 0 <= query_start <= len(read) - width or (last is not None and not anchor)):
                continue
            if subject is None:
                query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE_UNKNOWN)
                start = index.chromosome_offsets[hit.contig] + hit.start
                subject = index.genome[start:start + len(read)]
            stop = query_start + width
            left_width, left_edits = _extend_seed_end(query[:query_start][::-1], subject[:query_start][::-1],
                                                      hit.mismatches)
            right_width, right_edits = _extend_seed_end(query[stop:], subject[stop:], hit.mismatches)
            if (left_width != query_start or right_width != len(read) - stop
                    or left_edits + right_edits != hit.mismatches):
                continue
            if last is None:
                last = position
            if anchor:
                last_anchor = position
                break
        if last is None:
            return None
        latest.append(last)
        anchored.append(last_anchor)
    # A pair needs one anchor. Either arm can supply it, even when a later
    # non-anchor on that arm reaches the same diagonal.
    return max((tuple(sorted((anchor, latest[1 - side]))) for side, anchor in enumerate(anchored)
                if anchor is not None), default=None)


def _order_window_pairs(index, reads, window, alternatives):
    ranked = sorted(alternatives, key=lambda pair: (-pair[0], pair[1], pair[2].blocks, pair[3].blocks))
    for _, equal_score_and_span in groupby(ranked, key=lambda pair: pair[:2]):
        group = list(equal_score_and_span)
        if len(group) < 2:
            yield from group
            continue
        mismatched = any(hit.mismatches for pair in group for hit in pair[2:])
        minimum = 2 if mismatched else 3
        if len(group) < minimum or not all(
                hit.cigar == ((0, len(read)),) for pair in group for read, hit in zip(reads, pair[2:], strict=True)):
            yield from group
            continue
        _, retained = _rescue_seed_windows(index, reads)
        pieces = (retained or {}).get(window, ())
        if mismatched:
            # STAR evicts and reinserts an equal-scoring duplicate. Each
            # transcript's last accepted visit sets its final tie order.
            visits = [_last_full_linear_visit(index, reads, pair, pieces) for pair in group]
            if all(visit is not None for visit in visits):
                yield from (pair for _, pair in sorted(zip(visits, group, strict=True), key=lambda item: item[0]))
                continue
        yield from _order_by_retained_anchors(reads, group, pieces)


def _order_competing_window_ties(index, reads, ordered, primary):
    if (len(ordered) < 3 or not all(pair[:2] == ordered[0][:2] and _complete_linear_pair(pair)
                                    for pair in ordered)):
        return ordered, primary
    windows, retained = _rescue_seed_windows(index, reads)
    if retained is None:
        return ordered, primary
    groups = defaultdict(list)
    for pair in ordered:
        left, right = pair[2:]
        rank = windows.get((left.contig, left.reverse), {}).get(min(left.start, right.start) >> _WINDOW_BITS)
        if rank is None:
            return ordered, primary
        groups[rank].append(pair)
    if len(groups) < 2:
        return ordered, primary
    ranked = [pair for window, group in groups.items()
              for pair in _order_by_retained_anchors(reads, group, retained.get(window, ()))]
    return ranked, 0


def _rank_candidate_pairs(index, reads, first, second, ambiguous_bases, max_mismatches):
    # Seed-window ranking has an insertion-order tiebreak. Placement generators
    # can return sets, so feed the same order to both ranking paths.
    if len(first) > 1:
        first = sorted(first, key=_stable_placement_order)
    if len(second) > 1:
        second = sorted(second, key=_stable_placement_order)
    if len(first) * len(second) > 4096:
        ordered, primary = _rank_large_pairs(index, reads, first, second, ambiguous_bases, max_mismatches)
        return _order_competing_window_ties(index, reads, ordered, primary)
    candidates = paired_candidates(first, second, ambiguous_bases=ambiguous_bases,
                                   max_mismatches=max_mismatches, index=index)
    if not candidates:
        return candidates, 0
    if len(candidates) == 1:
        score, span, a, b = candidates[0]
        score -= _neutral_reference_bases(index, reads[0], a) + _neutral_reference_bases(index, reads[1], b)
        return [(score, span, a, b)], 0
    first_neutral = {hit: _neutral_reference_bases(index, reads[0], hit) for hit in {pair[2] for pair in candidates}}
    second_neutral = {hit: _neutral_reference_bases(index, reads[1], hit) for hit in {pair[3] for pair in candidates}}
    if any(first_neutral.values()) or any(second_neutral.values()):
        candidates = [(score - first_neutral[a] - second_neutral[b], span, a, b)
                      for score, span, a, b in candidates]
    windows = index.alignment_windows(reads)
    by_window = defaultdict(dict)
    for pair in candidates:
        score, _, a, b = pair
        one = windows.get((a.contig, a.reverse), {})
        rank = one.get(min(a.start, b.start) >> _WINDOW_BITS)
        if rank is None:
            continue
        key = a.blocks, a.cigar, b.blocks, b.cigar
        alternatives = by_window[rank]
        if key not in alternatives or score > alternatives[key][0]:
            alternatives[key] = pair
    if not by_window:
        return [], 0
    best_score = max(pair[0] for alternatives in by_window.values() for pair in alternatives.values())
    ordered = []
    for rank in sorted(by_window):
        alternatives = (pair for pair in by_window[rank].values() if pair[0] >= best_score - 1)
        ordered.extend(_order_window_pairs(index, reads, rank, alternatives))
    if len(ordered) > 10:
        return [], 0
    primary = min(range(len(ordered)), key=lambda i: (-ordered[i][0], ordered[i][1]))
    return _order_competing_window_ties(index, reads, ordered, primary)


def _select_pairs(index, sequence, a, b, ambiguous, multimapping, max_mismatches=None):
    if multimapping:
        return ranked_paired_candidates(index, sequence, a, b, ambiguous_bases=ambiguous,
                                        max_mismatches=max_mismatches)
    single = _unique_exact_pair(a, b, ambiguous_bases=ambiguous, max_mismatches=max_mismatches)
    return ([single] if single is not None else []), 0


def _select_chimeric_pairs(index, sequence, first, second, ambiguous, multimapping, max_mismatches=None):
    if not multimapping:
        first, second = (
            tuple(hit for hit in placements if len(hit.blocks) == 1 or index.valid_splice_overhangs(hit))
            for placements in (first, second)
        )
    return _select_pairs(index, sequence, first, second, ambiguous, multimapping, max_mismatches)


def _expression_end_lookup(index, sequence, max_mismatches, short_clip):
    length = sum(map(len, sequence))
    end_limit = length - int(0.66 * length)

    @cache
    def clipped_placements(read):
        return index.substitution_placements(read, max_mismatches, clip_ends=end_limit, rescue_ends=short_clip)

    return clipped_placements


def _clip_tied_mate_extension(index, read, hit, limit, *, covered_by=None):
    """Shorten the mate-facing end without changing its alignment score."""
    side = 0 if hit.reverse else -1
    start, end = hit.blocks[side]
    minimum = _ANNOTATED_OVERHANG_MIN if len(hit.blocks) > 1 else 1
    width = min(limit, end - start - minimum)
    if width <= 0 or hit.gap_cost:
        return None
    origin = index.chromosome_offsets[hit.contig]
    query = read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read
    if hit.reverse:
        query = query[hit.clip_left:hit.clip_left + width]
        target = index.genome[origin + start:origin + start + width]
    else:
        stop = len(query) - hit.clip_right
        query = query[stop - width:stop][::-1]
        target = index.genome[origin + end - width:origin + end][::-1]
    if any(base >= 4 for base in target):
        return None
    query = query.translate(_ENCODE).replace(b"N", b"\x04").replace(b"n", b"\x04")
    scores = tuple((1 if a == b else -1) if a < 4 and b < 4 else 0
                   for a, b in zip(query, target, strict=True))
    clip = _best_end_clip(scores, width, prefer_short_extension=True)
    removed_mismatches = scores[:clip].count(-1)
    if not clip or sum(scores[:clip]) or removed_mismatches > hit.mismatches:
        return None
    if covered_by is not None:
        begin, stop = (start, start + clip) if hit.reverse else (end - clip, end)
        if not any(first <= begin and stop <= last for first, last in covered_by):
            return None
    blocks = list(hit.blocks)
    blocks[side] = (start + clip, end) if hit.reverse else (start, end - clip)
    return replace(hit, blocks=tuple(blocks), mismatches=hit.mismatches - removed_mismatches,
                   clipped_ambiguous=hit.clipped_ambiguous + query[:clip].count(4),
                   clip_left=hit.clip_left + clip if hit.reverse else hit.clip_left,
                   clip_right=hit.clip_right if hit.reverse else hit.clip_right + clip)


def _clip_single_terminal_mismatch(index, sequence, pair, limit):
    """Keep the seed-side score maximum for a complete pair with one mismatch."""
    _, _, left, right = pair
    if (left.mismatches + right.mismatches != 1
            or any(len(hit.blocks) != 1 or hit.gap_cost or hit.clip_left or hit.clip_right
                   for hit in (left, right))):
        return pair

    side = int(bool(right.mismatches))
    hit = pair[side + 2]
    read = sequence[side]
    if hit.reverse:
        read = read.translate(_REVERSE_BASES)[::-1]
    start, end = hit.blocks[0]
    width = min(limit, (end - start - 1) // 2)
    if not width:
        return pair

    origin = index.chromosome_offsets[hit.contig]
    query = read.translate(_ENCODE)
    for front in (True, False):
        if front:
            bases = query[:width]
            target = index.genome[origin + start:origin + start + width]
        else:
            bases = query[-width:][::-1]
            target = index.genome[origin + end - width:origin + end][::-1]
        if any(a >= 4 or b >= 4 for a, b in zip(bases, target, strict=True)):
            continue
        scores = tuple(1 if a == b else -1 for a, b in zip(bases, target, strict=True))
        clip = _best_end_clip(scores, width, prefer_short_extension=True)
        if not clip or sum(scores[:clip]) != 0:
            continue
        anchors = index.indel_anchors(sequence)[side].get((hit.contig, hit.reverse), ())
        if any(size >= 14 and pos - offset == start
               and (offset < clip if front else offset + size > len(read) - clip)
               for offset, pos, size in anchors):
            continue
        left_clip, right_clip = (clip, 0) if front else (0, clip)
        repaired = replace(hit, blocks=((start + left_clip, end - right_clip),),
                           clip_left=left_clip, clip_right=right_clip, mismatches=0)
        ends = ((left,), (repaired,)) if side else ((repaired,), (right,))
        choices = paired_candidates(*ends, index=index)
        if choices:
            return choices[0]
    return pair


def _prefer_retained_clipped_novel_splice(index, reads, pair, maximum):
    """Stitch two retained genomic pieces on an ordinary mate with terminal clipping."""
    arms = pair[2:]
    if any(len(hit.blocks) != 1 or hit.gap_cost or hit.mismatches for hit in arms):
        return pair
    clipped = [side for side, hit in enumerate(arms) if hit.clip_left or hit.clip_right]
    if len(clipped) != 1:
        return pair
    side, = clipped
    hit, mate = arms[side], arms[1 - side]
    leading = bool(hit.clip_left)
    if (hit.clip_right and leading) or max(hit.clip_left, hit.clip_right) < 14:
        return pair
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return pair
    bins = windows.get((hit.contig, hit.reverse != bool(side)), {})
    window = bins.get(hit.start >> _WINDOW_BITS)
    if window is None or bins.get(mate.start >> _WINDOW_BITS) != window:
        return pair
    offset = len(reads[1 - side]) + 1 if hit.reverse else 0
    mate_offset = len(reads[side]) + 1 if mate.reverse else 0
    pieces = retained.get(window, ())
    if not _retained_seed_overlaps_block(pieces, 1 - side, mate_offset, mate.start, mate.end):
        return pair
    seeds = [(q - offset, g, width) for q, g, width, arm, junction, anchor in pieces
             if arm == side and junction is None and anchor and width >= 14]
    ranked = set()
    for first, second in combinations(seeds, 2):
        left_diag, right_diag = first[1] - first[0], second[1] - second[0]
        if left_diag >= right_diag or (right_diag != hit.start - hit.clip_left if leading else left_diag != hit.start):
            continue
        for stitched in _stitch_novel_window_pair(index, reads[side], mate, first, second, maximum):
            if leading:
                if (stitched.end != hit.end or stitched.clip_right
                        or not 0 < stitched.clip_left < hit.clip_left):
                    continue
            elif (stitched.start != hit.start or stitched.blocks[0][1] != hit.end or stitched.clip_left
                  or not 0 < stitched.clip_right < hit.clip_right or stitched.mismatches):
                continue
            if not index.valid_splice_overhangs(stitched) or _window_has_another_splice(stitched, mate, seeds):
                continue
            a, b = ((mate,), (stitched,)) if side else ((stitched,), (mate,))
            ranked.update(paired_candidates(a, b, max_mismatches=maximum, index=index))
    best = sorted(ranked, key=lambda candidate: (-candidate[0], candidate[1]))
    if not best or best[0][0] <= pair[0] + 1 or (len(best) > 1 and best[1][0] >= best[0][0] - 1):
        return pair
    return best[0]


def _prefer_budgeted_linear_pair(index, reads, pair, maximum):
    """Use the retained window's clipped linear pair when ordinary substitutions overspend the budget."""
    old = pair[2:]
    if sum(hit.mismatches for hit in old) <= maximum or any(len(hit.blocks) != 1 or hit.gap_cost for hit in old):
        return pair
    ranked = _legacy_window_transcripts(index, reads, maximum, include_secondary=True)
    if not ranked or (len(ranked) > 1 and ranked[1][0] >= ranked[0][0] - 1):
        return pair
    score, _, _, mates = ranked[0]
    if not all(mates) or not any(hit.clip_left or hit.clip_right for hit in mates):
        return pair
    for hit, previous in zip(mates, old, strict=True):
        if ((hit.contig, hit.reverse, hit.start - hit.clip_left)
                != (previous.contig, previous.reverse, previous.start - previous.clip_left)):
            return pair
    minimum = int(0.66 * sum(map(len, reads)))
    matched = sum(hit.end - hit.start - hit.mismatches for hit in mates)
    if min(score, matched) < minimum:
        return pair
    candidates = paired_candidates(mates[:1], mates[1:], index=index, max_mismatches=maximum)
    return candidates[0] if candidates and candidates[0][0] >= minimum else pair


def _retained_seed_overlaps_block(pieces, side, query, start, end):
    return any(arm == side and position - q == start - query
               and max(query, q) < min(query + end - start, q + width)
               for q, position, width, arm, _, _ in pieces)


def _clip_unseeded_terminal_deletion(index, reads, pair, maximum):
    """Trim an unsupported short side of a deletion when the retained arm cannot extend."""
    for side, hit in enumerate(pair[2:]):
        cigar = hit.gap_cigar
        if hit.mismatches or len(hit.blocks) != 1 or tuple(op for op, _ in cigar) != (0, 2, 0):
            continue
        left, gap, right = (length for _, length in cigar)
        if min(left, right) >= 14:
            continue
        leading = left < right
        clip = left if leading else right
        windows, retained = _rescue_seed_windows(index, reads)
        if not retained:
            continue
        rank = windows.get((hit.contig, hit.reverse != bool(side)), {}).get(hit.start >> _WINDOW_BITS)
        pieces = retained.get(rank, ())
        offset = len(reads[1 - side]) + 1 if hit.reverse else 0
        before = (offset, hit.start, hit.start + left)
        after = (offset + left, hit.start + left + gap, hit.end)
        short, core = (before, after) if leading else (after, before)
        if _retained_seed_overlaps_block(pieces, side, *short) or not _retained_seed_overlaps_block(
                pieces, side, *core):
            continue
        mate = pair[3 - side]
        available = maximum - mate.mismatches
        if available < 0:
            continue
        read = reads[side]
        query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE)
        _, start, end = core
        origin = index.chromosome_offsets[hit.contig]
        if leading:
            target = index.genome[origin + max(0, start - clip):origin + start][::-1]
            extension, _ = _extend_seed_end(query[:clip][::-1], target, available)
        else:
            target = index.genome[origin + end:origin + min(index.lengths[hit.contig], end + clip)]
            extension, _ = _extend_seed_end(query[-clip:], target, available)
        if extension:
            continue
        placement = replace(hit, blocks=((start, end),), gap_cigar=(), gap_cost=0,
                            clip_left=clip if leading else 0, clip_right=0 if leading else clip)
        first, second = ((mate,), (placement,)) if side else ((placement,), (mate,))
        candidates = paired_candidates(first, second, max_mismatches=maximum, index=index)
        if not candidates:
            continue
        aligned = sum(length for arm in (mate, placement) for op, length in arm.cigar if op == 0)
        if min(candidates[0][0], aligned - mate.mismatches) >= int(0.66 * sum(map(len, reads))):
            return candidates[0]
    return pair


def _prefer_retained_short_annotated_end(index, reads, pair, maximum):
    """Restore a retained seed-window path when an indexed short terminal exon has no seed."""
    ends = []
    for side, hit in enumerate(pair[2:]):
        if len(hit.blocks) < 3 or hit.gap_cost:
            continue
        for leading, (start, end), (a, b) in (
            (True, hit.blocks[0], (hit.blocks[0][1], hit.blocks[1][0])),
            (False, hit.blocks[-1], (hit.blocks[-2][1], hit.blocks[-1][0])),
        ):
            if end - start < _NOVEL_OVERHANG_MIN and index.known_splice(hit.contig, a, b):
                ends.append((side, leading, start, end))
    if not ends:
        return pair
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return pair
    unsupported = []
    for side, leading, start, end in ends:
        hit = pair[2 + side]
        rank = windows.get((hit.contig, hit.reverse != bool(side)), {}).get(start >> _WINDOW_BITS)
        query = hit.clip_left if leading else len(reads[side]) - hit.clip_right - (end - start)
        if hit.reverse:
            query += len(reads[1 - side]) + 1
        if not _retained_seed_overlaps_block(retained.get(rank, ()), side, query, start, end):
            unsupported.append((side, leading, end - start))
    if len(unsupported) != 1:
        return pair

    side, leading, width = unsupported[0]
    hit = pair[2 + side]
    mate = pair[3 - side]
    ordered = _legacy_window_transcripts(index, reads, maximum, spliced_arms=True, include_secondary=True)
    if not ordered or (len(ordered) > 1 and ordered[1][0] >= ordered[0][0] - 1):
        return pair
    score, _, _, mates = ordered[0]
    replacement, companion = mates[side], mates[1 - side]
    if (replacement is None or companion is None or len(replacement.blocks) != len(hit.blocks) - 1
            or replacement.contig != hit.contig or replacement.reverse != hit.reverse
            or (companion.contig, companion.reverse, companion.start, companion.cigar, companion.mismatches)
            != (mate.contig, mate.reverse, mate.start, mate.cigar, mate.mismatches)):
        return pair
    if leading:
        keep = hit.blocks[1:]
        compatible = (replacement.blocks[1:] == keep[1:] and replacement.blocks[0][1] == keep[0][1]
                      and 0 <= keep[0][0] - replacement.start <= width
                      and replacement.clip_right == hit.clip_right)
    else:
        keep = hit.blocks[:-1]
        compatible = (replacement.blocks[:-1] == keep[:-1] and replacement.blocks[-1][0] == keep[-1][0]
                      and 0 <= replacement.end - keep[-1][1] <= width
                      and replacement.clip_left == hit.clip_left)
    minimum = int(0.66 * sum(map(len, reads)))
    aligned = sum(length for hit in mates for op, length in hit.cigar if op == 0)
    if not compatible or min(score, aligned - replacement.mismatches - companion.mismatches) < minimum:
        return pair
    candidates = paired_candidates(mates[:1], mates[1:], index=index, max_mismatches=maximum)
    return candidates[0] if candidates and candidates[0][0] >= minimum else pair


def _retained_splice_terminal_seeds(index, reads, side, hit, leading, query_start, query_end):
    """Keep the terminal support from the selected junction and the genomic exon."""
    if leading:
        start, stop = hit.blocks[0]
        junction = stop, hit.blocks[1][0]
    else:
        start, stop = hit.blocks[-1]
        junction = hit.blocks[-2][1], start
    if not index.known_splice(hit.contig, *junction):
        return ()
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return ()
    bins = windows.get((hit.contig, hit.reverse != bool(side)), {})
    window = bins.get(start >> _WINDOW_BITS)
    offset = len(reads[1 - side]) + 1 if hit.reverse else 0
    selected, genomic = [], []
    for query, position, width, arm, splice, anchor in retained.get(window, ()):
        begin = query - offset
        end = begin + width
        if (arm != side or not anchor or not query_start <= begin < end <= query_end
                or position - begin != start - query_start):
            continue
        if splice == junction:
            selected.append((begin, end))
        elif splice is None and width >= 14:
            genomic.append((begin, end))
    return (*selected, *genomic) if selected else ()


def _clip_seed_anchored_end(index, reads, pair, limit, maximum, *, leading=False, ties_only=False):
    """Keep the earliest extension score maximum reached from an indexed seed."""
    anchors = None
    best = pair
    for side, hit in enumerate(pair[2:]):
        if not hit.mismatches or hit.gap_cost:
            continue
        read = reads[side]
        query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE)
        start, end = hit.blocks[0 if leading else -1]
        block_width = end - start
        minimum = _ANNOTATED_OVERHANG_MIN if len(hit.blocks) > 1 else 1
        width = min(block_width - minimum, 2 * limit)
        if width <= 0:
            continue
        offset = index.chromosome_offsets[hit.contig]
        if leading:
            block_start = hit.clip_left
            block_end = block_start + block_width
            terminal = query[block_start:block_start + width]
            target = index.genome[offset + start:offset + start + width]
        else:
            block_end = len(query) - hit.clip_right
            block_start = block_end - block_width
            terminal = query[block_end - width:block_end][::-1]
            target = index.genome[offset + end - width:offset + end][::-1]
        if (not ties_only and len(hit.blocks) == 1 and terminal[0] == target[0]
                and (leading or len(pair[3 - side].blocks) == 1)):
            continue
        if any(base >= 4 for base in target):
            continue
        scores = tuple(1 if base == reference else -1
                       for base, reference in zip(terminal, target, strict=True))
        clip = _best_end_clip(scores, width, prefer_short_extension=True)
        removed = scores[:clip].count(-1)
        if not 0 < removed <= hit.mismatches or (ties_only and sum(scores[:clip]) != 0):
            continue

        if anchors is None:
            anchors = index.indel_anchors(reads)
        seeds = ()
        if len(hit.blocks) > 1 and sum(scores[:clip]) == 0:
            seeds = _retained_splice_terminal_seeds(index, reads, side, hit, leading, block_start, block_end)
        if not seeds:
            seeds = ((q, q + size) for q, position, size in anchors[side].get((hit.contig, hit.reverse), ())
                     if size >= 14 and position - q == start - block_start)
        if leading:
            if min((q for q, stop in seeds if stop <= block_end), default=-1) != block_start + clip:
                continue
            refined = replace(hit, blocks=((start + clip, end), *hit.blocks[1:]),
                              clip_left=hit.clip_left + clip, mismatches=hit.mismatches - removed)
        else:
            if max((stop for q, stop in seeds if q >= block_start), default=0) != block_end - clip:
                continue
            refined = replace(hit, blocks=(*hit.blocks[:-1], (start, end - clip)),
                              clip_right=hit.clip_right + clip, mismatches=hit.mismatches - removed)
        if not index.valid_splice_overhangs(refined):
            continue
        mates = ((refined,), (pair[3],)) if side == 0 else ((pair[2],), (refined,))
        candidates = paired_candidates(*mates, index=index, max_mismatches=maximum)
        if (candidates and (not ties_only or candidates[0][0] == pair[0])
                and (candidates[0][0], -sum(hit.mismatches for hit in candidates[0][2:])) >
                (best[0], -sum(hit.mismatches for hit in best[2:]))):
            best = candidates[0]
    return best


def _rerank_linear_overlap(index, sequence, pair, maximum):
    """Prefer a higher scoring seed window over an indel at a shared mate start."""
    score, _, left, right = pair
    if (left.start != right.start or bool(left.gap_cost) == bool(right.gap_cost)
            or any(hit.mismatches or len(hit.blocks) != 1 for hit in (left, right))):
        return pair
    ordered = _legacy_window_transcripts(index, sequence, maximum)
    recovered, _ = _rescue_expression_clipped_linear_window(index, sequence, ordered, maximum)
    if len(recovered) == 1 and recovered[0][0] > score + 1 and all(
        (candidate.contig, candidate.start, candidate.reverse) == (prior.contig, prior.start, prior.reverse)
        for candidate, prior in zip(recovered[0][2:], pair[2:], strict=True)
    ):
        return recovered[0]
    return pair


def _rerank_seed_extensions(index, sequence, pair, maximum):
    """Extend both mates from retained STAR seeds using their shared mismatch budget."""
    score, _, *original = pair
    edits = sum(hit.mismatches for hit in original)
    blocks = max(len(hit.blocks) for hit in original)
    if not edits or blocks > 2 or any(hit.gap_cost for hit in original):
        return pair

    def locus(hit):
        junctions = tuple((donor, acceptor) for (_, donor), (acceptor, _) in pairwise(hit.blocks))
        return hit.contig, hit.reverse, hit.start - hit.clip_left, junctions

    if blocks == 1:
        ranked = _legacy_window_transcripts(index, sequence, maximum, include_secondary=True)
    else:
        # A mate clipped on both sides already has two selected local ends.
        # The annotated-mate search only re-evaluates one of those ends.
        if any(hit.clip_left and hit.clip_right for hit in original):
            return pair
        side, anchor = next((side, hit) for side, hit in enumerate(original) if len(hit.blocks) == 2)
        if anchor.mismatches or not index.known_splice(anchor.contig, anchor.blocks[0][1], anchor.blocks[1][0]):
            return pair
        ranked = _legacy_window_transcripts(index, sequence, maximum, include_secondary=True, spliced_arms=True,
                                            annotated_mate=(side, anchor), arm_budget_mate=(side, anchor))
    if not ranked:
        return pair
    recovered_score, span, _, hits = ranked[0]
    if not all(hits) or tuple(map(locus, original)) != tuple(map(locus, hits)):
        return pair
    if any(hit.gap_cost or not index.valid_splice_overhangs(hit) for hit in hits):
        return pair
    recovered_edits = sum(hit.mismatches for hit in hits)
    if (recovered_score, -recovered_edits) <= (score, -edits):
        return pair
    if len(ranked) > 1 and ranked[1][0] >= recovered_score - 1 and ranked[1][3] != hits:
        return pair
    aligned_matches = sum(end - start for hit in hits for start, end in hit.blocks) - recovered_edits
    if min(recovered_score, aligned_matches) < int(0.66 * sum(map(len, sequence))):
        return pair
    return recovered_score, span, *hits


def _clip_expression_pair_overlap(index, sequence, left, right, limit):
    """Keep the shorter equal-score extension when its bases are covered by the other mate."""
    if not (left.start < right.end and right.start < left.end):
        return left, right
    return tuple(
        (_clip_tied_mate_extension(index, read, hit, limit, covered_by=mate.blocks) or hit)
        if hit.mismatches else hit
        for read, hit, mate in zip(sequence, (left, right), (right, left), strict=True)
    )


def _rerank_terminal_novel_splice(index, reads, pair, maximum):
    """Compare an unannotated final splice with continuations from the same indexed exon path."""
    alternatives = []
    for side, hit in enumerate(pair[2:]):
        if len(hit.blocks) < 2 or hit.gap_cigar or hit.clip_left or hit.clip_right:
            continue
        mate = pair[3 - side]
        if len(hit.blocks) == 2 and len(mate.blocks) == 1:
            continue
        annotated = [index.known_splice(hit.contig, donor, acceptor)
                     for (_, donor), (acceptor, _) in pairwise(hit.blocks)]
        if annotated[-1] or not all(annotated[:-1]):
            continue

        origin = index.chromosome_offsets[hit.contig]
        read = reads[side]
        query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE)
        prefix = hit.blocks[:-1]
        consumed = sum(end - start for start, end in prefix)
        reference = b"".join(index.genome[origin + start:origin + end] for start, end in prefix)
        mismatches = _bounded_mismatches(query[:consumed], reference, maximum)
        remaining = maximum - mate.mismatches - mismatches
        if remaining < 0:
            continue
        start = StarPlacement(hit.contig, prefix, hit.reverse)
        for continuation in index._follow_junctions(query, start, consumed, hit.reverse, novel=False,
                                                      noncanonical=False, cache={}, max_mismatches=remaining):
            candidate = replace(continuation, mismatches=mismatches + continuation.mismatches)
            ends = ((candidate,), (mate,)) if side == 0 else ((mate,), (candidate,))
            alternatives.extend(choice for choice in paired_candidates(*ends, index=index,
                                                                         max_mismatches=maximum)
                                if choice[0] > pair[0] + 1)
    alternatives.sort(key=lambda choice: (-choice[0], choice[1]))
    if alternatives and (len(alternatives) == 1 or alternatives[0][0] > alternatives[1][0] + 1):
        return alternatives[0]
    return pair


def _rescue_expression_ends(index, sequence, known_a, known_b, ambiguous, multimapping, max_mismatches,
                            clipped_placements, short_clip=0):
    # A uniquely mapped, full-length mate constrains the placement of a long clipped end.
    if (len(known_a) == 1) == (len(known_b) == 1):
        return [], 0
    side = int(len(known_a) == 1)
    read = sequence[side]
    (anchor,) = known_a if side else known_b
    rescued = clipped_placements(read)
    if len(anchor.blocks) <= 2:
        # Defer multi-junction anchors to transcript-level candidate ranking.
        rescued = {hit for hit in rescued
                   if len(hit.blocks) == 1 or 2 * (hit.clip_left + hit.clip_right) <= len(read)}
    if not rescued:
        return [], 0
    first, second = (known_a, rescued) if side else (rescued, known_b)
    selected, primary = _filter_expression_rescue(index, sequence, first, second, ambiguous, multimapping, max_mismatches)
    if selected or not short_clip:
        return selected, primary
    # Tied extensions on overlapping mates can leave the anchor beyond
    # the shortened end of its partner. Try the shorter anchor in that case.
    crossing = any(
        anchor.contig == hit.contig and anchor.reverse != hit.reverse
        and (0 < hit.start - anchor.start <= short_clip and hit.end <= anchor.end if anchor.reverse
             else 0 < anchor.end - hit.end <= short_clip and anchor.start <= hit.start)
        for hit in rescued
    )
    if crossing:
        shorter = _clip_tied_mate_extension(index, sequence[1 - side], anchor, short_clip)
        if shorter is not None:
            first, second = ((shorter,), rescued) if side else (rescued, (shorter,))
            return _filter_expression_rescue(index, sequence, first, second, ambiguous, multimapping, max_mismatches)
    return [], 0


def _expression_mate_anchor(placements, short_clip):
    best = []
    best_score = None
    for hit in placements:
        if hit.gap_cost or max(hit.clip_left, hit.clip_right) > short_clip:
            continue
        splice = 2 * (len(hit.blocks) - 1) if hit.junction_score is None else hit.junction_score
        aligned = sum(end - start for start, end in hit.blocks)
        score = aligned - 2 * hit.mismatches + splice + _genomic_span_penalty(hit.end - hit.start)
        if best_score is None or score > best_score:
            best_score, best = score, [hit]
        elif score == best_score:
            best.append(hit)
    return tuple(best) if len(best) == 1 else ()


def _rescue_expression_both_ends(index, sequence, ambiguous, multimapping, max_mismatches, clipped_placements):
    """Pair clipped genomic placements when neither end was a usable full-length anchor."""
    ends = []
    for read in sequence:
        contiguous = {hit for hit in clipped_placements(read) if len(hit.blocks) == 1}
        if not contiguous:
            return [], 0
        ends.append(contiguous)
    first, second = ends
    selected, primary = _filter_expression_rescue(index, sequence, first, second, ambiguous,
                                                  multimapping, max_mismatches)
    for _, _, left, right in selected:
        start, end = max(left.start, right.start), min(left.end, right.end)
        width = end - start
        if width < 14 or width != min(left.end - left.start, right.end - right.start):
            return [], 0
        overlap = []
        for read, hit in zip(sequence, (left, right), strict=True):
            oriented = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).upper()
            offset = hit.clip_left + start - hit.start
            overlap.append(oriented[offset:offset + width])
        if overlap[0] != overlap[1] or b"N" in overlap[0]:
            return [], 0
    return selected, primary


def _extend_seed_end(query, subject, max_mismatches):
    """Find the first highest-scoring local extension from an exact seed."""
    score = best = count = best_count = width = 0
    for offset, (base, reference) in enumerate(zip(query, subject), 1):
        if reference == _SPACER:
            break
        if base >= 4 or reference >= 4:
            continue
        if base == reference:
            score += 1
            if score > best:
                best, best_count, width = score, count, offset
        else:
            if count == max_mismatches:
                break
            score -= 1
            count += 1
    return width, best_count


def _local_seed_placements(index, sequence, side, mate, maximum, short_clip, *, shared_windows=None, windows=None):
    """Extend a local exact seed in the window supported by its mate."""
    maximum -= mate.mismatches if mate is not None else 0
    if maximum < 0:
        return set()
    sizes = tuple(map(len, sequence))
    read = sequence[side]
    oriented = (read, read.translate(_REVERSE_BASES)[::-1])
    queries = tuple(s.translate(_ENCODE).replace(b"N", b"\x04").replace(b"n", b"\x04") for s in oriented)
    offset = sizes[0] + 1 if side else 0
    placements = set()
    checked = set()
    for seed in index.seed_pieces(sequence):
        position = seed.start - offset
        if position < 0 or position + seed.length > sizes[side] or seed.length < 14 or seed.last - seed.first > 300:
            continue
        for rank in range(seed.first, seed.last):
            seed_hit = index._placement(index.suffixes[rank], seed.length, minimum_overhang=1)
            if seed_hit is None or (mate is not None and seed_hit.contig != mate.contig):
                continue
            spliced = len(seed_hit.blocks) == 2
            if not spliced and seed.length < 18:
                continue
            reverse_template = seed_hit.reverse != seed.backwards
            reverse = reverse_template != bool(side)
            if mate is not None:
                if reverse == mate.reverse or abs(seed_hit.start - mate.start) > _MAX_WINDOW_GAP:
                    continue
            elif windows.get((seed_hit.contig, reverse_template), {}).get(seed_hit.start >> _WINDOW_BITS) not in shared_windows:
                continue
            begin = sizes[side] - position - seed.length if reverse_template else position
            end = begin + seed.length
            key = (seed_hit.contig, seed_hit.blocks, begin, end, reverse)
            if key in checked:
                continue
            checked.add(key)
            query = queries[reverse]
            first, last = seed_hit.blocks[0], seed_hit.blocks[-1]
            origin = index.chromosome_offsets[seed_hit.contig]
            boundary = origin + index.lengths[seed_hit.contig]
            subject_seed = b"".join(index.genome[origin + start:origin + stop] for start, stop in seed_hit.blocks)
            if query[begin:end] != subject_seed:
                continue
            genomic_begin, genomic_end = origin + first[0], origin + last[1]
            left, left_edits = _extend_seed_end(query[:begin][::-1],
                index.genome[max(origin, genomic_begin - begin):genomic_begin][::-1], maximum)
            right, right_edits = _extend_seed_end(query[end:],
                index.genome[genomic_end:min(boundary, genomic_end + len(query) - end)], maximum - left_edits)
            clip_left, clip_right = begin - left, len(query) - end - right
            if spliced:
                blocks = ((first[0] - left, first[1]), (last[0], last[1] + right))
                if min(stop - start for start, stop in blocks) < _ANNOTATED_OVERHANG_MIN:
                    continue
            else:
                if mate is not None and max(clip_left, clip_right) <= short_clip:
                    continue
                blocks = ((first[0] - left, first[1] + right),)
            ambiguous = query[:clip_left].count(4) + query[end+right:].count(4)
            placements.add(StarPlacement(seed_hit.contig, blocks, reverse, mismatches=left_edits + right_edits,
                                         clip_left=clip_left, clip_right=clip_right, clipped_ambiguous=ambiguous))
    return placements


def _spliced_mate_coverage(placements, read_length):
    """Apply STAR's per-mate minimum aligned length before pair ranking."""
    return {hit for hit in placements if _spliced_mate_has_coverage(hit, read_length)}


def _stitch_undercovered_spliced_mate(index, sequence, pair, maximum, short_clip):
    """Complete an undercovered annotated mate from two compatible retained junctions."""
    score, _, left, right = pair
    hits = left, right
    missing = [side for side, (hit, read) in enumerate(zip(hits, sequence, strict=True))
               if not _spliced_mate_coverage((hit,), len(read))]
    if len(missing) != 1:
        return None
    side, = missing
    source, mate = hits[side], hits[1 - side]
    if (len(source.blocks) != 2 or source.gap_cost or source.mismatches or mate.gap_cost or mate.mismatches
            or mate.clip_left or mate.clip_right):
        return None
    read = sequence[side]
    if read.translate(None, _BASES):
        return None
    partial = _local_seed_placements(index, sequence, side, mate, maximum, short_clip)
    partial = [h for h in partial if not h.gap_cost and not h.mismatches and len(h.blocks) == 2
               and index.known_splice(h.contig, h.blocks[0][1], h.blocks[1][0])]
    if source not in partial:
        return None
    query = (read.translate(_REVERSE_BASES)[::-1] if source.reverse else read).translate(_ENCODE)
    origin = index.chromosome_offsets[source.contig]
    combined = set()
    for fragment in partial:
        if fragment == source or fragment.reverse != source.reverse or fragment.contig != source.contig:
            continue
        beginning, ending = sorted((fragment, source), key=lambda h: h.start)
        shared_left, shared_right = beginning.blocks[-1], ending.blocks[0]
        if max(shared_left[0], shared_right[0]) >= min(shared_left[1], shared_right[1]):
            continue
        shared_query = beginning.clip_left + beginning.blocks[0][1] - beginning.blocks[0][0]
        if shared_left[0] - shared_query != shared_right[0] - ending.clip_left:
            continue
        blocks = beginning.blocks[0], (shared_left[0], shared_right[1]), ending.blocks[1]
        at = beginning.clip_left
        for start, stop in blocks:
            width = stop - start
            if query[at:at + width] != index.genome[origin + start:origin + stop]:
                break
            at += width
        else:
            if at + ending.clip_right == len(query):
                combined.add(StarPlacement(source.contig, blocks, source.reverse,
                                           clip_left=beginning.clip_left, clip_right=ending.clip_right))
    fits = _spliced_mate_coverage(combined, len(read))
    first, second = ((mate,), fits) if side else (fits, (mate,))
    ranked = sorted(paired_candidates(first, second, max_mismatches=maximum, index=index),
                    key=lambda p: (-p[0], p[1]))
    if not ranked or ranked[0][0] <= score or (len(ranked) > 1 and ranked[0][0] - ranked[1][0] <= 1):
        return None
    return ranked[0]


def _extend_annotated_terminal(index, sequence, pair, maximum):
    """Complete an existing splice path with a retained junction at a clipped end."""
    score, _, *hits = pair
    choices = set()
    for side, hit in enumerate(hits):
        mate = hits[1 - side]
        if (len(hit.blocks) < 2 or hit.gap_cost or hit.clipped_ambiguous
                or max(hit.clip_left, hit.clip_right) < _ANNOTATED_OVERHANG_MIN or min(hit.clip_left, hit.clip_right)
                or mate.gap_cost or mate.mismatches >= maximum or mate.clipped_ambiguous):
            continue
        splices = {(left[1], right[0]) for left, right in pairwise(hit.blocks)}
        if not all(index.known_splice(hit.contig, left, right) for left, right in splices):
            continue
        windows, pieces = _rescue_seed_windows(index, sequence)
        window = windows.get((hits[0].contig, hits[0].reverse), {}).get(min(x.start for x in hits) >> _WINDOW_BITS)
        if pieces is None or window is None:
            continue
        anchors = pieces.get(window, ())
        offset = len(sequence[1 - side]) + 1 if hit.reverse else 0
        read = sequence[side]
        query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE_UNKNOWN)
        if any(base >= 4 for base in query):
            continue
        origin = index.chromosome_offsets[hit.contig]
        cap = index.lengths[hit.contig]
        remaining = maximum - mate.mismatches
        for start, position, width, read_side, junction, anchor in anchors:
            if not anchor or read_side != side or junction is None or junction in splices or width < 3:
                continue
            donor, acceptor = junction
            if hit.clip_right:
                left, right = hit.blocks[-1]
                if position != acceptor or not left + 3 <= donor <= right:
                    continue
                cut = sum(end - begin for begin, end in hit.blocks[:-1]) + donor - left
                length = len(query) - cut
                if start - offset != cut or length < width or acceptor + length > cap:
                    continue
                blocks = (*hit.blocks[:-1], (left, donor), (acceptor, acceptor + length))
            else:
                left, right = hit.blocks[0]
                if position + width != donor or not left <= acceptor <= right - 3:
                    continue
                cut = hit.clip_left + acceptor - left
                if start - offset + width != cut or cut < width or donor < cut:
                    continue
                blocks = ((donor - cut, donor), (acceptor, right), *hit.blocks[1:])
            subject = b"".join(index.genome[origin + start:origin + end] for start, end in blocks)
            if len(subject) != len(query) or any(base >= 4 for base in subject):
                continue
            edits = _bounded_mismatches(query, subject, remaining)
            if edits > remaining:
                continue
            extended = StarPlacement(hit.contig, blocks, hit.reverse, mismatches=edits)
            if not index.valid_splice_overhangs(extended):
                continue
            first, second = ((mate,), (extended,)) if side else ((extended,), (mate,))
            choices.update(fit for fit in paired_candidates(first, second, max_mismatches=maximum, index=index)
                           if fit[0] > score + 1)
    return next(iter(choices)) if len(choices) == 1 else None


def _chain_spliced_mate(index, sequence, pair, maximum, short_clip):
    return (_stitch_undercovered_spliced_mate(index, sequence, pair, maximum, short_clip)
            or _extend_annotated_terminal(index, sequence, pair, maximum))


def _rescue_short_annotated_terminal(index, sequence, pair, maximum):
    """Extend a one- or two-base terminal clip only with exact exon evidence."""
    score, _, *hits = pair
    clipped = [side for side, hit in enumerate(hits) if len(hit.blocks) == 2
               and bool(hit.clip_left) != bool(hit.clip_right)
               and max(hit.clip_left, hit.clip_right) < _ANNOTATED_OVERHANG_MIN]
    if len(clipped) != 1:
        return None
    side, = clipped
    hit, mate = hits[side], hits[1 - side]
    if (hit.gap_cost or hit.clipped_ambiguous or mate.gap_cost or mate.clipped_ambiguous
            or mate.mismatches or mate.clip_left or mate.clip_right or len(mate.blocks) != 2
            or not index.known_splice(hit.contig, hit.blocks[0][1], hit.blocks[1][0])):
        return None
    read = sequence[side]
    query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE_UNKNOWN)
    if any(base >= 4 for base in query):
        return None
    windows, retained = _rescue_seed_windows(index, sequence)
    if not retained:
        return None
    window = windows.get((hit.contig, hit.reverse != bool(side)), {}).get(hit.start >> _WINDOW_BITS)
    shift = len(sequence[1 - side]) + 1 if hit.reverse else 0
    seeds = defaultdict(list)
    for start, position, width, read_side, splice, anchor in retained.get(window, ()):
        if read_side == side and anchor and width >= _ANNOTATED_OVERHANG_MIN and splice is not None:
            seeds[splice].append((start - shift, position, width))
    origin = index.chromosome_offsets[hit.contig]
    cap = index.lengths[hit.contig]
    fits = set()
    for (donor, acceptor), anchors in seeds.items():
        if not index.known_splice(hit.contig, donor, acceptor):
            continue
        if hit.clip_right:
            left, right = hit.blocks[-1]
            if not left + _ANNOTATED_OVERHANG_MIN <= donor <= right:
                continue
            cut = hit.blocks[0][1] - hit.start + donor - left
            stop = acceptor + len(query) - cut
            if not acceptor + _ANNOTATED_OVERHANG_MIN <= stop <= cap:
                continue
            blocks = hit.blocks[0], (left, donor), (acceptor, stop)
            limits = [q + width for q, pos, width in anchors
                      if cut <= q and q + width <= len(query) and pos - acceptor == q - cut]
        else:
            left, right = hit.blocks[0]
            if not left <= acceptor <= right - _ANNOTATED_OVERHANG_MIN:
                continue
            cut = hit.clip_left + acceptor - left
            start = donor - cut
            if start < 0 or cut < _ANNOTATED_OVERHANG_MIN:
                continue
            blocks = (start, donor), (acceptor, right), hit.blocks[1]
            limits = [q for q, pos, width in anchors if 0 <= q and q + width <= cut and pos - start == q]
        if not limits:
            continue
        subject = b"".join(index.genome[origin + lo:origin + hi] for lo, hi in blocks)
        if len(subject) != len(query) or any(base >= 4 for base in subject):
            continue
        left_clip = right_clip = 0
        if hit.clip_right:
            edge = max(limits)
            if query[:edge] != subject[:edge]:
                continue
            consumed, errors = _extend_seed_end(query[edge:], subject[edge:], maximum)
            right_clip = len(query) - edge - consumed
            blocks = (*blocks[:-1], (blocks[-1][0], blocks[-1][1] - right_clip))
        else:
            edge = min(limits)
            if query[edge:] != subject[edge:]:
                continue
            consumed, errors = _extend_seed_end(query[:edge][::-1], subject[:edge][::-1], maximum)
            left_clip = edge - consumed
            blocks = ((blocks[0][0] + left_clip, blocks[0][1]), *blocks[1:])
        if errors or min(hi - lo for lo, hi in blocks) < _ANNOTATED_OVERHANG_MIN:
            continue
        restored = StarPlacement(hit.contig, blocks, hit.reverse, clip_left=left_clip, clip_right=right_clip)
        if index.valid_splice_overhangs(restored):
            mates = ((mate,), (restored,)) if side else ((restored,), (mate,))
            fits.update(fit for fit in paired_candidates(*mates, max_mismatches=maximum, index=index)
                        if fit[0] > score + 1)
    return next(iter(fits)) if len(fits) == 1 else None


def _bridge_extension_mismatches(query, subject, seed_length, maximum, prior_errors=0):
    """Use the first maximum while extending the earlier fragment at a mate transition."""
    score = best_score = errors = best_errors = 0
    for extended, (base, reference) in enumerate(zip(query, subject), 1):
        if reference == _SPACER:
            break
        if base >= 4 or reference >= 4:
            continue
        if base == reference:
            score += 1
            if score > best_score and prior_errors + errors <= min(maximum, 0.3 * (seed_length + extended)):
                best_score, best_errors = score, errors
        else:
            if prior_errors + errors >= maximum:
                break
            score -= 1
            errors += 1
    return best_errors


def _multi_seed_bridge_allows(index, read, forward, reverse, anchors, maximum):
    """Try each retained collinear seed core before extending into the mate."""
    origin = index.chromosome_offsets[forward.contig] + forward.start
    query = read.translate(_ENCODE_UNKNOWN)
    target = index.genome[origin:min(origin + len(read), index.chromosome_offsets[forward.contig]
                                     + index.lengths[forward.contig])]
    for start in {q for q, _ in anchors}:
        before = _bounded_mismatches(query[:start], target[:start], maximum)
        for end in {stop for q, stop in anchors if q >= start}:
            core = _bounded_mismatches(query[start:end], target[start:end], maximum)
            extended = _bridge_extension_mismatches(query[end:], target[end:], end - start - core, maximum, core)
            if before + core + extended + reverse.mismatches <= maximum:
                return True
    return False


def _ordered_bridge_allows(index, sequence, pair, maximum, windows, pieces):
    """Check the shared mismatch budget when the earlier mate has one retained anchor."""
    _, _, a, b = pair
    forward, reverse = (b, a) if a.reverse else (a, b)
    if len(forward.blocks) != 1 or len(reverse.blocks) != 2 or not forward.clip_right or not reverse.mismatches:
        return True
    side = int(a.reverse)
    read = sequence[side]
    window_bins = windows.get((forward.contig, bool(side)), {})
    ranks = {window_bins.get(bin_number) for bin_number in range(
        forward.start >> _WINDOW_BITS, ((forward.end - 1) >> _WINDOW_BITS) + 1)}
    anchors = {(q, q + length)
               for rank in ranks for q, g, length, mate, junction, _ in pieces.get(rank, ())
               if mate == side and junction is None and q >= forward.clip_left
               and g == forward.start + q - forward.clip_left and g + length <= forward.end}
    if not anchors:
        return True
    seed_start, seed_end = max(anchors, key=lambda anchor: anchor[1] - anchor[0])
    if any(start < seed_start or end > seed_end for start, end in anchors):
        if forward.mismatches + reverse.mismatches < maximum:
            return True
        # Recheck the joint window if the local placement clipped away an
        # indexed flank that can start this mate on the same diagonal.
        diagonal = forward.start - forward.clip_left
        query_stop = len(read) - forward.clip_right
        if (not forward.clip_left and not forward.gap_cigar
                and max(stop for _, stop in anchors) == query_stop):
            # A local lookup can stop exactly at the last seed and reserve the
            # remaining mismatch allowance for the spliced mate. STAR extends
            # the first mate toward the spacer before adding the second.
            all_anchors = {(q, q + width) for rank in ranks
                           for q, pos, width, mate, _, _ in pieces.get(rank, ())
                           if mate == side and pos - q == diagonal and q + width <= query_stop}
            if not _multi_seed_bridge_allows(index, read, forward, reverse, all_anchors, maximum):
                return False
        if not any(mate == side and junction is not None and q >= query_stop and g - q == diagonal
                   for rank in ranks for q, g, _, mate, junction, _ in pieces.get(rank, ())):
            return True
        ranked = _legacy_window_transcripts(index, sequence, maximum, spliced_arms=True, stitch_retained=True)
        if not ranked or not all(ranked[0][3]) or ranked[0][0] >= int(0.66 * sum(map(len, sequence))):
            return True
        early, late = (ranked[0][3][side], ranked[0][3][1 - side])
        # If the complete seed window recovers these same two placements, use
        # its score filter result rather than the independently extended ends.
        return not (early.contig == late.contig == forward.contig and not early.reverse and late.reverse
                    and len(early.blocks) == 1 and early.start - early.clip_left == forward.start - forward.clip_left
                    and late.blocks == reverse.blocks)

    # STAR extends the inner end at the mate transition before extending
    # the beginning of the transcript with the remaining mismatch budget.
    query = read.translate(_ENCODE).replace(b"N", b"\x04").replace(b"n", b"\x04")
    chromosome = index.chromosome_offsets[forward.contig]
    origin = chromosome + forward.start - forward.clip_left
    boundary = chromosome + index.lengths[forward.contig]
    right = index.genome[origin + seed_end:min(boundary, origin + len(read))]
    right_edits = _bridge_extension_mismatches(query[seed_end:], right, seed_end - seed_start, maximum)
    left_begin = forward.clip_left
    left = index.genome[origin + left_begin:origin + seed_start]
    left_edits = _bounded_mismatches(query[left_begin:seed_start], left, maximum)
    return right_edits + reverse.mismatches + left_edits <= maximum


def _anchor_window_hits(index, seeds):
    """Retain every anchor occurrence before allocating windows or truncating their scans."""
    intervals = np.asarray([(s.first, s.last, s.length) for s in seeds], dtype=np.int64).reshape(-1, 3)
    hits = [[] for _ in seeds]
    rows = _project_anchors(index._index_arrays[1], len(index.genome), index.strand_bit, intervals,
                            _WINDOW_ANCHOR_LIMIT, *index._placement_arrays, index.overhang, index.junction_length)
    for i, contig, first, last, second, stop, reverse in rows:
        blocks = ((first, last), (second, stop)) if second >= 0 else ((first, last),)
        hits[i].append((contig, bool(reverse) != seeds[i].backwards, blocks))
    return hits


def _seed_window_hits(index, seed, bounds=None):
    """Project a seed's original suffix interval without sorting or deduplication."""
    arrays = getattr(index, "_index_arrays", None)
    if arrays is not None and seed.last - seed.first >= 4:
        projected = _array_project_exact_hits(
            arrays[1], len(index.genome), index.strand_bit, seed.first, seed.last, seed.length,
            *index._placement_arrays, index.overhang, index.junction_length, 1)
        if bounds is not None:
            projected = _restrict_to_windows(projected, bounds, seed.backwards, index.window_bits)
        for contig, first, last, second, stop, reverse in projected.tolist():
            blocks = ((first, last), (second, stop)) if second >= 0 else ((first, last),)
            yield contig, bool(reverse) != seed.backwards, blocks
        return
    for rank in range(seed.first, seed.last):
        hit = index._placement(index.suffixes[rank], seed.length, minimum_overhang=1)
        if hit is not None:
            yield hit.contig, hit.reverse != seed.backwards, hit.blocks


def _store_seed_in_window(pieces, minimum, piece, limit=_WINDOW_SEED_LIMIT):
    """Retain source-ordered seed pieces, with anchors protected at the window cap."""
    read_start, genomic_start, length, side, junction, anchor = piece
    if not anchor and length < minimum:
        return minimum
    for i, previous in enumerate(pieces):
        old_read, old_genomic, old_length, old_side, old_junction, _ = previous
        if (side == old_side and junction == old_junction
                and genomic_start + old_read == old_genomic + read_start
                and (old_read <= read_start < old_read + old_length
                     or old_read <= read_start + length < old_read + old_length)):
            if length > old_length:
                pieces.pop(i)
                break
            return minimum
    else:
        if len(pieces) == limit:
            minimum = min((candidate[2] for candidate in pieces if not candidate[-1]), default=None)
            if minimum is None:
                return None
            if not anchor and length < minimum:
                return minimum
            pieces[:] = [candidate for candidate in pieces if candidate[-1] or candidate[2] > minimum]
        if not anchor and length <= minimum:
            return minimum
    insert = next((i for i, candidate in enumerate(pieces) if read_start < candidate[0]), len(pieces))
    pieces.insert(insert, piece)
    return minimum


def _rescue_seed_windows(index, sequence):
    retained = getattr(index, "_retained_seed_windows", None)
    return _build_rescue_seed_windows(index, sequence) if retained is None else retained(sequence)


def _rescue_pair_has_seed_window(index, sequence):
    """Check whether window allocation can rule out a recovered ordinary pair."""
    anchors = tuple(seed for seed in index.seed_pieces(sequence)
                    if seed.last - seed.first <= _WINDOW_ANCHOR_LIMIT)
    # An indexed junction can split a suffix into two pieces. An incoming
    # non-anchor can overflow a window already holding the full anchor limit.
    remaining = 2 * sum(seed.last - seed.first for seed in anchors)
    by_chromosome_strand = defaultdict(int)
    highest = 0
    for seed in anchors:
        for rank in range(seed.first, seed.last):
            remaining -= 2
            hit = index._placement(index.suffixes[rank], seed.length, minimum_overhang=1)
            if hit is None:
                continue
            key = hit.contig, hit.reverse != seed.backwards
            by_chromosome_strand[key] += len(hit.blocks)
            highest = max(highest, by_chromosome_strand[key])
            if highest >= _WINDOW_SEED_LIMIT:
                return bool(_rescue_seed_windows(index, sequence)[1])
            # Each window is within one chromosome and strand. The raw count
            # bounds capacity only after at least one anchor actually projects.
            if highest + remaining < _WINDOW_SEED_LIMIT:
                return True
    return bool(highest)


def _build_rescue_seed_windows(index, sequence):
    """Reject a read if distributing seeds exceeds an all-anchor window's capacity."""
    seeds = index.seed_pieces(sequence)
    windows = index.alignment_windows(sequence)
    if not windows:
        return windows, {}
    pieces = defaultdict(list)
    minimum = defaultdict(int)
    # STAR's last allocated slot is outside the nW initialization loop on
    # overflow. Start its scratch list empty per molecule, never with stale
    # memory from a previous read or with data in the cached window map.
    overflow_bins = getattr(windows, "overflow_bins", ())
    overflow_pieces = []
    overflow_minimum = 0
    total = sum(map(len, sequence)) + 1
    split = len(sequence[0]) + 1
    bits = getattr(index, "window_bits", _WINDOW_BITS)
    cached = windows.anchor_hits if getattr(windows, "anchor_seeds", None) is seeds else None
    bounds = None
    for i, seed in enumerate(seeds):
        anchor = seed.last - seed.first <= _WINDOW_ANCHOR_LIMIT
        side = int(seed.start >= split)
        if anchor and cached is not None:
            hits = cached[i]
        else:
            if not anchor and cached is not None and not overflow_bins and bounds is None:
                # Only apply the coarse filter to non-anchors. Spill slots can
                # still receive a hit after removal from the live window map.
                bounds = np.zeros((len(index.lengths) * 2, 2), dtype=np.int64)
                for (chrom, strand), bins in windows.items():
                    if bins:
                        bounds[2 * chrom + strand] = min(bins), max(bins) + 1
            hits = _seed_window_hits(index, seed, bounds)
        for contig, reverse, blocks in hits:
            key = contig, reverse
            window_bins = windows.get(key)
            if not window_bins and not overflow_bins:
                continue
            read_start = total - seed.start - seed.length if reverse else seed.start
            junction = (blocks[0][1], blocks[1][0]) if len(blocks) == 2 else None
            for start, stop in blocks:
                length = stop - start
                position = start >> bits
                window = window_bins.get(position) if window_bins else None
                if window is not None:
                    threshold = _store_seed_in_window(pieces[window], minimum[window],
                                                      (read_start, start, length, side, junction, anchor))
                    if threshold is None:
                        return windows, None
                    minimum[window] = threshold
                elif overflow_bins and (key, position) in overflow_bins:
                    # All such bins, even on different chromosomes or strands,
                    # share one WA slot. Compare diagonals in genome coordinates.
                    origin = index.chromosome_offsets[contig]
                    sj = None if junction is None else (origin + junction[0], origin + junction[1])
                    overflow_minimum = _store_seed_in_window(
                        overflow_pieces, overflow_minimum, (read_start, origin + start, length, side, sj, anchor))
                    if overflow_minimum is None:
                        return windows, None
                read_start += length
    return windows, {rank: tuple(seeds) for rank, seeds in pieces.items()}


def _local_indexed_terminal_has_seed(index, reads, mates, windows=None, pieces=None):
    """Require a retained exon seed when using an annotated terminal overhang below the ordinary minimum."""
    for side, hit in enumerate(mates):
        if len(hit.blocks) != 2 or hit.gap_cost:
            continue
        left, right = hit.blocks
        if min(left[1] - left[0], right[1] - right[0]) >= _NOVEL_OVERHANG_MIN:
            continue
        if not index.known_splice(hit.contig, left[1], right[0]):
            continue
        if windows is None:
            windows, pieces = _rescue_seed_windows(index, reads)
            if pieces is None:
                # The ordinary retained-window filter handles overflow.
                return True
        bins = windows.get((hit.contig, hit.reverse != bool(side)), {})
        read_offset = len(reads[1 - side]) + 1 if hit.reverse else 0
        position = hit.clip_left + read_offset
        for start, stop in hit.blocks:
            if stop - start < _NOVEL_OVERHANG_MIN:
                # Seeds are stored by their genomic start, which can be
                # in an earlier bin even when they overlap this exon.
                start_bin = max(0, start - (position - read_offset)) >> _WINDOW_BITS
                end_bin = (stop - 1) >> _WINDOW_BITS
                ranks = {bins.get(number) for number in range(start_bin, end_bin + 1)}
                if not any(_retained_seed_overlaps_block(pieces.get(rank, ()), side, position, start, stop)
                           for rank in ranks):
                    return False
            position += stop - start
    return True


def _filter_local_seed_rescue(index, sequence, first, second, ambiguous, multimapping, maximum):
    selected, primary = _filter_expression_rescue(index, sequence, first, second, ambiguous, multimapping, maximum)
    if not selected:
        return [], 0
    windows, pieces = _rescue_seed_windows(index, sequence)
    if pieces is None:
        return [], 0
    if len(selected) == 1:
        if not _ordered_bridge_allows(index, sequence, selected[0], maximum, windows, pieces):
            return [], 0
        _, _, left, right = selected[0]
        if not _local_indexed_terminal_has_seed(index, sequence, (left, right), windows, pieces):
            return _competing_stitched_expression_pairs(index, sequence, selected, maximum, require_retained=True)
        if not ambiguous and _expression_short_linear_window(index, sequence, (left, right), maximum):
            return [], 0
    return selected, primary


def _rescue_expression_local_splice(index, sequence, a, b, ambiguous, multimapping, maximum, short_clip):
    anchors = _expression_mate_anchor(a, short_clip), _expression_mate_anchor(b, short_clip)
    first, second = set(a), set(b)
    if anchors[1]:
        first.update(_local_seed_placements(index, sequence, 0, anchors[1][0], maximum, short_clip))
    if anchors[0]:
        second.update(_local_seed_placements(index, sequence, 1, anchors[0][0], maximum, short_clip))
    if len(first) == len(a) and len(second) == len(b):
        return [], 0
    first = _spliced_mate_coverage(first, len(sequence[0]))
    second = _spliced_mate_coverage(second, len(sequence[1]))
    return _filter_local_seed_rescue(index, sequence, first, second, ambiguous, multimapping, maximum)


def _shared_spliced_seed_windows(index, sequence):
    """Project exact pieces from both mates into a shared STAR seed window."""
    windows = index.alignment_windows(sequence)
    split = len(sequence[0]) + 1
    sides = defaultdict(lambda: (set(), set()))
    for seed in index.seed_pieces(sequence):
        side = int(seed.start >= split)
        if seed.length < 14 or seed.last - seed.first > 300:
            continue
        for rank in range(seed.first, seed.last):
            hit = index._placement(index.suffixes[rank], seed.length, minimum_overhang=1)
            if hit is None:
                continue
            template_strand = hit.reverse != seed.backwards
            window = windows.get((hit.contig, template_strand), {}).get(hit.start >> _WINDOW_BITS)
            if window is None:
                continue
            if seed.length >= 18 or len(hit.blocks) == 2:
                sides[window][side].add(len(hit.blocks) == 2)
    return windows, {rank for rank, (a,b) in sides.items() if a and b and (True in a or True in b)}


def _rescue_expression_shared_spliced_window(index, sequence, ambiguous, multimapping, maximum, short_clip):
    windows, shared = _shared_spliced_seed_windows(index, sequence)
    if not shared:
        return [], 0
    first, second = (
        _spliced_mate_coverage(_local_seed_placements(index, sequence, side, None, maximum, short_clip,
                                                       shared_windows=shared, windows=windows), len(sequence[side]))
        for side in (0, 1))
    if not first or not second:
        return [], 0
    selected, primary = _filter_local_seed_rescue(index, sequence, first, second, ambiguous, multimapping, maximum)
    if selected and any(len(hit.blocks) == 2 for hit in selected[primary][2:]):
        return selected, primary
    return [], 0


def _rescue_expression_spliced_indel(index, sequence, a, b, ambiguous, multimapping, max_mismatches):
    # The mapped mate can contain substitutions, but must give a single complete alignment.
    first, second = ({hit for hit in placements if not (hit.clip_left or hit.clip_right or hit.gap_cost)}
                     for placements in (a, b))
    if (len(first) == 1) == (len(second) == 1):
        return [], 0
    if len(first) == 1:
        second = index.annotated_indel_placements(sequence[1], _INTRON_MIN - 1, first, minimum_junctions=1)
    else:
        first = index.annotated_indel_placements(sequence[0], _INTRON_MIN - 1, second, minimum_junctions=1)
    return _filter_expression_rescue(index, sequence, first, second, ambiguous, multimapping, max_mismatches)


def _rescue_expression_anchored_deletions(index, sequence, placements, exact, anchors, ambiguous,
                                          multimapping, max_indel, max_mismatches):
    """Anchor an otherwise missed deletion with a full-length genomic mate."""
    candidates = []
    for side, read in enumerate(sequence):
        matches = set()
        other = 1 - side
        if not exact[other]:
            mates = [mate for mate in placements[other]
                     if len(mate.blocks) == 1 and not (mate.clip_left or mate.clip_right)
                     and (0 < mate.mismatches <= max_mismatches and not mate.gap_cost
                          or mate.mismatches == 0 and len(mate.gap_cigar) == 3
                          and mate.gap_cigar[1][0] in (1, 2))]
            if len(mates) <= 10:
                for mate in mates:
                    matches.update(index.anchored_deletion_placements(
                        read, anchors[side], mate, max_indel, max_mismatches - mate.mismatches,
                        require_equivalent_splits=bool(mate.gap_cost)))
        candidates.append(matches)
    if not any(candidates):
        return [], 0
    first, second = (set(hits) | found for hits, found in zip(placements, candidates, strict=True))
    return _filter_expression_rescue(index, sequence, first, second, ambiguous, multimapping, max_mismatches)



def _shared_deletion_placements(index, read, contig, reverse, seeds, maximum, mismatch_limit):
    """Find full linear alignments supported by seeds on both sides of a deletion."""
    if read.translate(None, _BASES):
        return {}
    query = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(_ENCODE)
    origin = index.chromosome_offsets[contig]
    diagonals = defaultdict(list)
    for offset, position, width in seeds:
        if width >= 14 and position >= offset:
            diagonals[position - offset].append((offset, offset + width))
    placements = defaultdict(list)
    for start, left in diagonals.items():
        for deletion in range(1, maximum + 1):
            right = diagonals.get(start + deletion)
            stop = start + len(query) + deletion
            if not right or stop > index.lengths[contig]:
                continue
            last_left = max(end for _, end in left)
            first_right = min(begin for begin, _ in right)
            first = min(end for _, end in left)
            last = max(begin for begin, _ in right)
            if first > last:
                continue
            subject = index.genome[origin + start:origin + stop]
            options = [
                (_bounded_mismatches(query[:split], subject[:split], mismatch_limit)
                 + _bounded_mismatches(query[split:], subject[split + deletion:], mismatch_limit), split)
                for split in range(first, last + 1)
            ]
            edits, split = min(options)
            if edits > mismatch_limit:
                continue
            if first_right == last_left and (edits, last_left) in options:
                split = last_left
            else:
                rightmost = max(at for cost, at in options if cost == edits)
                if subject[split:rightmost] != subject[split + deletion:rightmost + deletion]:
                    continue
            cigar = (0, split), (2, deletion), (0, len(query) - split)
            # The genomic block includes deleted bases. Remove their match
            # score as well as STAR's gap-open and extension penalties.
            placement = StarPlacement(contig, ((start, stop),), reverse, mismatches=edits,
                                      gap_cost=2 + 3 * deletion, gap_cigar=cigar)
            placements[start + split, deletion].append(placement)
    return placements


def _rescue_expression_shared_deletion(index, sequence, anchors, maximum, mismatch_limit):
    """Pair two anchored mates that independently support the same short deletion."""
    pairs = {}
    for (contig, reverse), first in anchors[0].items():
        second = anchors[1].get((contig, not reverse))
        if not second:
            continue
        left = _shared_deletion_placements(index, sequence[0], contig, reverse, first, maximum, mismatch_limit)
        if not left:
            continue
        right = _shared_deletion_placements(index, sequence[1], contig, not reverse, second, maximum, mismatch_limit)
        for key in left.keys() & right.keys():
            for score, span, a, b in paired_candidates(left[key], right[key], max_mismatches=mismatch_limit,
                                                       index=index):
                pairs[a, b] = score, span, a, b
    if not pairs:
        return [], 0
    supported = sorted(pairs.values(), key=lambda pair: (-pair[0], pair[1]))
    score, _, left, right = supported[0]
    minimum = int(0.66 * sum(map(len, sequence)))
    matches = sum(map(len, sequence)) - left.mismatches - right.mismatches
    if min(matches, score) < minimum or (len(supported) > 1 and score - supported[1][0] <= 1):
        return [], 0
    return supported[:1], 0


def _rescue_expression_anchored_insertions(index, sequence, exact, anchors, ambiguous,
                                           multimapping, max_indel, max_mismatches):
    """Recover a short insertion opposite an exact genomic mate."""
    candidates = [set(), set()]
    for side, read in enumerate(sequence):
        mates = [hit for hit in exact[1 - side]
                 if len(hit.blocks) == 1 and not (hit.mismatches or hit.clip_left or hit.clip_right or hit.gap_cost)]
        if not 0 < len(mates) <= 10:
            continue
        for mate in mates:
            hits = index.anchored_insertion_placements(read, anchors[side], mate, max_indel, max_mismatches)
            if hits:
                candidates[side].update(hits)
                candidates[1 - side].add(mate)
    return _filter_expression_rescue(index, sequence, *candidates, ambiguous, multimapping, max_mismatches)


def _prefer_expression_anchored_insertion(index, reads, selected, primary, anchors, ambiguous,
                                          multimapping, max_indel, maximum):
    """Compare a seed-supported insertion with its clipped expression alignment."""
    if len(selected) != 1:
        return selected, primary
    score, _, *pair = selected[primary]
    for side, clipped in enumerate(pair):
        mate = pair[1 - side]
        if (bool(clipped.clip_left) == bool(clipped.clip_right) or len(clipped.blocks) != 1 or clipped.gap_cost
                or not _is_exact_annotated_chimeric_mate(index, mate)):
            continue
        terminal_op = -1 if clipped.clip_left else 0
        aligned = clipped.end - clipped.start
        hits = index.anchored_insertion_placements(reads[side], anchors[side], mate, max_indel, maximum)
        full = {hit for hit in hits if not (hit.clip_left or hit.clip_right)
                and hit.reverse == clipped.reverse and hit.mismatches == clipped.mismatches
                and hit.cigar[terminal_op] == (0, aligned)
                and (hit.end == clipped.end if clipped.clip_left else hit.start == clipped.start)}
        first, second = ((mate,), full) if side else (full, (mate,))
        recovered, best = _filter_expression_rescue(index, reads, first, second, ambiguous, multimapping, maximum)
        if len(recovered) == 1 and recovered[best][0] > score + 1:
            return recovered, best
    return selected, primary


def _extend_insertion_clipped_mate(index, read, mate, remaining):
    """Extend the clipped outer end after scoring its mate's insertion."""
    origin = index.chromosome_offsets[mate.contig]
    if mate.reverse and mate.clip_right:
        query = read.translate(_REVERSE_BASES)[::-1].translate(_ENCODE)
        start = origin + mate.end
        stop = min(start + mate.clip_right, origin + index.lengths[mate.contig])
        width, edits = _extend_seed_end(query[len(query) - mate.clip_right:], index.genome[start:stop], remaining)
        return replace(mate, blocks=((mate.start, mate.end + width),), clip_right=mate.clip_right - width,
                       mismatches=mate.mismatches + edits)
    if not mate.reverse and mate.clip_left:
        query = read.translate(_ENCODE)
        stop = origin + mate.start
        width, edits = _extend_seed_end(query[:mate.clip_left][::-1],
                                       index.genome[max(origin, stop - mate.clip_left):stop][::-1], remaining)
        return replace(mate, blocks=((mate.start - width, mate.end),), clip_left=mate.clip_left - width,
                       mismatches=mate.mismatches + edits)
    return mate


def _rescue_expression_insertion_with_clipped_mate(index, reads, maximum_gap, maximum_edits):
    """Pair a retained genomic insertion with a seed-supported soft-clipped mate."""
    _, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return [], 0
    ordered = _legacy_window_transcripts(index, reads, maximum_edits, include_secondary=True)
    if not ordered:
        return [], 0
    minimum = int(0.66 * sum(map(len, reads)))
    ranked = {}
    for _, _, window, arms in ordered:
        if any(hit is None or len(hit.blocks) != 1 for hit in arms):
            continue
        for side, mate in enumerate(reversed(arms)):
            if bool(mate.clip_left) == bool(mate.clip_right):
                continue
            hit = arms[side]
            offset = len(reads[1 - side]) + 1 if hit.reverse else 0
            mate_offset = len(reads[side]) + 1 if mate.reverse else 0
            seeds = []
            mate_supported = mate_has_gap = False
            mate_diagonal = mate.start - mate.clip_left
            mate_end = len(reads[1 - side]) - mate.clip_right
            for query, position, width, arm, junction, anchor in retained[window]:
                if junction is not None or not anchor or width < 14:
                    continue
                if arm == side:
                    seeds.append((query - offset, position, width))
                else:
                    begin = query - mate_offset
                    diagonal = position - begin
                    mate_supported |= diagonal == mate_diagonal
                    if mate.clip_left:
                        clipped = min(begin + width, mate.clip_left) - begin
                    else:
                        clipped = begin + width - max(begin, mate_end)
                    shift = abs(diagonal - mate_diagonal)
                    # An exact piece in the clip can pay the gap penalty. Defer
                    # this pair until its mate's competing gap has been scored.
                    mate_has_gap |= 0 < shift < _INTRON_MIN and clipped >= min(14, 2 + 2 * shift)
            if len(seeds) < 2 or not mate_supported:
                continue
            anchors = {(mate.contig, hit.reverse): seeds}
            alternatives = index.anchored_insertion_placements(
                reads[side], anchors, mate, maximum_gap, maximum_edits - mate.mismatches)
            for alternative in alternatives:
                remaining = maximum_edits - alternative.mismatches - mate.mismatches
                extended = _extend_insertion_clipped_mate(index, reads[1 - side], mate, remaining)
                first, second = ((extended,), (alternative,)) if side else ((alternative,), (extended,))
                for pair in paired_candidates(first, second, max_mismatches=maximum_edits, index=index):
                    score, _, left, right = pair
                    aligned = sum(width for hit in (left, right) for op, width in hit.cigar if op == 0)
                    if score >= minimum and aligned - left.mismatches - right.mismatches >= minimum:
                        ranked[pair] = ranked.get(pair, False) or mate_has_gap
    best = sorted(ranked, key=lambda pair: (-pair[0], pair[1]))
    if not best or ranked[best[0]] or best[0][0] <= ordered[0][0] + 1 or (len(best) > 1 and best[1][0] >= best[0][0] - 1):
        return [], 0
    return best[:1], 0


def _rescue_expression_shared_insertion(index, reads, maximum_gap, maximum_edits):
    """Recover an insertion independently supported by both mates."""
    windows, pieces = _rescue_seed_windows(index, reads)
    if pieces is None:
        return [], 0
    contexts = {rank: key for key, bins in windows.items() for rank in bins.values()}
    selected = _shared_insertion_pairs(index, reads, contexts, pieces, maximum_gap, maximum_edits)
    if not selected and maximum_gap < _MAX_SHARED_INSERTION:
        longer = _shared_insertion_pairs(index, reads, contexts, pieces, _MAX_SHARED_INSERTION, maximum_edits)
        # Only extend the ordinary gap limit when both mates support the
        # same long insertion. Leave a competing short insertion unresolved.
        if longer and all(any(op == 1 and width > maximum_gap for op, width in hit.cigar)
                          for hit in longer[0][2:]):
            selected = longer
    return selected, 0


def _competing_ambiguous_shared_insertion(index, reads, pair, maximum_gap, maximum_edits):
    """Recover a short insertion supported on both clipped ends despite uncalled outer bases."""
    score, _, *previous = pair
    # Two single-base insertions cost at least 10 combined aligned bases
    # and gap points, without charging for the genomic span or uncalled bases.
    if sum(map(len, reads)) - 10 <= score + 1 or any(
            len(hit.blocks) != 1 or hit.gap_cost or bool(hit.clip_left) == bool(hit.clip_right) for hit in previous):
        return []
    windows, pieces = _rescue_seed_windows(index, reads)
    if not pieces:
        return []
    first, second = previous
    strand = first.reverse
    bins = windows.get((first.contig, strand), {})
    rank = bins.get(first.start >> _WINDOW_BITS)
    if rank is None or rank != bins.get(second.start >> _WINDOW_BITS):
        return []
    choices = _shared_insertion_pairs(index, reads, {rank: (first.contig, strand)}, {rank: pieces.get(rank, ())},
                                      maximum_gap, maximum_edits, allow_unknown=True)
    if not choices or choices[0][0] <= score + 1:
        return []
    for old, new in zip(previous, choices[0][2:], strict=True):
        if (old.clip_left and old.end != new.end) or (old.clip_right and old.start != new.start):
            return []
    return choices


def _shared_insertion_pairs(index, reads, contexts, pieces, maximum_gap, maximum_edits, *, allow_unknown=False):
    pairs = {}
    minimum = int(0.66 * sum(map(len, reads)))
    for rank, window in pieces.items():
        contig, strand = contexts[rank]
        anchors = [], []
        for query, position, width, side, junction, _ in window:
            if junction is not None or width < 14:
                continue
            if strand != bool(side):
                query -= len(reads[1 - side]) + 1
            anchors[side].append((query, position, width))
        diagonals = (sorted({position - query for query, position, _ in arm}) for arm in anchors)
        if not all(any(second - first <= maximum_gap for first, second in zip(values, values[1:]))
                   for values in diagonals):
            continue
        left, right = (_insertion_alleles_in_window(index, reads[side], contig, strand != bool(side),
                                                    anchors[side], anchors[1 - side], maximum_gap, maximum_edits,
                                                    allow_unknown=allow_unknown)
                       for side in (0, 1))
        for allele in left.keys() & right.keys():
            for score, span, first, second in paired_candidates(left[allele], right[allele],
                                                                max_mismatches=maximum_edits, index=index):
                matches = sum(width for hit in (first, second) for op, width in hit.cigar if op == 0)
                matches -= first.mismatches + second.mismatches
                if allow_unknown:
                    neutral = sum(_neutral_query_bases(read, hit) + _neutral_reference_bases(index, read, hit)
                                  for read, hit in zip(reads, (first, second), strict=True))
                    score -= neutral
                if min(matches, score) >= minimum:
                    pairs[first, second] = score, span, first, second
    if not pairs:
        return []
    ranked = sorted(pairs.values(), key=lambda pair: (-pair[0], pair[1], pair[2].blocks, pair[3].blocks))
    if len(ranked) > 1 and ranked[0][0] - ranked[1][0] <= 1:
        return []
    return ranked[:1]


def _insertion_alleles_in_window(index, read, contig, reverse, seeds, other_seeds, maximum_gap, maximum_edits,
                                *, allow_unknown=False):
    _, start, _ = max(other_seeds, key=lambda seed: seed[2])
    hits = index.retained_insertion_placements(read, seeds, contig, reverse, maximum_gap, maximum_edits,
                                               near=start, allow_unknown=allow_unknown)
    encoding = _ENCODE_UNKNOWN if allow_unknown else _ENCODE
    oriented = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(encoding)
    origin = index.chromosome_offsets[contig]
    by_allele = defaultdict(list)
    for hit in hits:
        if hit.clip_left or hit.clip_right:
            continue
        (_, cut), (_, length), _ = hit.cigar
        bases = oriented[cut:cut + length]
        if 4 in bases:
            continue
        position = hit.start + cut
        # Normalize equivalent placements within repeated bases for the mate check.
        # Keep the seed-supported CIGAR when writing the alignment.
        while position > 0 and index.genome[origin + position - 1] == bases[-1]:
            position -= 1
            bases = bases[-1:] + bases[:-1]
        by_allele[position, bases].append(hit)
    return by_allele



def _has_unique_insertion_seed_split(index, read, hit, anchors):
    """Require the usable exact seed pairs to agree on the best insertion cut."""
    (_, chosen), (_, gap), (_, _) = hit.cigar
    if hit.reverse:
        read = read.translate(_REVERSE_BASES)[::-1]
    query = read.translate(_ENCODE)
    origin = index.chromosome_offsets[hit.contig]
    target = index.genome[origin + hit.start:origin + hit.end]
    # An intermediate diagonal supports a different chain with two shorter
    # insertions. Leave that chain to the ordinary alignment search.
    if any(width >= 14 and hit.start - gap < g - q < hit.start for q, g, width in anchors):
        return False
    leading = [(q + width, width) for q, g, width in anchors if g - q == hit.start]
    trailing = [(q, q + width) for q, g, width in anchors if g - q == hit.start - gap]

    @cache
    def edits_at(cut):
        return _bounded_mismatches(query[:cut] + query[cut + gap:], target, len(query))

    chosen_edits = edits_at(chosen)
    supported = False
    for end, left_width in leading:
        for start, stop in trailing:
            right_width = stop - max(start, end + gap)
            if right_width <= 0:
                continue
            # STAR trims overlaps at the first piece and searches uncovered
            # bases. Short pieces can support a competing cut in the window.
            cut = min(range(end, max(end, start - gap) + 1), key=edits_at)
            if cut != chosen and edits_at(cut) <= chosen_edits:
                return False
            if cut == chosen and min(left_width, right_width) >= 14:
                supported = True
    # Distinct placements with equal sequence support can both survive
    # STAR's window search, even when sampling retained only one seed path.
    return supported and not any(
        edits_at(cut) <= chosen_edits for cut in range(1, len(target)) if cut != chosen
    )


def _equivalent_insertion_projection(index, read, hit, anchors):
    """Identify tied cuts that remove the same bases in the alignment."""
    (_, chosen), (_, gap), _ = hit.cigar
    if any(width >= 14 and hit.start - gap < position - offset < hit.start
           for offset, position, width in anchors):
        return None
    if hit.reverse:
        read = read.translate(_REVERSE_BASES)[::-1]
    query = read.translate(_ENCODE)
    origin = index.chromosome_offsets[hit.contig]
    target = index.genome[origin + hit.start:origin + hit.end]
    normalized = query[:chosen] + query[chosen + gap:]
    mismatches = _bounded_mismatches(normalized, target, len(query))
    equivalent = False
    for cut in range(1, len(target)):
        if cut == chosen:
            continue
        alternative = query[:cut] + query[cut + gap:]
        if _bounded_mismatches(alternative, target, mismatches) > mismatches:
            continue
        first, last = sorted((chosen, cut))
        if alternative != normalized or normalized[first:last] != target[first:last]:
            return None
        equivalent = True
    if not equivalent:
        return None
    leading = [offset + width for offset, position, width in anchors
               if width >= 14 and position - offset == hit.start]
    trailing = [(offset, offset + width) for offset, position, width in anchors
                if width >= 14 and position - offset == hit.start - gap]
    if any(end <= chosen <= max(end, begin - gap) and stop - max(begin, chosen + gap) >= 14
           for end in leading for begin, stop in trailing):
        return query, normalized
    return None


def _retained_equivalent_insertion(index, reads, side, pair, anchors, maximum_gap):
    """Select the common cut where retained seeds agree and the mate stays fixed."""
    hit, mate = pair[2 + side], pair[3 - side]
    projection = _equivalent_insertion_projection(index, reads[side], hit, anchors)
    if projection is None:
        return None
    query, normalized = projection
    (_, chosen), (_, gap), _ = hit.cigar
    windows, pieces = _rescue_seed_windows(index, reads)
    if not pieces:
        return None
    window = windows.get((hit.contig, hit.reverse != bool(side)), {}).get(hit.start >> _WINDOW_BITS)
    offsets = tuple(len(reads[1 - arm]) + 1 if placement.reverse else 0
                    for arm, placement in enumerate(pair[2:]))
    leading, trailing = [], []
    for read_start, position, size, arm, junction, anchored in pieces.get(window, ()):
        offset = read_start - offsets[arm]
        diagonal = position - offset
        if anchored and size >= 14:
            if junction is not None or (arm != side and diagonal != mate.start):
                return None
            if arm == side and (
                (abs(diagonal - hit.start) >= _INTRON_MIN and abs(diagonal - (hit.start - gap)) >= _INTRON_MIN)
                or (offset > chosen and hit.start - gap - maximum_gap <= diagonal < hit.start - gap)
                or (offset + size <= chosen and hit.start < diagonal <= hit.start + maximum_gap)
            ):
                return None
        if arm == side and junction is None:
            if diagonal == hit.start:
                leading.append(offset + size)
            elif diagonal == hit.start - gap:
                trailing.append((offset, offset + size))
    if mate.mismatches:
        mate_read = reads[1 - side]
        if mate.reverse:
            mate_read = mate_read.translate(_REVERSE_BASES)[::-1]
        origin = index.chromosome_offsets[mate.contig]
        target = index.genome[origin + mate.start:origin + mate.end]
        if _has_competing_terminal_clip(mate_read.translate(_ENCODE), target, 2 * maximum_gap):
            return None
    cuts = set()
    for end in leading:
        for begin, stop in trailing:
            if stop <= max(begin, end + gap):
                continue
            for cut in range(end, max(end, begin - gap) + 1):
                if query[:cut] + query[cut + gap:] == normalized:
                    cuts.add(cut)
                    break
    if len(cuts) != 1:
        return None
    cut, = cuts
    return replace(hit, gap_cigar=((0, cut), (1, gap), (0, len(query) - cut - gap)))


def _retained_short_terminal_insertion(index, sequence, pair, maximum_gap, maximum_edits, *, multimapping):
    """Stitch a short terminal piece retained by STAR's ordinary seed window."""
    first, second = pair[2:]
    if any(len(hit.blocks) != 1 or hit.gap_cost for hit in (first, second)):
        return []
    clipped = [side for side, hit in enumerate((first, second)) if hit.clip_left or hit.clip_right]
    if len(clipped) != 1:
        return []
    side, = clipped
    hit, mate = pair[2 + side], pair[3 - side]
    if min(hit.clip_left, hit.clip_right) or not 6 <= max(hit.clip_left, hit.clip_right) <= 16:
        return []
    if mate.mismatches > maximum_edits:
        return []
    windows, pieces = _rescue_seed_windows(index, sequence)
    if not pieces:
        return []
    strand = hit.reverse != bool(side)
    bins = windows.get((hit.contig, strand), {})
    window = bins.get(hit.start >> _WINDOW_BITS)
    if window is None or window != bins.get(mate.start >> _WINDOW_BITS):
        return []
    offset = len(sequence[1 - side]) + 1 if hit.reverse else 0
    mate_offset = len(sequence[side]) + 1 if mate.reverse else 0
    retained = pieces.get(window, ())
    if not any(arm != side and splice is None and pos - (query - mate_offset) == mate.start
               and width >= 14 and anchor for query, pos, width, arm, splice, anchor in retained):
        return []
    seeds = tuple((query - offset, pos, width) for query, pos, width, arm, splice, _ in retained
                  if arm == side and splice is None)
    anchors = {(hit.contig, hit.reverse): seeds}
    options = index.anchored_insertion_placements(sequence[side], anchors, mate, maximum_gap,
                                                  maximum_edits - mate.mismatches, minimum_seed=6)
    extensions = []
    for candidate in options:
        if candidate.clip_left or candidate.clip_right:
            continue
        first_match, _, last_match = candidate.cigar
        if hit.clip_left:
            if candidate.end != hit.end or first_match[1] >= 14:
                continue
        elif candidate.start != hit.start or last_match[1] >= 14:
            continue
        extensions.append(candidate)
    a, b = ((mate,), extensions) if side else (extensions, (mate,))
    choices = sorted(paired_candidates(a, b, max_mismatches=maximum_edits), reverse=True,
                     key=lambda candidate: candidate[0])
    if not choices or choices[0][0] <= pair[0]:
        return []
    if len(choices) > 1 and choices[0][0] <= choices[1][0]:
        return []
    winner = choices[0][2 + side]
    _, (_, insertion), _ = winner.cigar
    leading = tuple(seed for seed in seeds if seed[1] - seed[0] == winner.start)
    trailing = tuple(seed for seed in seeds if seed[1] - seed[0] == winner.start - insertion)
    if len(leading) == len(trailing) == 1:
        return choices[:1]

    # Nonoverlapping seeds on one diagonal can produce distinct equal-score
    # cuts in the same window. Keep the window's original seed traversal order.
    retained = {}
    for before, after in product(leading, trailing):
        anchors[hit.contig, hit.reverse] = before, after
        extensions = index.anchored_insertion_placements(
            sequence[side], anchors, mate, insertion, maximum_edits - mate.mismatches, minimum_seed=6)
        for candidate in extensions:
            if candidate.clip_left or candidate.clip_right or candidate.end != winner.end:
                continue
            if candidate.start != winner.start or candidate.cigar[1] != (1, insertion):
                continue
            a, b = ((mate,), (candidate,)) if side else ((candidate,), (mate,))
            for replacement in paired_candidates(a, b, max_mismatches=maximum_edits):
                retained.setdefault(candidate, replacement)
    if not retained or winner not in retained:
        return []
    best = max(candidate[0] for candidate in retained.values())
    ranked = sorted((candidate for candidate in retained.values() if candidate[0] >= best - 1),
                    key=lambda candidate: (-candidate[0], candidate[1]))
    if len(ranked) > 10 or (len(ranked) > 1 and not multimapping):
        return []
    return ranked


def _prefer_unique_inserted_pair(index, sequence, pair, maximum_gap, maximum_edits):
    """Compare a clipped pair with a short-gap extension that keeps its mapped anchor."""
    current_score, _, *hits = pair
    clipping = tuple((hit.clip_left, hit.clip_right) for hit in hits)
    if any(len(hit.blocks) != 1 or hit.gap_cost for hit in hits):
        return pair
    clipped = [side for side, (left, right) in enumerate(clipping) if max(left, right) >= 14 and not min(left, right)]
    if len(clipped) != 1:
        return pair
    side = clipped[0]
    if any(clipping[1 - side]):
        return pair
    hit, mate = hits[side], hits[1 - side]
    remaining_edits = maximum_edits - mate.mismatches
    if remaining_edits <= 0:
        return pair
    anchors = index.indel_anchors(sequence)[side]
    read = sequence[side]
    options = index.anchored_insertion_placements(read, anchors, mate, maximum_gap, remaining_edits)
    extensions = {item for item in options
                  if not (item.clip_left or item.clip_right)
                  and (item.end == hit.end if hit.clip_left else item.start == hit.start)}
    first, second = ((mate,), extensions) if side else (extensions, (mate,))
    choices = sorted(paired_candidates(first, second, max_mismatches=maximum_edits),
                     key=lambda item: (-item[0], item[1]))
    if not choices or choices[0][0] <= current_score + 1:
        return pair
    if len(choices) > 1 and choices[0][0] - choices[1][0] <= 1:
        return pair
    best = choices[0]
    winner = best[2 + side]
    supporting = anchors.get((winner.contig, winner.reverse), ())
    if _has_unique_insertion_seed_split(index, read, winner, supporting):
        return best
    revised = _retained_equivalent_insertion(index, sequence, side, best, supporting, maximum_gap)
    if revised is None:
        return pair
    ends = (best[2], revised) if side else (revised, best[3])
    return (*best[:2], *ends)


def _has_competing_terminal_clip(query, subject, clip_limit):
    """Return whether shortening either aligned end preserves its score."""
    width = min(clip_limit, len(query) - 1)
    if width <= 0:
        return False
    for bases, target in ((query[:width], subject[:width]),
                          (query[-width:][::-1], subject[-width:][::-1])):
        scores = [(1 if a == b else -1) if a < 4 and b < 4 else 0
                  for a, b in zip(bases, target, strict=True)]
        if _best_end_clip(scores, width, prefer_short_extension=True):
            return True
    return False


def _unambiguous_deletion_extension(index, read, hit, clip_limit):
    """Check the full read for equally scoring gap placements or terminal clips."""
    (_, cut), (_, gap), (_, _) = hit.cigar
    if hit.reverse:
        read = read.translate(_REVERSE_BASES)[::-1]
    query = read.translate(_ENCODE)
    origin = index.chromosome_offsets[hit.contig]
    subject = index.genome[origin + hit.start:origin + hit.end]
    aligned = subject[:cut] + subject[cut + gap:]
    if _has_competing_terminal_clip(query, aligned, clip_limit):
        return False
    edits = hit.mismatches
    for split in range(1, len(query)):
        if split == cut:
            continue
        alternative = subject[:split] + subject[split + gap:]
        alt_edits = _bounded_mismatches(query, alternative, edits)
        if alt_edits < edits or (alt_edits == edits and (split < cut or alternative != aligned)):
            return False
    return True


def _prefer_retained_shared_deletion(index, reads, pair, side, maximum_gap, maximum_edits):
    """Compare a clipped mate with a retained path through the pair's short deletion."""
    hit, mate = pair[2 + side], pair[3 - side]
    if hit.gap_cost or tuple(op for op, _ in mate.cigar) != (0, 2, 0):
        return pair
    left, gap, right = (length for _, length in mate.cigar)
    deletion_start = mate.start + left
    deletion_end = deletion_start + gap
    if gap > maximum_gap or hit.start >= deletion_end or hit.end <= deletion_start:
        return pair

    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return pair
    mate_side = 1 - side
    bins = windows.get((mate.contig, mate.reverse != bool(mate_side)), {})
    rank = bins.get(mate.start >> _WINDOW_BITS)
    seeds = tuple(seed for seed in retained.get(rank, ()) if seed[4] is None)
    mate_offset = len(reads[side]) + 1 if mate.reverse else 0
    if not (_retained_seed_overlaps_block(seeds, mate_side, mate_offset, mate.start, deletion_start)
            and _retained_seed_overlaps_block(seeds, mate_side, mate_offset + left, deletion_end, deletion_end + right)):
        return pair
    offset = len(reads[mate_side]) + 1 if hit.reverse else 0
    anchors = {(mate.contig, hit.reverse): [(query - offset, position, width)
               for query, position, width, arm, _, _ in seeds if arm == side]}
    # Other pieces already anchored the window. A retained repetitive piece
    # can start the deletion arm below the independent seed minimum.
    recovered = index.anchored_deletion_placements(
        reads[side], anchors, mate, gap, maximum_edits - mate.mismatches,
        minimum_seed=1, require_equivalent_splits=True)
    recovered = [item for item in recovered
                 if item.start + item.cigar[0][1] == deletion_start and item.cigar[1][1] == gap
                 and (item.end == hit.end if hit.clip_left else item.start == hit.start)]
    first, second = ((mate,), recovered) if side else (recovered, (mate,))
    choices = [
        (score - _neutral_reference_bases(index, reads[0], a) - _neutral_reference_bases(index, reads[1], b), span, a, b)
        for score, span, a, b in paired_candidates(first, second, max_mismatches=maximum_edits, index=index)
    ]
    choices.sort(key=lambda item: (-item[0], item[1]))
    if not choices or choices[0][0] <= pair[0] + 1 or (len(choices) > 1 and choices[0][0] <= choices[1][0] + 1):
        return pair
    return choices[0]


def _competing_exact_expression_deletion(index, reads, pair, maximum_gap, maximum_edits):
    """Verify a short retained deletion before discarding it in favor of a linear pair."""
    score, span, *hits = pair
    if any(hit.cigar != ((0, len(read)),) for hit, read in zip(hits, reads, strict=True)):
        return ()
    mismatched = [side for side, hit in enumerate(hits) if hit.mismatches]
    if len(mismatched) != 1:
        return ()
    side, = mismatched
    hit, mate = hits[side], hits[1 - side]
    # A same-start deletion cannot shrink the pair's span. Its best score
    # replaces the mismatches with a deletion open plus per-base penalty.
    upper = len(reads[0]) + len(reads[1]) + _genomic_span_penalty(span)
    if upper - (2 + 2) <= score + 1:
        return ()

    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return ()
    bins = windows.get((hit.contig, hit.reverse != bool(side)), {})
    rank = bins.get(hit.start >> _WINDOW_BITS)
    if rank is None or rank != bins.get(mate.start >> _WINDOW_BITS):
        return ()
    offset = len(reads[1 - side]) + 1 if hit.reverse else 0
    prefix = []
    shifted = defaultdict(list)
    for query, position, width, arm, junction, anchor in retained[rank]:
        if arm != side or junction is not None:
            continue
        query -= offset
        deletion = position - query - hit.start
        if anchor and not deletion:
            prefix.append(query)
        if 0 < deletion <= maximum_gap and upper - (2 + 2 * deletion) > score + 1:
            shifted[deletion].append(query + width)
    if not prefix or not shifted:
        return ()

    query = (reads[side].translate(_REVERSE_BASES)[::-1] if hit.reverse else reads[side]).translate(_ENCODE)
    origin = index.chromosome_offsets[hit.contig]
    choices = set()
    for deletion, suffixes in shifted.items():
        end = hit.end + deletion
        if end > index.lengths[hit.contig]:
            continue
        target = index.genome[origin + hit.start:origin + end]
        if _SPACER in target or (cigar := _one_gap(query, target)) is None:
            continue
        cut = cigar[0][1]
        # Repeat-equivalent cuts can be left of the leading seed's end.
        # A retained exact piece must still support each side of the cut.
        if min(prefix) >= cut or max(suffixes) <= cut:
            continue
        candidate = replace(hit, blocks=((hit.start, end),), mismatches=0,
                            gap_cost=2 + 3 * deletion, gap_cigar=cigar)
        left, right = ((mate,), (candidate,)) if side else ((candidate,), (mate,))
        for choice in paired_candidates(left, right, max_mismatches=maximum_edits, index=index):
            if choice[0] > score + 1:
                choices.add(candidate)
    return (side, choices) if choices else ()


def _prefer_supported_deleted_pair(index, sequence, pair, max_gap, max_edits, clip_limit):
    """Resolve a clipped pair only when its short deletion wins at pair score."""
    score, _, first, second = pair
    hits = first, second
    if any(len(hit.blocks) != 1 for hit in hits):
        return pair
    clipped = [side for side, hit in enumerate(hits) if hit.clip_left or hit.clip_right]
    if len(clipped) != 1:
        return pair
    side, = clipped
    hit, mate = hits[side], hits[1 - side]
    if hit.clip_left and hit.clip_right:
        return pair
    if mate.gap_cost or hit.gap_cost:
        return _prefer_retained_shared_deletion(index, sequence, pair, side, max_gap, max_edits)
    if max(hit.clip_left, hit.clip_right) < 14:
        return pair
    anchors = index.indel_anchors(sequence)
    query = sequence[side]

    def deletions(other):
        return index.anchored_deletion_placements(query, anchors[side], other, max_gap, max_edits - other.mismatches,
                                                   require_equivalent_splits=True)

    def pairing(extensions, other):
        left, right = ((other,), extensions) if side else (extensions, (other,))
        return paired_candidates(left, right, max_mismatches=max_edits)

    options = {placement for placement in deletions(mate)
               if (placement.end == hit.end if hit.clip_left else placement.start == hit.start)}
    choices = sorted(pairing(options, mate), key=lambda option: (-option[0], option[1]))
    if not choices or choices[0][0] <= score + 1:
        return pair
    selected = choices[0]
    if len(choices) > 1 and selected[0] - choices[1][0] <= 1:
        return pair
    if not _unambiguous_deletion_extension(index, query, selected[2 + side], clip_limit):
        return pair
    mate_read = sequence[1 - side]
    if mate.reverse:
        mate_read = mate_read.translate(_REVERSE_BASES)[::-1]
    origin = index.chromosome_offsets[mate.contig]
    subject = index.genome[origin + mate.start:origin + mate.end]
    if _has_competing_terminal_clip(mate_read.translate(_ENCODE), subject, clip_limit):
        return pair

    # The observed mate may have fewer mismatches than another placement of
    # that read, even when the other complete pair ties at the best score.
    mates = index.substitution_placements(sequence[1 - side], max_edits, clip_ends=0)
    for alternate in mates:
        if alternate == mate or len(alternate.blocks) != 1:
            continue
        if any(row[0] >= selected[0] - 1 for row in pairing(deletions(alternate), alternate)):
            return pair
    # The newly anchored deletion also makes it possible to extend the other
    # end. Check that the currently selected mate still wins against clipped
    # or gapped placements under the same total mismatch budget.
    deletion = selected[2 + side]
    opposite_read = sequence[1 - side]
    remaining = max_edits - deletion.mismatches
    alternate_anchors = anchors[1 - side]
    mate_alternatives = _expression_end_lookup(index, sequence, remaining, 3)(opposite_read)
    mate_alternatives.update(index.substitution_placements(opposite_read, remaining, clip_ends=3))
    mate_alternatives.update(index.anchored_deletion_placements(opposite_read, alternate_anchors, deletion,
                                                             max_gap, remaining))
    mate_alternatives.update(index.anchored_insertion_placements(opposite_read, alternate_anchors, deletion,
                                                               max_gap, remaining))
    for alternate in mate_alternatives:
        if alternate.cigar == mate.cigar and alternate.blocks == mate.blocks and alternate.contig == mate.contig:
            continue
        if any(row[0] >= selected[0] - 1 for row in pairing((deletion,), alternate)):
            return pair
    return selected


def _stitch_splice_and_deletion(index, query, contig, reverse, diagonals, maximum):
    """Score a full-length three-seed chain on the original window diagonals."""
    (first, a0, a1), (middle, b0, b1), (last, c0, c1) = diagonals
    length = len(query)
    if a0 or c1 != length or not (a0 < b0 < c0 and a1 < b1 < c1):
        return None
    gaps = middle - first, last - middle
    if min(gaps) <= 0 or not min(gaps) < _INTRON_MIN <= max(gaps) <= _MAX_WINDOW_GAP:
        return None
    if first < 0 or last + length > index.lengths[contig]:
        return None
    splice_first = gaps[0] >= _INTRON_MIN
    origin = index.chromosome_offsets[contig]
    prefixes = []
    for diagonal in (first, middle, last):
        target = index.genome[origin + diagonal:origin + diagonal + length]
        if any(base > 3 for base in target):
            return None
        prefix = [0]
        for base, ref in zip(query, target, strict=True):
            prefix.append(prefix[-1] + (base != ref))
        prefixes.append(prefix)
    left, center, right = prefixes

    @cache
    def junction_bonus(cut):
        start = (first if splice_first else middle) + cut
        stop = (middle if splice_first else last) + cut
        if index.known_splice(contig, start, stop):
            return 2
        donor, acceptor = origin + start, origin + stop
        motif = _MOTIF.get((index.genome[donor:donor + 2], index.genome[acceptor - 2:acceptor]))
        return _NOVEL_SCORING[motif - 1] if motif else -8

    # The contribution of the first cut is independent of the second one.
    # Keep the highest-scoring prefix and the leftmost cut among ties.
    prefix_best = best = None
    for second_cut in range(2, length):
        cut = second_cut - 1
        if cut < b1:
            bonus = junction_bonus(cut) if splice_first else 0
            candidate = 2 * (left[cut] - center[cut]) - bonus, cut
            if prefix_best is None or candidate < prefix_best:
                prefix_best = candidate
        if prefix_best is None or second_cut <= b0:
            continue
        first_cut = prefix_best[1]
        edits = left[first_cut] + center[second_cut] - center[first_cut] + right[-1] - right[second_cut]
        bonus = junction_bonus(first_cut if splice_first else second_cut)
        candidate = 2 * edits - bonus, first_cut, second_cut, edits, bonus
        if edits <= maximum and (best is None or candidate < best):
            best = candidate
    if best is None:
        return None
    _, cut1, cut2, edits, bonus = best
    splice, deletion = max(gaps), min(gaps)
    split = cut1 if splice_first else cut2
    donor = (first if splice_first else middle) + split
    blocks = ((first, donor), (donor + splice, last + length))
    cigar = ((0, cut1), (3 if splice_first else 2, gaps[0]), (0, cut2 - cut1),
             (2 if splice_first else 3, gaps[1]), (0, length - cut2))
    hit = StarPlacement(contig, blocks, reverse, junction_score=bonus, mismatches=edits,
                        gap_cost=2 + 3 * deletion, gap_cigar=cigar)
    return hit if index.valid_splice_overhangs(hit) else None


def _rescue_compound_window_mate(index, reads, row, placements, maximum):
    cigar = tuple(row.cigartuples or ())
    if len(cigar) != 3 or tuple(op for op, width in cigar) not in ((0, 1, 0), (0, 2, 0)):
        return [], 0
    mate_side = int(row.is_read2)
    mates = [hit for hit in placements[mate_side] if hit.contig == row.reference_id
             and hit.start == row.reference_start and hit.cigar == cigar and hit.reverse == row.is_reverse]
    if len(mates) != 1:
        return [], 0
    mate = mates[0]
    side = 1 - mate_side
    reverse = not mate.reverse
    read = reads[side]
    if read.translate(None, _BASES):
        return [], 0
    query = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(_ENCODE)
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return [], 0
    orientation = mate.reverse if mate_side == 0 else not mate.reverse
    regions = windows.get((mate.contig, orientation), {})
    candidates = set()
    for window in set(regions.values()):
        spans = {}
        for offset, position, width, arm, junction, anchor in retained.get(window, ()):
            if arm != side or junction is not None:
                continue
            offset -= len(reads[mate_side]) + 1 if reverse else 0
            if not 0 <= offset < offset + width <= len(read):
                continue
            diagonal = position - offset
            start, stop = spans.get(diagonal, (offset, offset + width))
            spans[diagonal] = min(start, offset), max(stop, offset + width)
        if len(spans) != 3:
            continue
        diagonals = sorted((key, *span) for key, span in spans.items())
        hit = _stitch_splice_and_deletion(index, query, mate.contig, reverse, diagonals,
                                         maximum - mate.mismatches)
        if hit is not None:
            candidates.add(hit)
    one, two = ((mate,), candidates) if mate_side == 0 else (candidates, (mate,))
    return _filter_expression_rescue(index, reads, one, two, 0, 1, maximum)


def _stitch_novel_window_pair(index, read, mate, first, second, max_mismatches, *, short_clip=0):
    """Stitch ordinary seeds at a canonical junction and extend the outer ends."""
    return _stitch_novel_window_seeds(index, read, mate.contig, not mate.reverse, first, second,
                                      max_mismatches, short_clip, _MAX_WINDOW_GAP)


def _stitch_novel_window_seeds(index, read, contig, reverse, first, second, max_mismatches, short_clip, max_intron, *, noncanonical=False):
    if read.translate(None, _BASES):
        return ()
    query = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(_ENCODE)
    left_start, left_position, left_size = first
    right_start, right_position, right_size = second
    left_diag, right_diag = left_position - left_start, right_position - right_start
    intron = right_diag - left_diag
    left_end, right_end = left_start + left_size, right_start + right_size
    if not _INTRON_MIN <= intron <= max_intron or right_end <= left_end:
        return ()
    origin = index.chromosome_offsets[contig]
    stop = index.lengths[contig]
    left = origin + left_diag
    right = origin + right_diag
    # Follow the donor while its shift into the acceptor costs at most one
    # extra mismatch, as in the original canonical-junction search.
    begin = left_end
    lost = 0
    while begin > left_start + _NOVEL_OVERHANG_MIN and right + begin > origin:
        before = begin - 1
        lost += query[before] != index.genome[right + before]
        if lost > 1:
            break
        begin = before
    begin = max(begin, left_start + 14)
    end = right_end - 14
    left_ext, left_edits = _extend_seed_end(
        query[:left_start][::-1], index.genome[max(origin, left):left + left_start][::-1], max_mismatches)
    right_ext, right_edits = _extend_seed_end(
        query[right_end:], index.genome[right + right_end:min(origin + stop, right + len(query))],
        max_mismatches - left_edits)
    clip_left = left_start - left_ext
    clip_right = len(query) - right_end - right_ext
    if min(clip_left, clip_right) > short_clip or len(query) - clip_left - clip_right < int(0.66 * len(query)):
        return ()
    if index._donor_graph is None:
        index._donor_graph = sorted(index.junctions)
    remaining = max_mismatches - left_edits - right_edits
    candidates = []
    for split in range(begin, end + 1):
        donor, acceptor = left + split, right + split
        motif = _MOTIF.get((index.genome[donor:donor + 2], index.genome[acceptor - 2:acceptor]))
        if motif not in (1, 2) and not noncanonical:
            continue
        bonus = _NOVEL_SCORING[motif - 1] if motif is not None else -8
        where = bisect_left(index._donor_graph, (donor, acceptor))
        if where < len(index._donor_graph) and index._donor_graph[where] == (donor, acceptor):
            continue
        edits = (_bounded_mismatches(query[left_start:split], index.genome[left + left_start:donor], remaining)
                 + _bounded_mismatches(query[split:right_end], index.genome[acceptor:right + right_end], remaining))
        if edits <= remaining:
            candidates.append((2 * edits - bonus, edits, split, bonus))
    if not candidates:
        return ()
    _, edits, split, bonus = min(candidates)
    blocks = ((left_diag + clip_left, left_diag + split), (right_diag + split, right_diag + len(query) - clip_right))
    return (StarPlacement(contig, blocks, reverse, junction_score=bonus,
                          mismatches=edits + left_edits + right_edits, clip_left=clip_left, clip_right=clip_right),)



def _window_has_another_splice(hit, mate, seeds):
    """Do not soft-clip a directly adjacent retained exon in the same window."""
    if hit.clip_left:
        return any(q + size == hit.clip_left and _INTRON_MIN <= hit.start - g - size <= _MAX_WINDOW_GAP
                   and (not hit.reverse or g >= mate.start) for q, g, size in seeds)
    query_end = hit.clip_left + sum(stop - start for start, stop in hit.blocks)
    return any(q == query_end and _INTRON_MIN <= g - hit.end <= _MAX_WINDOW_GAP
               and (hit.reverse or g + size <= mate.end) for q, g, size in seeds)


def _rescue_expression_novel_window(index, sequence, placements, ambiguity, multimapping, maximum):
    """Map a clipped mate across an unannotated canonical splice in a retained seed window."""
    mates = [
        tuple(hit for hit in hits if len(hit.blocks) == 1 and not (hit.clip_left or hit.clip_right or hit.gap_cost))
        for hits in placements
    ]
    if not any(0 < len(hits) <= 10 for hits in mates):
        return [], 0
    windows, pieces = _rescue_seed_windows(index, sequence)
    if pieces is None:
        return [], 0
    candidates = [set(), set()]
    withheld = [set(), set()]
    for side, read in enumerate(sequence):
        if not 0 < len(mates[1 - side]) <= 10:
            continue
        for mate in mates[1 - side]:
            if mate.mismatches > maximum:
                continue
            bins = windows.get((mate.contig, mate.reverse == bool(side)), {})
            rank = bins.get(mate.start >> _WINDOW_BITS)
            offset = len(sequence[1 - side]) + 1 if not mate.reverse else 0
            seeds = [(q - offset, g, width) for q, g, width, which, junction, retained in pieces.get(rank, ())
                     if which == side and junction is None and retained and width >= 14]
            for first, second in combinations(seeds, 2):
                hits = _stitch_novel_window_pair(index, read, mate, first, second, maximum - mate.mismatches)
                for hit in hits:
                    if not paired_candidates((hit,), (mate,), max_mismatches=maximum, index=index):
                        continue
                    if _window_has_another_splice(hit, mate, seeds):
                        withheld[side].add(hit)
                        continue
                    candidates[side].add(hit)
                    candidates[1 - side].add(mate)
    first, second = (hits - deferred for hits, deferred in zip(candidates, withheld, strict=True))
    selected, primary = _filter_local_seed_rescue(index, sequence, first, second, ambiguity, multimapping, maximum)
    if any(len(hit.blocks) > 1 and not (hit.clip_left or hit.clip_right) for _, _, a, b in selected for hit in (a, b)):
        return [], 0
    return selected, primary

def _complete_novel_window_pairs(index, sequence, side, source, mate, maximum, *, projected_acceptor=False):
    """Construct canonical pairs from retained seeds at a clipped end."""
    windows, pieces = _rescue_seed_windows(index, sequence)
    if pieces is None:
        return []
    bins = windows.get((mate.contig, mate.reverse == bool(side)), {})
    rank = bins.get(mate.start >> _WINDOW_BITS)
    if rank is None:
        return []
    seeds = [[], []]
    acceptors = set()
    for query, pos, width, which, junction, retained in pieces.get(rank, ()):
        acceptor_half = projected_acceptor and which == side and junction is not None and pos == junction[1]
        if (junction is None or acceptor_half) and retained and width >= 14:
            reverse = source.reverse if which == side else mate.reverse
            offset = query - (len(sequence[1 - which]) + 1 if reverse else 0)
            if 0 <= offset < offset + width <= len(sequence[which]):
                seed = offset, pos, width
                seeds[which].append(seed)
                if acceptor_half:
                    acceptors.add(seed)
    if projected_acceptor and not acceptors:
        return []
    read = sequence[1 - side]
    query = (read.translate(_REVERSE_BASES)[::-1] if mate.reverse else read).translate(_ENCODE_UNKNOWN)
    origin = index.chromosome_offsets[mate.contig]
    length = index.lengths[mate.contig]
    starts = {pos - offset for offset, pos, _ in seeds[1 - side]}
    complete = []
    for start in starts:
        end = start + len(query)
        if start < 0 or end > length:
            continue
        mismatches = _bounded_mismatches(query, index.genome[origin + start:origin + end], maximum)
        if mismatches <= maximum:
            complete.append(StarPlacement(mate.contig, ((start, end),), mate.reverse, mismatches=mismatches))
    hits = {}
    for a, b in combinations(seeds[side], 2):
        if projected_acceptor and (a in acceptors or b not in acceptors):
            continue
        for hit in _stitch_novel_window_pair(index, sequence[side], mate, a, b, maximum):
            if projected_acceptor:
                if hit.clip_left != source.clip_left or hit.clip_right or hit.start != source.start:
                    continue
                if hit.blocks[-1][0] != b[1]:
                    continue
            else:
                if hit.clip_left or hit.clip_right:
                    continue
                if source.clip_left:
                    if hit.end != source.end or hit.blocks[-1][0] < source.start:
                        continue
                elif hit.start != source.start or hit.blocks[0][1] > source.end:
                    continue
            for score, span, placed, other in paired_candidates((hit,), complete, max_mismatches=maximum,
                                                                index=index):
                first, second = (other, placed) if side else (placed, other)
                hits[first, second] = score, span, first, second
    if not hits:
        return []
    best = max(score for score, _, _, _ in hits.values())
    return sorted((pair for pair in hits.values() if pair[0] >= best - 1), key=lambda pair: (-pair[0], pair[1]))


def _expression_novel_multimap_excess(index, sequence, pair, maximum, short_clip):
    score, _, left, right = pair
    if any(len(h.blocks) != 1 or h.gap_cost for h in (left, right)):
        return False
    clips = (left.clip_left + left.clip_right, right.clip_left + right.clip_right)
    if not (min(clips) == 0 and 0 < max(clips) <= short_clip):
        return False
    side = int(bool(clips[1]))
    source, mate = (right, left) if side else (left, right)
    candidates = _complete_novel_window_pairs(index, sequence, side, source, mate, maximum)
    return len(candidates) > 10 and candidates[0][0] - score > 1


def _rescue_expression_repeated_novel(index, sequence, ordered, maximum, short_clip):
    """Emit the complete same-window alternatives of a repeated terminal splice."""
    if not ordered or not all(ordered[0][3]):
        return [], 0
    score, _, _, raw = ordered[0]
    clips = tuple(h.clip_left + h.clip_right for h in raw)
    if min(clips) or max(clips) <= short_clip:
        return [], 0
    side = int(bool(clips[1]))
    source, mate = raw[side], raw[1 - side]
    candidates = _complete_novel_window_pairs(index, sequence, side, source, mate, maximum)
    if not 2 <= len(candidates) <= 10 or candidates[0][0] - score <= 1:
        return [], 0
    mature = {pair[2 + side] for pair in candidates}
    partners = {pair[3 - side] for pair in candidates}
    if len(mature) < 2 or len(partners) < 2 or len(mature) * len(partners) != len(candidates):
        return [], 0
    if candidates[0][0] != candidates[-1][0]:
        return [], 0
    return candidates, 0


def _rescue_expression_clipped_linear_window(index, sequence, ordered, maximum, *,
                                             both_clipped=False, late_clip=None):
    """Recover a unique linear window that exhausted the shared extension budget."""
    if not ordered:
        return [], 0
    score, span, rank, hits = ordered[0]
    if any(h is None or len(h.blocks) != 1 or h.gap_cost for h in hits):
        return [], 0
    clipped = tuple(bool(h.clip_left or h.clip_right) for h in hits)
    mixed_clipping = clipped[0] != clipped[1]
    if late_clip is not None:
        if not any(max(h.clip_left, h.clip_right) > late_clip for h in hits):
            return [], 0
        # STAR's ConcordantPair filter checks protrusion after extension.
        forward, reverse = sorted(hits, key=lambda hit: hit.reverse)
        if forward.end > reverse.start and (forward.start > reverse.start + forward.clip_left
                                            or forward.end > reverse.end + reverse.clip_right):
            return [], 0
    elif both_clipped:
        if not all(clipped):
            return [], 0
    elif mixed_clipping:
        if any(h.mismatches for h in hits):
            return [], 0
    elif not clipped[0] and any(not h.mismatches for h in hits):
        # A full-length budget-limited pair must use the budget on both mates.
        return [], 0
    minimum = int(0.66 * sum(map(len, sequence)))
    edits = sum(h.mismatches for h in hits)
    matches = sum(h.end - h.start for h in hits) - edits
    too_many_edits = (edits > maximum if both_clipped or late_clip is not None
                      else not mixed_clipping and edits != maximum)
    if too_many_edits or min(score, matches) < minimum:
        return [], 0

    ranked = _legacy_window_transcripts(index, sequence, maximum, include_secondary=True)
    if not ranked or ranked[0] != ordered[0] or (len(ranked) > 1 and score - ranked[1][0] <= 1):
        return [], 0
    _, retained = _rescue_seed_windows(index, sequence)
    if retained is None:
        return [], 0
    for side, hit in enumerate(hits):
        offset = len(sequence[1 - side]) + 1 if hit.reverse else 0
        diagonal = hit.start - hit.clip_left
        indexed = defaultdict(set)
        for query, start, size, mate, junction, anchor in retained.get(rank, ()):
            if mate != side:
                continue
            seed_diagonal = start - query + offset
            if late_clip is not None and (junction is not None or seed_diagonal != diagonal):
                # A retained piece can support a splice in the clipped query.
                first = query - offset
                stop = first + size
                aligned_stop = len(sequence[side]) - hit.clip_right
                before = min(stop, hit.clip_left) - first
                afterward = stop - max(first, aligned_stop)
                if (junction is not None and max(before, afterward) >= _NOVEL_OVERHANG_MIN
                        or seed_diagonal < diagonal and before >= _NOVEL_OVERHANG_MIN
                        or seed_diagonal > diagonal and afterward >= _NOVEL_OVERHANG_MIN):
                    return [], 0
            if not anchor:
                continue
            if junction is not None and size >= _ANNOTATED_OVERHANG_MIN:
                indexed[junction].add(start >= junction[1])
            if junction is None and size >= 14 and 0 < abs(start - query + offset - diagonal) < _INTRON_MIN:
                return [], 0
        if any(len(parts) == 2 for parts in indexed.values()):
            return [], 0
    left, right = hits
    return [(score, span, left, right)], 0


def _rescue_expression_single_clipped_window(index, sequence, ordered, maximum):
    """Pair clipped mates when only one retained locus has support from both."""
    if not ordered or not all(ordered[0][3]):
        return [], 0
    _, _, window, hits = ordered[0]
    if any(not (hit.clip_left or hit.clip_right) for hit in hits) or all(hit.mismatches for hit in hits):
        return [], 0
    if hits[0].start == hits[1].start:
        return [], 0
    forward, reverse = sorted(hits, key=lambda hit: hit.reverse)
    if forward.end > reverse.start and (forward.start > reverse.start + forward.clip_left
                                        or forward.end > reverse.end + reverse.clip_right):
        return [], 0
    pairs, primary = _rescue_expression_clipped_linear_window(index, sequence, ordered, maximum, both_clipped=True)
    if not pairs:
        return [], 0
    _, retained = _rescue_seed_windows(index, sequence)
    for rank, pieces in retained.items():
        tracks = tuple({(junction, position - query) for query, position, width, arm, junction, anchor in pieces
                        if arm == side and anchor and width >= 14} for side in (0, 1))
        if all(tracks) and (rank != window or any(len(track) != 1 or next(iter(track))[0] is not None
                                                for track in tracks)):
            return [], 0
    pieces = retained[window]
    for side, hit in enumerate(hits):
        offset = len(sequence[1 - side]) + 1 if hit.reverse else 0
        if not any(arm == side and anchor and junction is None and width >= 14
                   and position - query + offset == hit.start - hit.clip_left
                   for query, position, width, arm, junction, anchor in pieces):
            return [], 0
    return pairs, primary


def _rescue_expression_repeated_linear_window(index, sequence, ordered, maximum):
    """Keep equivalent linear placements when they share one retained repeat window."""
    if not ordered:
        return [], 0
    score, span, rank, hits = ordered[0]
    if any(h is None or len(h.blocks) != 1 or h.gap_cost or not (h.clip_left or h.clip_right) for h in hits):
        return [], 0
    minimum = int(0.66 * sum(map(len, sequence)))
    if min(score, sum(h.end - h.start - h.mismatches for h in hits)) < minimum:
        return [], 0
    old_left, old_right = hits
    if old_left.start == old_right.start:
        return [], 0
    ranked = _legacy_window_transcripts(index, sequence, maximum, include_secondary=True)
    if not ranked or ranked[0] != ordered[0]:
        return [], 0
    near = [row for row in ranked if row[0] >= score - 1]
    if not 2 <= len(near) <= 10:
        return [], 0
    _, retained = _rescue_seed_windows(index, sequence)
    if retained is None or any(junction is not None for _, _, _, _, junction, _ in retained.get(rank, ())):
        return [], 0
    for item_score, item_span, item_rank, (left, right) in near:
        if (item_score, item_span, item_rank) != (score, span, rank) or not left or not right:
            return [], 0
        if left.start - right.start != old_left.start - old_right.start:
            return [], 0
        for current, original in zip((left, right), hits, strict=True):
            if (current.contig, current.reverse, current.cigar, current.mismatches) != (
                    original.contig, original.reverse, original.cigar, original.mismatches):
                return [], 0
    return [(matched, width, left, right) for matched, width, _, (left, right) in near], 0


def _rescue_expression_clipped_novel_mates(index, sequence, ordered, multimapping, maximum, short_clip):
    """Stitch one canonical junction in the retained window when both ordinary mates are clipped."""
    if not ordered or not all(ordered[0][3]):
        return [], 0
    score, _, rank, raw = ordered[0]
    if any(h.clip_left + h.clip_right <= short_clip for h in raw):
        return [], 0
    if len(ordered) > 1 and score - ordered[1][0] <= 1:
        return [], 0
    _, pieces = _rescue_seed_windows(index, sequence)
    candidates = [set(), set()]
    for side, source in enumerate(raw):
        mate = raw[1 - side]
        offset = len(sequence[1 - side]) + 1 if source.reverse else 0
        seeds = [(q - offset, g, width) for q, g, width, which, junction, retained in pieces.get(rank, ())
                 if which == side and junction is None and retained and width >= 14]
        for first, second in combinations(seeds, 2):
            for hit in _stitch_novel_window_pair(
                    index, sequence[side], mate, first, second, maximum - mate.mismatches, short_clip=short_clip):
                if (source.start != hit.start and source.end != hit.end) or _window_has_another_splice(hit, mate, seeds):
                    continue
                candidates[side].add(hit)

    if all(candidates):
        concordant = [(left, right) for left, right in product(*candidates)
                      if left.blocks == right.blocks and not any(
                          h.clip_left or h.clip_right or h.mismatches for h in (left, right))]
        if concordant:
            if len(concordant) != 1:
                return [], 0
            left, right = concordant[0]
            candidates = (left,), (right,)
        else:
            complete = [tuple(h for h in hits if not (h.clip_left or h.clip_right)) for hits in candidates]
            if bool(complete[0]) == bool(complete[1]):
                return [], 0
            side = int(bool(complete[1]))
            candidates = complete
            candidates[1 - side] = (raw[1 - side],)
    elif any(candidates):
        if sequence[0] == sequence[1].translate(_REVERSE_BASES)[::-1]:
            return [], 0
        side = int(bool(candidates[1]))
        candidates[1 - side] = (raw[1 - side],)
    else:
        return [], 0
    selected, primary = _filter_local_seed_rescue(index, sequence, *candidates, 0, multimapping, maximum)
    if len(selected) != 1 or selected[0][0] - score <= 1:
        return [], 0
    return selected, primary


def _linear_mate_under_budget(index, read, raw, seeds, limit):
    """Re-extend seeds on an existing mate diagonal after a junction uses part of the budget."""
    orientation = read.translate(_REVERSE_BASES)[::-1] if raw.reverse else read
    query = orientation.translate(_ENCODE)
    origin = index.chromosome_offsets[raw.contig]
    diagonal = raw.start - raw.clip_left
    start = origin + diagonal
    subject = index.genome[max(origin, start):min(origin + index.lengths[raw.contig], start + len(query))]
    genome_offset = max(0, -diagonal)
    for offset, position, width in seeds:
        if position - offset != diagonal:
            continue
        stop = offset + width
        remaining = limit
        before = query[genome_offset:offset][::-1], subject[:offset - genome_offset][::-1]
        after = query[stop:], subject[stop - genome_offset:]
        if raw.reverse:
            left, left_edits = _extend_seed_end(*before, remaining)
            right, right_edits = _extend_seed_end(*after, remaining - left_edits)
        else:
            right, right_edits = _extend_seed_end(*after, remaining)
            left, left_edits = _extend_seed_end(*before, remaining - right_edits)
        yield replace(raw, blocks=((diagonal + offset - left, diagonal + stop + right),),
                      mismatches=left_edits + right_edits, clip_left=offset - left,
                      clip_right=len(query) - stop - right)


def _rescue_long_spliced_window_pairs(index, reads, maximum, short_clip, *, include_short=False):
    """Compare paired exon chains within the extent of an actual merged STAR window."""
    windows, pieces = _rescue_seed_windows(index, reads)
    if not pieces:
        return [], 0
    candidates = {}
    rivals = None
    floor = 0 if include_short else int(0.66 * sum(map(len, reads)))
    for (contig, strand), bins in windows.items():
        for window in dict.fromkeys(bins.values()):
            retained = pieces.get(window, ())
            if not retained:
                continue
            lo = min(g for _, g, _, _, _, _ in retained)
            hi = max(g + width for _, g, width, _, _, _ in retained)
            if hi - lo <= _MAX_WINDOW_GAP:
                continue
            if rivals is None:
                rivals = _legacy_window_transcripts(index, reads, maximum, spliced_arms=True, include_secondary=True)
            arms = []
            for side, read in enumerate(reads):
                reverse = bool(side) != strand
                offset = len(reads[1 - side]) + 1 if reverse else 0
                seeds = [(q - offset, g, width) for q, g, width, arm, _, _ in retained
                         if arm == side and 0 <= q - offset <= len(read) - width]
                hits = {}
                for a, b in combinations(seeds, 2):
                    if a[0] >= b[0] or a[1] >= b[1]:
                        continue
                    for hit in _stitch_novel_window_seeds(index, read, contig, reverse, a, b,
                                                          maximum, short_clip, hi - lo):
                        if index.valid_splice_overhangs(hit):
                            hits[hit] = None
                for _, _, rank, pair in rivals:
                    if rank == window and pair[side] is not None:
                        hits.setdefault(pair[side], None)
                arms.append(hits)
            for candidate in paired_candidates(*arms, index=index, max_gap=index.lengths[contig],
                                               max_mismatches=maximum):
                score, span, left, right = candidate
                if score >= floor:
                    candidates.setdefault(candidate, window)
    if not candidates:
        return [], 0
    best = max(c[0] for c in candidates)
    if any(score >= best - 1 and (not all(pair) or (score, span, *pair) not in candidates)
           for score, span, rank, pair in rivals):
        return [], 0
    selected = [c for c in candidates if c[0] >= best - 1]
    if not any(c[1] > _MAX_WINDOW_GAP for c in selected) or len(selected) > 10:
        return [], 0
    selected.sort(key=lambda c: (candidates[c], -c[0], c[1]))
    return selected, next(i for i, c in enumerate(selected) if c[0] == best)


def _ordinary_spliced_inner_clips(index, reads, maximum, minimum, short_clip, *, noncanonical=False):
    """Evaluate two novel splice arms with one template-wide mismatch allowance."""
    ranked = _legacy_window_transcripts(index, reads, maximum, spliced_arms=True, include_secondary=True)
    floor = int(0.66 * sum(map(len, reads)))
    if not ranked or ranked[0][0] < floor or not all(ranked[0][3]):
        return None
    score, _, window, raw = ranked[0]
    if not any(max(h.clip_left, h.clip_right) >= minimum for h in raw):
        return None
    _, retained = _rescue_seed_windows(index, reads)
    projected = [[], []]
    for q, g, width, side, junction, _ in retained.get(window, ()):
        if junction is not None:
            continue
        offset = len(reads[1 - side]) + 1 if raw[side].reverse else 0
        if 0 <= q - offset <= len(reads[side]) - width:
            projected[side].append((q - offset, g, width))
    if any(len(seeds) < 2 for seeds in projected):
        return None

    @lru_cache(maxsize=None)
    def splice_arms(side, budget):
        seed = raw[side]
        hits = set()
        for left, right in combinations(projected[side], 2):
            if left[0] >= right[0] or left[1] >= right[1]:
                continue
            for hit in _stitch_novel_window_seeds(index, reads[side], seed.contig, seed.reverse,
                                                  left, right, budget, short_clip, _MAX_WINDOW_GAP, noncanonical=noncanonical):
                if (noncanonical or hit.start == seed.start or hit.end == seed.end) and index.valid_splice_overhangs(hit):
                    hits.add(hit)
        return hits

    # stitchAlignToTranscript extends the genomic left mate toward the
    # bridge first. The right mate uses the remaining mismatch allowance.
    # Here the outside ends are retained seeds, so neither needs a later extension.
    side = int(raw[0].reverse)
    left_starts = {g for q, g, _ in projected[side] if q == 0}
    right_ends = {g + width for q, g, width in projected[1 - side] if q + width == len(reads[1 - side])}
    if not left_starts or not right_ends:
        return None
    candidates = set()
    for first in splice_arms(side, maximum):
        if first.clip_left or first.start not in left_starts:
            continue
        other = [hit for hit in splice_arms(1 - side, maximum - first.mismatches)
                 if not hit.clip_right and hit.end in right_ends]
        arms = (other, (first,)) if side else ((first,), other)
        candidates.update(paired_candidates(*arms, index=index, max_mismatches=maximum))
    if not candidates:
        return None
    best = max(c[0] for c in candidates)
    hits = [c for c in candidates if c[0] >= best - 1]
    if len(hits) != 1 or best <= score + 1:
        return None
    if noncanonical and not any(hit.junction_score == -8 for hit in hits[0][2:]):
        return None
    start, stop = _window_query_extent(hits[0][2:], tuple(map(len, reads)))
    return hits[0] if max(start, sum(map(len, reads)) - stop) < minimum else None


def _rescue_expression_retained_novel_pair(index, sequence, maximum, short_clip, *, multimapping):
    """Pair a terminal canonical splice in the retained window under the shared mismatch budget."""
    ordered = _legacy_window_transcripts(index, sequence, maximum, include_secondary=True)
    if not ordered or not all(ordered[0][3]):
        return [], 0
    raw_score, _, window, raw = ordered[0]
    if len(ordered) > 1 and ordered[1][0] >= raw_score - 1:
        return [], 0
    if not any(max(hit.clip_left, hit.clip_right) > short_clip for hit in raw):
        return [], 0
    _, pieces = _rescue_seed_windows(index, sequence)
    if not pieces:
        return [], 0

    arms = [[], []]
    for query, g, size, side, junction, anchor in pieces.get(window, ()):
        if anchor and junction is None and size >= 14:
            offset = len(sequence[1 - side]) + 1 if raw[side].reverse else 0
            arms[side].append((query - offset, g, size))
    spliced = [set(), set()]
    for side, arm in enumerate(arms):
        source, mate = raw[side], raw[1 - side]
        diagonal = source.start - source.clip_left
        for first, second in combinations(arm, 2):
            if diagonal != first[1] - first[0] and diagonal != second[1] - second[0]:
                continue
            for hit in _stitch_novel_window_pair(index, sequence[side], mate, first, second, maximum,
                                                short_clip=short_clip):
                if hit.start != source.start and hit.end != source.end:
                    continue
                if index.valid_splice_overhangs(hit) and not _window_has_another_splice(hit, mate, arm):
                    spliced[side].add(hit)
    if not any(spliced):
        return [], 0

    options = set()
    for side, hits in enumerate(spliced):
        opposite = 1 - side
        for hit in hits:
            if hit.clip_left or not hit.clip_right:
                continue
            budget = maximum - hit.mismatches
            for mate in _linear_mate_under_budget(index, sequence[opposite], raw[opposite], arms[opposite], budget):
                options.add((hit, mate) if side == 0 else (mate, hit))
    options.update((left, right) for left, right in product(*spliced)
                   if not (left.clip_left or right.clip_left) and (left.clip_right or right.clip_right))

    ranked = []
    minimum = int(0.66 * sum(map(len, sequence)))
    for left, right in options:
        mates = paired_candidates((left,), (right,), max_gap=index.lengths[left.contig],
                                  max_mismatches=maximum, index=index)
        matches = sum(stop - start for hit in (left, right) for start, stop in hit.blocks)
        matches -= left.mismatches + right.mismatches
        for candidate in mates:
            if min(candidate[0], matches) >= minimum:
                ranked.append(candidate)
    ranked.sort(key=lambda candidate: (-candidate[0], candidate[1]))
    if not ranked or ranked[0][0] <= raw_score + 1:
        return [], 0
    near = [candidate for candidate in ranked if candidate[0] >= ranked[0][0] - 1]
    _, _, first, second = near[0]
    if len(near) == 1:
        if len(first.blocks) == len(second.blocks) == 2 and (
                first.blocks[0][1], first.blocks[1][0]) != (second.blocks[0][1], second.blocks[1][0]):
            return [], 0
        return near, 0
    if not multimapping or len(near) != 2 or near[0][0] == near[1][0]:
        return [], 0
    # A mate can preserve its canonical splice with two nearly equal paths
    # on the other read. Publish both only when they share that fixed spliced mate.
    best, alternate = near
    fixed = [side for side in (2, 3) if best[side] == alternate[side] and len(best[side].blocks) == 2]
    if len(fixed) != 1:
        return [], 0
    varying = 5 - fixed[0]
    if sorted((len(best[varying].blocks), len(alternate[varying].blocks))) != [1, 2]:
        return [], 0
    return near, 0


def _annotated_window_anchor_paths(index, query, contig, reverse, pieces, linear):
    """Build same-diagonal exon chains from retained annotated-junction pieces."""
    origin = index.chromosome_offsets[contig]
    left = defaultdict(list)
    right = defaultdict(list)
    placements = set()
    for offset, position, width, junction, anchor in pieces:
        if not anchor:
            continue
        if junction is None:
            if linear is not None and position - offset == linear and width >= 14:
                subject = index.genome[origin + position:origin + position + width]
                if query[offset:offset + width] == subject:
                    placements.add(StarPlacement(contig, ((position, position + width),), reverse,
                                                 clip_left=offset, clip_right=len(query) - offset - width))
            continue
        donor, acceptor = junction
        if position + width == donor:
            left[offset + width, donor, acceptor].append(offset)
        if position == acceptor:
            right[offset, donor, acceptor].append(offset + width)
    junctions = sorted(left.keys() & right.keys())
    precede = defaultdict(list)
    for node in junctions:
        cut, donor, acceptor = node
        precede[donor - cut].append(node)
    visits = 0
    for first in junctions:
        pending = [(first, ((first[1] - first[0] + min(left[first]), first[1]),))]
        while pending:
            visits += 1
            if visits > 1000:
                return set()
            last, upstream = pending.pop()
            cut, _, acceptor = last
            start, stop = min(left[first]), max(right[last])
            blocks = (*upstream, (acceptor, acceptor + stop - cut))
            subject = b"".join(index.genome[origin + lo:origin + hi] for lo, hi in blocks)
            if len(subject) != stop - start or _SPACER in subject:
                continue
            edits = _bounded_mismatches(query[start:stop], subject, len(query))
            if index.valid_splice_overhangs(placement := StarPlacement(
                    contig, blocks, reverse, mismatches=edits, clip_left=start, clip_right=len(query) - stop)):
                placements.add(placement)
            for following in precede[acceptor - cut]:
                if following[0] > cut:
                    pending.append((following, (*upstream, (acceptor, following[1]))))
    return placements


def _extend_annotated_window_pair(index, queries, first, second, remaining, reverse_template):
    """Extend both mate-facing ends, then the two outer ends, under one budget."""
    hits = [first, second]
    left_side = int(reverse_template)
    right_side = 1 - left_side
    origins = [index.chromosome_offsets[hit.contig] for hit in hits]

    def extend(side, leading, lower=0):
        nonlocal remaining
        hit = hits[side]
        read = queries[side]
        origin = origins[side]
        if leading:
            first, stop = hit.blocks[0]
            position = origin + first
            reserve = min(hit.clip_left, max(0, first - lower))
            query = read[hit.clip_left - reserve:hit.clip_left][::-1]
            target = index.genome[position - reserve:position][::-1]
            width, edits = _extend_seed_end(query, target, remaining)
            hits[side] = replace(hit, blocks=((first - width, stop), *hit.blocks[1:]),
                                 clip_left=hit.clip_left - width, mismatches=hit.mismatches + edits)
        else:
            start, end = hit.blocks[-1]
            position = origin + end
            stop = min(index.lengths[hit.contig] + origin, position + hit.clip_right)
            query = read[len(read) - hit.clip_right:]
            width, edits = _extend_seed_end(query, index.genome[position:stop], remaining)
            hits[side] = replace(hit, blocks=(*hit.blocks[:-1], (start, end + width)),
                                 clip_right=hit.clip_right - width, mismatches=hit.mismatches + edits)
        remaining -= edits

    extend(left_side, False)
    extend(right_side, True, max(0, hits[left_side].start - hits[left_side].clip_left))
    extend(0, not reverse_template)
    extend(1, reverse_template)
    return hits


def _competing_window_splice_chain(index, queries, pair, anchors, maximum):
    """Detect a near-scoring alternative assembled from different retained exon diagonals."""
    score, _, *mates = pair
    for side, hit in enumerate(mates):
        if len(hit.blocks) < 3:
            continue
        mate = mates[1 - side]
        query = queries[side]
        origin = index.chromosome_offsets[hit.contig]
        intervals = []
        begin = hit.clip_left
        for start, stop in hit.blocks[:3]:
            end = begin + stop - start
            current = start - begin
            choices = set()
            for offset, pos, width, _, anchor in anchors[side]:
                low, high = max(offset, begin), min(offset + width, end)
                diagonal = pos - offset
                same_diagonal = diagonal == current
                if anchor and high - low >= _NOVEL_OVERHANG_MIN and same_diagonal == (len(intervals) == 2):
                    choices.add((low, high, diagonal))
            intervals.append(choices)
            begin = end

        @cache
        def cuts(first, second):
            start, end, diagonal = first
            next_start, next_end, next_diagonal = second
            if next_diagonal - diagonal < _INTRON_MIN or start >= next_start or end >= next_end:
                return ()
            low = max(start + _NOVEL_OVERHANG_MIN, min(end, next_start))
            high = min(next_end - _NOVEL_OVERHANG_MIN, max(end, next_start))
            positions = []
            for q in range(low, high + 1):
                donor, acceptor = origin + diagonal + q, origin + next_diagonal + q
                if _MOTIF.get((index.genome[donor:donor + 2], index.genome[acceptor - 2:acceptor])) in (1, 2):
                    positions.append(q)
            return tuple(positions)

        visits = 0
        for before, middle, after in product(*intervals):
            for a, b in product(cuts(before, middle), cuts(middle, after)):
                visits += 1
                if visits > 1000:
                    return True
                if a + _NOVEL_OVERHANG_MIN > b:
                    continue
                q0, _, first_diagonal = before
                middle_diagonal, last_diagonal = middle[2], after[2]
                blocks = ((first_diagonal + q0, first_diagonal + a), (middle_diagonal + a, middle_diagonal + b),
                          (last_diagonal + b, hit.blocks[2][1]), *hit.blocks[3:])
                q1 = len(query) - hit.clip_right
                subject = b"".join(index.genome[origin + start:origin + stop] for start, stop in blocks)
                budget = maximum - mate.mismatches
                if len(subject) != q1 - q0 or _SPACER in subject:
                    continue
                edits = _bounded_mismatches(query[q0:q1], subject, budget)
                if edits > budget:
                    continue
                available = min(q0, blocks[0][0])
                start = origin + blocks[0][0]
                addition, extra = _extend_seed_end(query[q0 - available:q0][::-1],
                                                   index.genome[start - available:start][::-1], budget - edits)
                blocks = ((blocks[0][0] - addition, blocks[0][1]), *blocks[1:])
                bonus = 2 * sum(index.known_splice(hit.contig, x[1], y[0]) for x, y in pairwise(blocks))
                alternate = replace(hit, blocks=blocks, clip_left=q0 - addition, mismatches=edits + extra,
                                    junction_score=bonus)
                placements = ((mate,), (alternate,)) if side else ((alternate,), (mate,))
                if any(candidate[0] >= score - 1 for candidate in paired_candidates(
                        *placements, max_gap=index.lengths[hit.contig], max_mismatches=maximum, index=index)):
                    return True
    return False


def _extend_annotated_chain_terminal_deletion(index, query, hit, anchors, maximum, *, retained_terminal=False):
    """Stitch a retained terminal seed after a short deletion in the final exon."""
    if not hit.clip_right or (len(hit.blocks) < 3 and not retained_terminal):
        return ()
    query_end = len(query) - hit.clip_right
    origin = index.chromosome_offsets[hit.contig]
    exon_start, exon_end = hit.blocks[-1]
    query_start = query_end - (exon_end - exon_start)
    minimum_cut = query_start + _ANNOTATED_OVERHANG_MIN
    support = defaultdict(set)
    for offset, position, width, junction, anchor in anchors:
        deleted = position - exon_start - (offset - query_start)
        anchor_supported = anchor and width >= 14
        covers_terminal = retained_terminal and offset == query_end and offset + width == len(query)
        if (junction is None and (anchor_supported or covers_terminal) and offset >= minimum_cut
                and offset + width > query_end and 0 < deleted < _INTRON_MIN):
            support[deleted].add((offset, offset + width))
    if not support:
        return ()

    genome = index.genome
    beginning = origin + exon_start
    boundary = origin + index.lengths[hit.contig]
    last_edits = _bounded_mismatches(query[query_start:query_end], genome[beginning:origin + exon_end], len(query))
    other_edits = hit.mismatches - last_edits
    budget = maximum - other_edits
    selected = []
    for deleted, seeds in support.items():
        best = None
        for cut in range(minimum_cut, max(seed[0] for seed in seeds) + 1):
            resume = beginning + cut - query_start + deleted
            before = _bounded_mismatches(query[query_start:cut], genome[beginning:resume - deleted], budget)
            if before > budget:
                continue
            target = genome[resume:min(boundary, resume + len(query) - cut)]
            width, after = _extend_seed_end(query[cut:], target, budget - before)
            if not any(cut <= seed_start and cut + width >= end for seed_start, end in seeds):
                continue
            clip = len(query) - cut - width
            cigar = hit.cigar[:-2] + ((0, cut - query_start), (2, deleted), (0, width))
            if clip:
                cigar += ((4, clip),)
            blocks = (*hit.blocks[:-1], (exon_start, resume + width - origin))
            placement = replace(hit, blocks=blocks, clip_right=clip, mismatches=other_edits + before + after,
                                gap_cigar=cigar, gap_cost=2 + 3 * deleted)
            score = _placement_score(placement)
            if best is None or score > best[0]:
                best = score, placement
        if best is not None:
            selected.append(best[1])
    return selected


def _retained_terminal_deletion_pair(index, reads, maximum, maximum_gap, *, previous=None, mapped=None):
    """Compare a clipped ordinary pair with a same-window terminal deletion."""
    if previous is not None and not all(
            len(hit.blocks) == 1 and not hit.gap_cost and (hit.clip_left or hit.clip_right) for hit in previous[2:]):
        return None
    if mapped is not None and tuple(op for op, _ in mapped.cigartuples) != (0, 2, 0):
        return None
    ranked = _legacy_window_transcripts(index, reads, maximum, include_secondary=True)
    if not ranked:
        return None
    baseline, _, window, raw = ranked[0]
    if (not all(raw) or any(len(hit.blocks) != 1 or hit.gap_cost or not (hit.clip_left or hit.clip_right)
                            for hit in raw)
            or (len(ranked) > 1 and ranked[1][0] >= baseline - 1)):
        return None
    if previous is not None and any((hit.contig, hit.start, hit.reverse, hit.cigar) !=
                                    (old.contig, old.start, old.reverse, old.cigar)
                                    for hit, old in zip(raw, previous[2:], strict=True)):
        return None
    _, retained = _rescue_seed_windows(index, reads)
    if not retained or window not in retained:
        return None
    candidates = set()
    for side, hit in enumerate(raw):
        if hit.clip_left or not hit.clip_right or (mapped is not None and side != int(mapped.is_read2)):
            continue
        mate = raw[1 - side]
        read = reads[side]
        query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE)
        offset = len(reads[1 - side]) + 1 if hit.reverse else 0
        pieces = [(q - offset, position, size, junction, anchor)
                  for q, position, size, which, junction, anchor in retained[window] if which == side]
        for gapped in _extend_annotated_chain_terminal_deletion(
                index, query, hit, pieces, maximum - mate.mismatches, retained_terminal=True):
            if gapped.clip_right or gapped.gap_cost > 2 + 3 * maximum_gap:
                continue
            if mapped is not None and (gapped.contig, gapped.start, gapped.reverse, gapped.cigar) != (
                    mapped.reference_id, mapped.reference_start, mapped.is_reverse, tuple(mapped.cigartuples)):
                continue
            a, b = ((mate,), (gapped,)) if side else ((gapped,), (mate,))
            candidates.update(paired_candidates(a, b, index=index, max_mismatches=maximum))
    ordered = sorted(candidates, key=lambda candidate: (-candidate[0], candidate[1]))
    if not ordered:
        return None
    score = ordered[0][0]
    if (score <= baseline + 1 or score < int(0.66 * sum(map(len, reads)))
            or (len(ordered) > 1 and ordered[1][0] >= score - 1)):
        return None
    return ordered[0]


def _competing_retained_terminal_deletion(index, reads, pair, maximum):
    """Retain equal-scoring deletion and clipped alignments in one ordinary window."""
    hits = pair[2:]
    if any(len(hit.blocks) != 1 or hit.gap_cost or hit.clip_left for hit in hits):
        return []
    clipped = [side for side, hit in enumerate(hits) if hit.clip_right]
    if len(clipped) != 1:
        return []
    side, = clipped
    hit, mate = hits[side], hits[1 - side]
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return []
    strand = hit.reverse != bool(side)
    bins = windows.get((hit.contig, strand), {})
    window = bins.get(hit.start >> _WINDOW_BITS)
    if window is None or bins.get(mate.start >> _WINDOW_BITS) != window:
        return []

    read = reads[side]
    offset = len(reads[1 - side]) + 1 if hit.reverse else 0
    pieces = [(query - offset, g, width, junction, anchor)
              for query, g, width, arm, junction, anchor in retained[window]
              if arm == side and junction is None and anchor]
    aligned = len(read) - hit.clip_right
    if not any(q == 0 and g == hit.start and width >= aligned for q, g, width, _, _ in pieces):
        return []
    query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE)
    stitched = _extend_annotated_chain_terminal_deletion(
        index, query, hit, pieces, maximum - mate.mismatches, retained_terminal=True)
    choices = []
    for gapped in stitched:
        if gapped.clip_right or gapped.cigar[0][1] >= aligned:
            # STAR discards alignments wholly contained in the competing transcript.
            continue
        a, b = ((mate,), (gapped,)) if side else ((gapped,), (mate,))
        for score, span, first, second in paired_candidates(a, b, index=index, max_mismatches=maximum):
            score -= _neutral_reference_bases(index, reads[0], first)
            score -= _neutral_reference_bases(index, reads[1], second)
            if (score, span) == pair[:2]:
                choices.append((score, span, first, second))
    # Seed traversal visits the branch including the terminal anchor first.
    return [choices[0], pair] if len(choices) == 1 else []


def _rescue_expression_retained_annotated_chain(index, reads, maximum):
    """Recover the winning pair from retained annotated junctions."""
    _, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return [], 0
    indexed_counts = [len({junction for _, _, _, arm, junction, anchor in pieces
                           if arm == side and junction is not None and anchor})
                      for pieces in retained.values() for side in (0, 1)]
    if not any(indexed_counts):
        return [], 0
    has_chain = max(indexed_counts) >= 2
    proposals = _legacy_window_transcripts(index, reads, maximum, include_secondary=True, spliced_arms=True)
    if not proposals or not all(proposals[0][3]):
        return [], 0
    _, _, window, raw = proposals[0]
    # A provisional transcript with too little aligned sequence on a spliced
    # mate cannot set the score cutoff for the complete window.
    initial_score = max((score for score, _, _, hits in proposals
                         if all(hit is not None and _spliced_mate_has_coverage(hit, len(read))
                                for hit, read in zip(hits, reads, strict=True))), default=0)
    contig, strand = raw[0].contig, raw[0].reverse
    anchors = [[], []]
    for query, genomic_start, width, side, junction, anchor in retained[window]:
        offset = len(reads[1 - side]) + 1 if raw[side].reverse else 0
        anchors[side].append((query - offset, genomic_start, width, junction, anchor))
    queries = tuple((read.translate(_REVERSE_BASES)[::-1] if mate.reverse else read).translate(_ENCODE)
                    for read, mate in zip(reads, raw, strict=True))
    chains = []
    if has_chain:
        for side, hit in enumerate(raw):
            linear = hit.start - hit.clip_left if len(hit.blocks) == 1 else None
            chains.append(_annotated_window_anchor_paths(index, queries[side], contig, hit.reverse,
                                                         anchors[side], linear))
    minimum = int(0.66 * sum(map(len, reads)))
    ranked = set()
    for before, after in (product(*chains) if chains else ()):
        if max(len(before.blocks), len(after.blocks)) < 3:
            continue
        remaining = maximum - before.mismatches - after.mismatches
        if remaining < 0:
            continue
        a, b = _extend_annotated_window_pair(index, queries, before, after, remaining, strand)
        alternatives = [
            (hit, *_extend_annotated_chain_terminal_deletion(index, query, hit, pieces, maximum))
            for query, hit, pieces in zip(queries, (a, b), anchors, strict=True)
        ]
        for left, right in product(*alternatives):
            mates = left, right
            if not all(_spliced_mate_has_coverage(hit, len(read)) for hit, read in zip(mates, reads, strict=True)):
                continue
            matches = sum(span for hit in mates for op, span in hit.cigar if op in (0, 7, 8))
            if matches - left.mismatches - right.mismatches < minimum:
                continue
            ranked.update(candidate for candidate in paired_candidates(
                (left,), (right,), max_gap=index.lengths[contig], max_mismatches=maximum, index=index)
                          if candidate[0] >= minimum)
    stitched = _legacy_window_transcripts(index, reads, maximum, include_secondary=True,
                                           spliced_arms=True, stitch_retained=True)
    for order, (score, span, _, hits) in enumerate(stitched):
        if score < minimum or not all(hits):
            continue
        junction_count = sum(len(hit.blocks) - 1 for hit in hits)
        if not junction_count:
            continue
        if max(len(hit.blocks) for hit in hits) < 3:
            # A single indexed junction can win, even when the provisional
            # per-mate alignments could not share a complete mismatch budget.
            if junction_count != 1 or order or (len(stitched) > 1 and stitched[1][0] >= score - 1):
                continue
            matches = sum(length for hit in hits for op, length in hit.cigar if op == 0)
            if matches - sum(hit.mismatches for hit in hits) < minimum:
                continue
        if all(index.known_splice(hit.contig, a[1], b[0]) for hit in hits for a, b in pairwise(hit.blocks)):
            # The separate chain search records ordinary annotations as the default bonus.
            hits = tuple(replace(hit, junction_score=None) for hit in hits)
            ranked.add((score, span, *hits))
    best = sorted(ranked, key=lambda candidate: (-candidate[0], candidate[1]))
    if not best or best[0][0] <= initial_score + 1 or (len(best) > 1 and best[1][0] >= best[0][0] - 1):
        return [], 0
    if _competing_window_splice_chain(index, queries, best[0], anchors, maximum):
        return [], 0
    return best[:1], 0


def _rescue_expression_projected_acceptor(index, sequence, ordered, maximum):
    """Use an indexed acceptor in a new terminal junction supported by complete mates."""
    if not ordered or not all(ordered[0][3]):
        return [], 0
    score, _, _, raw = ordered[0]
    short = [side for side, h in enumerate(raw) if h.clip_left and h.clip_right]
    if len(short) != 1:
        return [], 0
    side, = short
    source, mate = raw[side], raw[1 - side]
    if mate.clip_left or mate.clip_right:
        return [], 0
    candidates = _complete_novel_window_pairs(index, sequence, side, source, mate, maximum, projected_acceptor=True)
    if not 2 <= len(candidates) <= 10 or candidates[0][0] - score <= 1:
        return [], 0
    if len({pair[2 + side] for pair in candidates}) != 1 or candidates[0][0] != candidates[-1][0]:
        return [], 0
    return candidates, 0


def _expression_shared_spliced_deletion(index, sequence, ordered, maximum, short_clip):
    """Pair two full annotated placements that independently confirm a deletion."""
    if not ordered or not all(ordered[0][3]):
        return [], 0
    raw_score, _, _, provisional = ordered[0]
    if (len(ordered) > 1 and raw_score - ordered[1][0] <= 1) or any(
            max(hit.clip_left, hit.clip_right) <= short_clip for hit in provisional):
        return [], 0

    def deletion(hit):
        start = hit.start
        for op, width in hit.cigar:
            if op == 2:
                return start, width
            if op in (0, 3):
                start += width
        return None

    possible = set()
    for side, mate in enumerate(provisional):
        other = 1 - side
        partners = index.annotated_indel_placements(sequence[other], _INTRON_MIN - 1,
                                                    (mate,), minimum_junctions=1)
        for hit in partners:
            removed = deletion(hit)
            if removed is None:
                continue
            before = index.annotated_indel_placements(sequence[side], removed[1], (hit,), minimum_junctions=1)
            for full in before:
                if deletion(full) == removed:
                    possible.add((full, hit) if side == 0 else (hit, full))
    ranked = sorted((pair for a, b in possible
                     for pair in paired_candidates((a,), (b,), max_mismatches=maximum, index=index)),
                    key=lambda pair: (-pair[0], pair[1]))
    if not ranked:
        return [], 0
    score = ranked[0][0]
    minimum = int(0.66 * sum(map(len, sequence)))
    if score < minimum or (len(ranked) > 1 and score - ranked[1][0] <= 1):
        return [], 0
    return ranked[:1], 0


def _rescue_expression_novel_short_mate(index, sequence, ordered, multimapping, maximum, short_clip):
    """Use a retained, lightly clipped mate to stitch the opposite end across a novel intron."""
    if not ordered or not all(ordered[0][3]):
        return [], 0
    _, _, rank, raw = ordered[0]
    short = [side for side, h in enumerate(raw) if 0 < h.clip_left + h.clip_right <= short_clip]
    if len(short) != 1:
        return [], 0
    mate_side, = short
    side = 1 - mate_side
    mate, source = raw[mate_side], raw[side]
    if (source.clip_left and source.clip_right) or max(source.clip_left, source.clip_right) <= short_clip:
        return [], 0
    _, pieces = _rescue_seed_windows(index, sequence)
    offset = len(sequence[mate_side]) + 1 if source.reverse else 0
    seeds = [(q - offset, g, width) for q, g, width, which, junction, retained in pieces.get(rank, ())
             if which == side and junction is None and retained and width >= 14]
    placements = set()
    for first, second in combinations(seeds, 2):
        for hit in _stitch_novel_window_pair(index, sequence[side], mate, first, second, maximum - mate.mismatches):
            if hit.clip_left or hit.clip_right:
                continue
            if source.clip_left:
                if hit.end != source.end or hit.blocks[-1][0] < source.start:
                    continue
            elif hit.start != source.start or hit.blocks[0][1] > source.end:
                continue
            placements.add(hit)
    if not placements:
        return [], 0
    first, second = ((mate,), placements) if side else (placements, (mate,))
    selected, primary = _filter_local_seed_rescue(index, sequence, first, second, 0, multimapping, maximum)
    if len(selected) != 1 or selected[0][0] - ordered[0][0] <= 1:
        return [], 0
    return selected, primary


def _rescue_expression_mixed_ends(index, sequence, first, second, ambiguity, multimapping, maximum,
                                  short_clip, clipped_placements, *, retained_window=False):
    """Pair a long clipped genomic placement with an independently aligned mate."""
    pools = [
        {h for h in hits if max(h.clip_left, h.clip_right) <= short_clip}
        | {h for h in clipped_placements(read) if len(h.blocks) == 1}
        for read, hits in zip(sequence, (first, second), strict=True)
    ]
    selected, primary = _filter_expression_rescue(index, sequence, *pools, ambiguity, multimapping, maximum)
    if not selected:
        return [], 0
    if retained_window:
        return _rescue_expression_ranked_mixed_windows(index, sequence, selected, maximum, short_clip)
    windows, pieces = _rescue_seed_windows(index, sequence)
    if pieces is None:
        return [], 0
    for _, _, left, right in selected:
        if ((max(left.clip_left, left.clip_right) > short_clip)
                == (max(right.clip_left, right.clip_right) > short_clip)):
            return [], 0
        bins = windows.get((left.contig, left.reverse), {})
        window = bins.get(min(left.start, right.start) >> _WINDOW_BITS)
        for side, hit in enumerate((left, right)):
            if len(hit.blocks) != 1 or hit.gap_cost:
                return [], 0
            start = hit.clip_left + (len(sequence[1 - side]) + 1 if hit.reverse else 0)
            stop = start + hit.end - hit.start
            anchors = [(query, reference, length) for query, reference, length, mate, _, anchor
                       in pieces.get(window, ()) if mate == side and anchor]
            if not anchors or not all(start <= query and query + length <= stop
                                      and hit.start + query - start == reference
                                      for query, reference, length in anchors):
                return [], 0
    return selected, primary


def _rescue_expression_ranked_mixed_windows(index, sequence, candidates, maximum, short_clip):
    """Rebuild supported linear transcripts when one window contains conflicting seed loci."""
    ordered = _legacy_window_transcripts(index, sequence, maximum, include_secondary=True)
    if not ordered:
        return [], 0
    best_score = ordered[0][0]
    near = [(rank, (score, span, *hits)) for score, span, rank, hits in ordered if score >= best_score - 1]
    if not 2 <= len(near) <= 10:
        return [], 0
    reference = near[0][1][2].contig if near[0][1][2] is not None else None
    same_window = len({rank for rank, _ in near}) == 1
    all_long = all(span > _MAX_WINDOW_GAP for _, (_, span, *_) in near)
    minimum = int(0.66 * sum(map(len, sequence)))
    clipped = set()
    for _, pair in near:
        score, span, left, right = pair
        if not left or not right or left.contig != reference:
            return [], 0
        if pair not in candidates and not (all_long and same_window):
            return [], 0
        full = [h for h in (left, right) if not (h.clip_left or h.clip_right)]
        if len(full) != 1 or full[0].mismatches:
            return [], 0
        soft = right if full[0] is left else left
        if max(soft.clip_left, soft.clip_right) <= short_clip:
            return [], 0
        if any(len(h.blocks) != 1 or h.gap_cost for h in (left, right)):
            return [], 0
        if soft.mismatches > maximum or min(score, left.end - left.start + right.end - right.start - soft.mismatches) < minimum:
            return [], 0
        clipped.add(soft)
    if all_long and len(clipped) != 1:
        return [], 0
    primary = near[0]
    near.sort(key=lambda entry: entry[0])
    return [pair for _, pair in near], near.index(primary)


def _rescue_expression_window_pair(index, sequence, first, second, ambiguous, max_mismatches):
    """Resolve a same-window excess only when one near-best pair uses anchors on both ends."""
    if len(first) * len(second) <= 10:
        return [], 0
    candidates = paired_candidates(first, second, ambiguous_bases=ambiguous,
                                   max_mismatches=max_mismatches, index=index)
    if len(candidates) <= 10:
        return [], 0

    windows = index.alignment_windows(sequence)
    ranked = {}
    for candidate in candidates:
        _, _, left, right = candidate
        window = windows.get((left.contig, left.reverse), {}).get(min(left.start, right.start) >> _WINDOW_BITS)
        if window is None:
            continue
        key = window, left.blocks, left.cigar, right.blocks, right.cigar
        if key not in ranked or candidate[0] > ranked[key][0]:
            ranked[key] = candidate
    if len(ranked) <= 10:
        return [], 0
    cutoff = max(candidate[0] for candidate in ranked.values()) - 1
    ranked = {key: candidate for key, candidate in ranked.items() if candidate[0] >= cutoff}
    ranks = {key[0] for key in ranked}
    if len(ranked) <= 10 or len(ranks) != 1:
        return [], 0

    _, pieces = _rescue_seed_windows(index, sequence)
    if pieces is None:
        return [], 0
    rank, = ranks
    anchors = tuple(piece for piece in pieces.get(rank, ()) if piece[-1])

    @cache
    def supports_mate(hit, side):
        query = len(sequence[1 - side]) + 1 if hit.reverse else 0
        genome = hit.start
        for operation, width in hit.cigar:
            if operation in (0, 7, 8) and any(
                side == mate and query <= begin and begin + length <= query + width
                and genome + begin - query == reference
                for begin, reference, length, mate, _, _ in anchors
            ):
                return True
            if operation in (0, 1, 4, 7, 8):
                query += width
            if operation in (0, 2, 3, 7, 8):
                genome += width
        return False

    supported = [pair for pair in ranked.values() if supports_mate(pair[2], 0) and supports_mate(pair[3], 1)]
    if len(supported) != 1:
        return [], 0
    _, _, left, right = supported[0]
    return _filter_expression_rescue(index, sequence, (left,), (right,), ambiguous, True, max_mismatches)


def _rescue_expression_outer_clip(sequence, first, second, ambiguous, max_mismatches, clip_ends, *, index=None):
    """Keep an otherwise missed unique pair when an outer soft clip covers a protruding end."""
    if not clip_ends or next(_range_candidates(first, second, _MAX_WINDOW_GAP, max_mismatches, index=index), None):
        return [], 0
    minimum = int(0.66 * sum(map(len, sequence)))
    selected = []
    for left, right in product(first, second):
        if left.contig != right.contig or left.reverse == right.reverse:
            continue
        forward, reverse = (right, left) if left.reverse else (left, right)
        if any(len(hit.blocks) != 1 or hit.gap_cost or max(hit.clip_left, hit.clip_right) > clip_ends
               for hit in (forward, reverse)):
            continue
        if not (forward.start <= reverse.start + forward.clip_left
                and forward.end <= reverse.end + reverse.clip_right
                and forward.start < reverse.end and reverse.start < forward.end):
            continue
        if forward.start <= reverse.start and forward.end <= reverse.end:
            continue
        edits = left.mismatches + right.mismatches
        span = reverse.end - forward.start
        if edits > max_mismatches or span > _MAX_WINDOW_GAP:
            continue
        base_score = _placement_score(left) + _placement_score(right) - ambiguous
        score = base_score + _genomic_span_penalty(span)
        if score >= minimum and base_score + edits >= minimum:
            selected.append((score, span, left, right))
            if len(selected) > 1:
                return [], 0
    return selected, 0


def _filter_expression_rescue(index, sequence, first, second, ambiguous, multimapping, max_mismatches):
    minimum = int(0.66 * sum(map(len, sequence)))
    selected, primary = _select_pairs(index, sequence, first, second, ambiguous, multimapping,
                                                  max_mismatches)
    if selected:
        score, _, left, right = selected[primary]
        edits = left.mismatches + right.mismatches
        aligned = sum(size for hit in (left, right) for op, size in hit.cigar if op == 0)
        matches = aligned - edits - ambiguous + left.clipped_ambiguous + right.clipped_ambiguous
        if score >= minimum and matches >= minimum and edits <= max_mismatches:
            return selected, primary
    return [], 0


def _mapped_mate_records(index, header, name, reads, sequence, placements, multimapping, maximum=10):
    """Apply the ordinary transcript filters to a single mapped end."""
    candidates = []
    for side, hits in enumerate(placements):
        for hit in hits:
            if (not _spliced_mate_has_coverage(hit, len(sequence[side]))
                    or (len(hit.blocks) > 1 and not index.valid_splice_overhangs(hit))):
                continue
            # _placement_score credits clipped Ns for callers subtracting
            # all query Ns. Here only aligned query/reference Ns are neutral.
            score = (_placement_score(hit) - hit.clipped_ambiguous
                     - _neutral_query_bases(sequence[side], hit)
                     - _neutral_reference_bases(index, sequence[side], hit)
                     + _genomic_span_penalty(hit.end - hit.start))
            candidates.append((score, side, hit))
    if not candidates:
        return
    best = max(score for score, _, _ in candidates)
    candidates = [item for item in candidates if item[0] >= best - 1]
    count = len(candidates)
    limit = 10 if multimapping else 1
    if count > limit:
        return
    if count > 1:
        windows = index.alignment_windows(sequence)

        def order(candidate):
            score, side, hit = candidate
            bins = windows.get((hit.contig, hit.reverse != bool(side)), {})
            return bins.get(hit.start >> _WINDOW_BITS, float("inf")), -score, side, hit.contig, hit.blocks, hit.cigar

        candidates.sort(key=order)
    primary = next(i for i, (score, _, _) in enumerate(candidates) if score == best)
    _, side, hit = candidates[primary]
    pair = (hit, None) if side == 0 else (None, hit)
    if _ordinary_filter_reason(index, sequence, best, pair, maximum, count, limit) is not None:
        return
    mapq = (0, 255, 3, 1, 1)[count] if count < 5 else 0
    for i, (score, side, hit) in enumerate(candidates):
        read = reads[side]
        row = AlignedSegment(header)
        row.query_name = name
        row.flag = 0x9 | (0x40 if side == 0 else 0x80) | (0x10 if hit.reverse else 0)
        if i != primary:
            row.flag |= 0x100
        if _failed_qc(reads[0]):
            row.flag |= 0x200
        row.reference_id, row.reference_start = hit.contig, hit.start
        row.mapping_quality, row.cigartuples = mapq, hit.cigar
        row.query_sequence = read.sequence.translate(_RC)[::-1] if hit.reverse else read.sequence
        if read.quality is not None:
            row.query_qualities = qualitystring_to_array(read.quality[::-1] if hit.reverse else read.quality)
        row.set_tags((("NH", count), ("HI", i + 1), ("AS", score), ("nM", hit.mismatches)))
        yield row



@dataclass
class _LegacySeedFragment:
    query_start: int
    query_end: int
    genomic_start: int
    genomic_end: int
    mismatches: int = 0


def _legacy_annotated_arm(index, query, contig, reverse, limit, parts):
    origin = index.chromosome_offsets[contig]
    boundary = origin + index.lengths[contig]
    before, after = parts
    start, donor, first_query, split = before
    acceptor, stop, second_query, last_query = after
    if split != second_query or not first_query < split < last_query:
        return None
    left, left_edits = _extend_seed_end(query[:first_query][::-1],
        index.genome[max(origin, origin + start - first_query):origin + start][::-1], limit)
    right, right_edits = _extend_seed_end(query[last_query:],
        index.genome[origin + stop:min(boundary, origin + stop + len(query) - last_query)], limit - left_edits)
    if min(donor - start + left, stop + right - acceptor) < _ANNOTATED_OVERHANG_MIN:
        return None
    return StarPlacement(contig, ((start - left, donor), (acceptor, stop + right)), reverse,
                         mismatches=left_edits + right_edits, clip_left=first_query - left,
                         clip_right=len(query) - last_query - right)


def _retained_splice_bridge(index, query, contig, origin, left, right, first, limits=_EXPRESSION_STITCH_MISMATCHES):
    """Pick the splice cut in STAR's left-to-right stitch search."""
    _, end, diagonal = left
    _, right_end, next_diagonal = right
    intron = next_diagonal - diagonal
    if not _INTRON_MIN <= intron <= _MAX_WINDOW_GAP or right_end <= end:
        return None
    genome = index.genome
    donor = origin + diagonal
    acceptor = origin + next_diagonal
    begin = end
    lost = 0
    while begin > first + 1:
        begin -= 1
        base = query[begin]
        if base == genome[donor + begin] and genome[acceptor + begin] < 4 and base != genome[acceptor + begin]:
            lost += 1
            if lost > 1:
                break
    best = None
    balance = 0
    for cut in range(max(first + 1, begin), right_end):
        if cut > begin:
            at = cut - 1
            base = query[at]
            balance += (base == genome[donor + at]) - (base == genome[acceptor + at])
        motif = _MOTIF.get((genome[donor + cut:donor + cut + 2],
                            genome[acceptor + cut - 2:acceptor + cut]))
        penalty = _NOVEL_SCORING[motif - 1] if motif else -8
        score = balance + penalty
        if best is None or score > best[0]:
            best = score, cut, motif
    if best is None:
        return None
    _, cut, motif = best
    if not motif:
        # For a noncanonical junction, STAR reports the left-flushed cut.
        while cut > first + 1 and genome[donor + cut - 1] == genome[acceptor + cut - 1] < 4:
            cut -= 1
    # STAR's default alignSJstitchMismatchNmax allows bridge mismatches
    # for GT/AG and CT/AC only. Count the uncovered read gap as well as
    # any seed bases reassigned by shifting the splice cut.
    limit = limits[((motif or 0) + 1) // 2]
    if limit >= 0:
        differences = 0
        right_start = max(end, right[0])
        for offset in range(min(end, cut), max(right_start, cut)):
            base = query[offset]
            reference = genome[(donor if offset < cut else acceptor) + offset]
            if base < 4 and reference < 4 and base != reference:
                differences += 1
                if differences > limit:
                    return None
    known = index.known_splice(contig, diagonal + cut, next_diagonal + cut)
    bonus = 2 if known else _NOVEL_SCORING[motif - 1] if motif else -8
    return cut, bonus


def _retained_splice_placements(index, query, contig, reverse, anchors, maximum, indexed, stitch_limits):
    """Stitch successively retained genomic seeds before filtering whole transcripts."""
    origin = index.chromosome_offsets[contig]
    genome = index.genome
    seeds = {(lo, hi, start - lo) for lo, hi, start, _ in anchors}
    indexed_edges = set()
    for upstream, downstream in indexed:
        left = [(lo, hi, start - lo) for start, _, lo, hi in upstream]
        right = [(lo, hi, start - lo) for start, _, lo, hi in downstream]
        seeds.update(left)
        seeds.update(right)
        indexed_edges.update((a, b) for a, b in product(left, right) if a[1] == b[0])
    seeds = sorted(seeds)
    if len(seeds) < 2:
        return set()
    states = [dict() for _ in seeds]
    hits = set()

    def segment_edits(start, stop, diagonal, budget):
        return _bounded_mismatches(query[start:stop], genome[origin + diagonal + start:origin + diagonal + stop],
                                   budget)

    for number, seed in enumerate(seeds):
        start, end, diagonal = seed
        states[number][(start, ())] = ((start, diagonal), (), 0)
        for (first, completed), (left, junctions, edits) in states[number].items():
            exon_start = completed[-1][1] if completed else first
            if completed:
                edits_right_seed = segment_edits(exon_start, end, diagonal, maximum - edits)
                if edits + edits_right_seed <= maximum:
                    cut_blocks = tuple((lo + diag, hi + diag) for lo, hi, diag in completed)
                    cut_blocks += ((exon_start + diagonal, end + diagonal),)
                    hits.add(StarPlacement(contig, cut_blocks, reverse,
                                           junction_score=sum(junctions), mismatches=edits + edits_right_seed,
                                           clip_left=left[0], clip_right=len(query) - end))
            for target in range(number + 1, len(seeds)):
                second = seeds[target]
                if (seed, second) in indexed_edges:
                    cut, bonus = end, 2
                else:
                    bridge = _retained_splice_bridge(index, query, contig, origin, seed, second, exon_start, stitch_limits)
                    if bridge is None:
                        continue
                    cut, bonus = bridge
                if cut <= exon_start:
                    continue
                updated_edits = edits + segment_edits(exon_start, cut, diagonal, maximum - edits)
                if updated_edits > maximum:
                    continue
                blocks = (*completed, (exon_start, cut, diagonal))
                states[target][(first, blocks)] = (left, (*junctions, bonus), updated_edits)
    return hits


def _extend_retained_splice_end(index, query, hit, left, budget, limit=None):
    """Extend one terminal block using the remaining transcript mismatch budget."""
    origin = index.chromosome_offsets[hit.contig]
    if left:
        width = hit.clip_left if limit is None else min(hit.clip_left, limit)
        start = hit.start
        extra, edits = _extend_seed_end(query[hit.clip_left - width:hit.clip_left][::-1],
                                       index.genome[origin + max(0, start - width):origin + start][::-1],
                                       budget)
        return replace(hit, blocks=((start - extra, hit.blocks[0][1]), *hit.blocks[1:]),
                       clip_left=hit.clip_left - extra, mismatches=hit.mismatches + edits)
    start = hit.end
    extra, edits = _extend_seed_end(query[len(query) - hit.clip_right:],
                                   index.genome[origin + start:origin + min(index.lengths[hit.contig],
                                                                            start + hit.clip_right)], budget)
    return replace(hit, blocks=(*hit.blocks[:-1], (hit.blocks[-1][0], start + extra)),
                   clip_right=hit.clip_right - extra, mismatches=hit.mismatches + edits)


def _extend_retained_splice_pair(index, forward, reverse, query_forward, query_reverse, strand, maximum):
    """Extend between mates before stitching and finishing the transcript's outer ends."""
    if forward.start > reverse.start + forward.clip_left:
        return None
    forward = _extend_retained_splice_end(index, query_forward, forward, False, maximum - forward.mismatches)
    # The mate bridge can consume edits before the second mate's later splice
    # is stitched. Its extension cannot reserve edits for that later splice.
    inner_limit = reverse.start - forward.start + forward.clip_left
    reverse = _extend_retained_splice_end(index, query_reverse, reverse, True, maximum - forward.mismatches,
                                         limit=inner_limit)
    remaining = maximum - forward.mismatches - reverse.mismatches
    if remaining < 0:
        return None
    if strand:
        reverse = _extend_retained_splice_end(index, query_reverse, reverse, False, remaining)
        forward = _extend_retained_splice_end(index, query_forward, forward, True,
                                              maximum - reverse.mismatches - forward.mismatches)
    else:
        forward = _extend_retained_splice_end(index, query_forward, forward, True, remaining)
        reverse = _extend_retained_splice_end(index, query_reverse, reverse, False,
                                              maximum - reverse.mismatches - forward.mismatches)
    return forward, reverse


def _passes_annotated_exon_lengths(index, hit):
    """Permit a short annotated exon only between two annotated junctions."""
    if len(hit.blocks) == 1:
        return True
    for i, (start, stop) in enumerate(hit.blocks):
        if stop - start >= _ANNOTATED_OVERHANG_MIN:
            continue
        left = i > 0 and index.known_splice(hit.contig, hit.blocks[i - 1][1], start)
        right = i + 1 < len(hit.blocks) and index.known_splice(hit.contig, stop, hit.blocks[i + 1][0])
        if left != right:
            return False
    return True


def _passes_spliced_mate_coverage(hit, length):
    """Apply the default absolute (zero) and relative minimum to each spliced mate."""
    cigar = hit.cigar
    return (all(operation != 3 for operation, _ in cigar)
            or sum(width for operation, width in cigar if operation in (0, 7, 8)) >= int(0.66 * length))


def _legacy_window_transcripts(index, sequence, mismatch_limit, *, annotated_mate=None, short_seed_mate=None,
                               short_seed_minimum=14, spliced_arms=False, arm_budget_mate=None, include_secondary=False,
                               stitch_retained=False, retained_indels=0, linear_window=None,
                               stitch_limits=_EXPRESSION_STITCH_MISMATCHES, max_mate_gap=_MAX_WINDOW_GAP,
                               linear_indexed_halves=False, short_splice_seeds=False, chimeric_alternates=False,
                               require_spliced_mate_coverage=False, retain_short_linear=False):
    """Reuse ranked transcripts for the same read and window options."""
    args = (sequence, mismatch_limit, annotated_mate, short_seed_mate, short_seed_minimum,
            spliced_arms, arm_budget_mate, include_secondary, stitch_retained, retained_indels, linear_window,
            stitch_limits, max_mate_gap, linear_indexed_halves, short_splice_seeds, chimeric_alternates,
            require_spliced_mate_coverage, retain_short_linear)
    cached = getattr(index, "_cached_window_transcripts", None)
    return _build_legacy_window_transcripts(index, *args) if cached is None else cached(*args)


def _build_legacy_window_transcripts(index, sequence, mismatch_limit, annotated_mate, short_seed_mate,
                                     short_seed_minimum, spliced_arms, arm_budget_mate, include_secondary,
                                     stitch_retained=False, retained_indels=0, linear_window=None,
                                     stitch_limits=_EXPRESSION_STITCH_MISMATCHES, max_mate_gap=_MAX_WINDOW_GAP,
                                     linear_indexed_halves=False, short_splice_seeds=False, chimeric_alternates=False,
                                     require_spliced_mate_coverage=False, retain_short_linear=False):
    """Rank complete ordinary transcripts in each window using its retained seeds."""
    sizes = tuple(map(len, sequence))
    windows, pieces = _rescue_seed_windows(index, sequence)
    if pieces is None:
        return ()
    if stitch_retained:
        return stitch_windows(
            index, tuple(read.translate(_ENCODE_UNKNOWN) for read in sequence), mismatch_limit,
            stitch_limits, windows, pieces, StarPlacement, chimeric=stitch_limits == _CHIMERIC_STITCH_MISMATCHES,
            include_secondary=include_secondary, only_window=linear_window, all_alternates=chimeric_alternates)
    contexts = {rank: (contig, strand) for (contig, strand), bins in windows.items() for rank in bins.values()}
    ordered = []
    for window, retained in pieces.items():
        if linear_window is not None and window != linear_window:
            continue
        contig, reverse = contexts[window]
        forward_side = int(reverse)
        reverse_side = 1 - forward_side
        origin = index.chromosome_offsets[contig]
        contig_end = origin + index.lengths[contig]
        queries = tuple((read.translate(_REVERSE_BASES)[::-1] if side == reverse_side else read)
                        .translate(_ENCODE_UNKNOWN) for side, read in enumerate(sequence))
        seeds = [[], []]
        linear_only = [[], []] if retain_short_linear else None
        junction_starts = [set(), set()]
        junction_pieces = defaultdict(lambda: ([], []))
        window_hits = [set(), set()]
        small_seed_side = None
        if short_seed_mate is not None:
            mate_side, mate = short_seed_mate
            if mate.contig == contig and mate.reverse == (mate_side == reverse_side):
                small_seed_side = 1 - mate_side
        # A window can retain short or repetitive pieces after another piece anchors it.
        for offset, position, width, side, junction, _ in retained:
            minimum_seed = short_seed_minimum if side == small_seed_side else 14
            if side == reverse_side:
                offset -= sizes[forward_side] + 1
            if not 0 <= offset < offset + width <= sizes[side]:
                continue
            # STAR may start a transcript from either genomic half of an
            # indexed junction without including the other half.
            seed = (offset, offset + width, position, position + width)
            if width >= minimum_seed:
                if junction is None:
                    seeds[side].append(seed)
                else:
                    junction_starts[side].add(seed)
            elif junction is None:
                if retain_short_linear:
                    linear_only[side].append(seed)
            if spliced_arms and junction is not None:
                if position + width == junction[0]:
                    junction_pieces[side, junction][0].append((position, position + width, offset, offset + width))
                elif position == junction[1]:
                    junction_pieces[side, junction][1].append((position, position + width, offset, offset + width))

        def placement(side, fragment):
            return StarPlacement(contig, ((fragment.genomic_start, fragment.genomic_end),), side == reverse_side,
                                 mismatches=fragment.mismatches, clip_left=fragment.query_start,
                                 clip_right=sizes[side] - fragment.query_end)

        def extend(side, fragment, downstream, remaining, query_limit=0):
            query = queries[side]
            if downstream:
                start = origin + fragment.genomic_end
                stop = min(contig_end, start + sizes[side] - fragment.query_end)
                width, mismatches = _extend_seed_end(query[fragment.query_end:], index.genome[start:stop], remaining)
                fragment.query_end += width
                fragment.genomic_end += width
            else:
                stop = origin + fragment.genomic_start
                start = max(origin, stop - fragment.query_start + query_limit)
                width, mismatches = _extend_seed_end(query[query_limit:fragment.query_start][::-1],
                                                     index.genome[start:stop][::-1], remaining)
                fragment.query_start -= width
                fragment.genomic_start -= width
            fragment.mismatches += mismatches
            return mismatches

        transcripts = []
        window_mate = None
        if annotated_mate is not None:
            mate_side, mate = annotated_mate
            donor, acceptor = mate.blocks[0][1], mate.blocks[1][0]
            if mate.contig == contig and mate.reverse == (mate_side == reverse_side) and any(
                side == mate_side and junction == (donor, acceptor) and anchor
                and any(start <= position and position + width <= stop for start, stop in mate.blocks)
                for _, position, width, side, junction, anchor in retained
            ):
                window_mate = mate
        linear_seeds = seeds
        if linear_indexed_halves:
            # STAR also tries a linear window starting at an indexed junction's genomic flank.
            linear_seeds = [(*anchors, *sorted(junction_starts[side].difference(anchors)))
                            for side, anchors in enumerate(seeds)]
        for forward_seed, reverse_seed in product(linear_seeds[forward_side], linear_seeds[reverse_side]):
            first, second = _LegacySeedFragment(*forward_seed), _LegacySeedFragment(*reverse_seed)
            if first.genomic_start > second.genomic_start + first.query_start:
                continue
            # STAR extends the mate-facing ends before the outer ends, sharing one mismatch budget.
            remaining = mismatch_limit - extend(forward_side, first, True, mismatch_limit)
            bridge_room = second.genomic_start - first.genomic_start + first.query_start
            query_limit = max(0, second.query_start - bridge_room)
            remaining -= extend(reverse_side, second, False, remaining, query_limit)
            if reverse:
                remaining -= extend(reverse_side, second, True, remaining)
                extend(forward_side, first, False, remaining)
            else:
                remaining -= extend(forward_side, first, False, remaining)
                extend(reverse_side, second, True, remaining)
            span = second.genomic_end - first.genomic_start
            if span <= 0 or (span > max_mate_gap and not include_secondary):
                continue
            if first.genomic_end > second.genomic_start and (
                first.genomic_start > second.genomic_start + first.query_start
                or first.genomic_end > second.genomic_end + sizes[reverse_side] - second.query_start
            ):
                continue
            a, b = placement(forward_side, first), placement(reverse_side, second)
            score = (_placement_score(a) + _placement_score(b) + _genomic_span_penalty(span)
                     - _neutral_reference_bases(index, sequence[forward_side], a)
                     - _neutral_reference_bases(index, sequence[reverse_side], b))
            transcripts.append((score, span, (b, a) if reverse else (a, b)))

        for side, candidates in enumerate(seeds):
            # Keep the junction identity for multi-exon stitching. Treating its
            # halves as unannotated seeds opens unrelated splice combinations.
            # A short retained seed may extend into a competitive linear arm.
            # Keep it out of ordinary paired and splice combinations.
            linear_starts = linear_only[side] if retain_short_linear else ()
            for seed in (*candidates, *linear_starts, *sorted(junction_starts[side].difference(candidates))):
                fragment = _LegacySeedFragment(*seed)
                remaining = mismatch_limit - extend(side, fragment, reverse, mismatch_limit)
                extend(side, fragment, not reverse, remaining)
                hit = placement(side, fragment)
                if spliced_arms and seed not in linear_starts:
                    window_hits[side].add(hit)
                span = hit.end - hit.start
                score = _placement_score(hit) + _genomic_span_penalty(span) - _neutral_reference_bases(index, sequence[side], hit)
                transcripts.append((score, span, (hit, None) if side == 0 else (None, hit)))
                if window_mate is not None and side != mate_side and not hit.mismatches and seed not in linear_starts:
                    for pair_score, pair_span, a, b in paired_candidates((hit,), (window_mate,), max_gap=max_mate_gap):
                        transcripts.append((pair_score, pair_span, (a, b) if side == 0 else (b, a)))

        if linear_window is not None and not chimeric_alternates:
            # A primary window can contain additional lower-scoring ordinary transcripts.
            return tuple((score, span, window, hits) for score, span, hits in transcripts
                         if include_secondary or None in hits)

        if window_mate is not None and len(window_mate.blocks) > 2:
            split_side = 1 - mate_side
            ordinary_seeds = sorted({(lo, start, hi - lo) for lo, hi, start, _ in seeds[split_side]})
            for first, second in combinations(ordinary_seeds, 2):
                for arm in _stitch_novel_window_pair(index, sequence[split_side], window_mate,
                                                      first, second, mismatch_limit):
                    for pair_score, pair_span, a, b in paired_candidates((arm,), (window_mate,)):
                        transcripts.append((pair_score, pair_span, (a, b) if split_side == 0 else (b, a)))

        if spliced_arms:
            splice_hits = [set(), set()]
            budget = [mismatch_limit, mismatch_limit]
            stitch_side = None
            if arm_budget_mate is not None:
                anchor_side, anchor = arm_budget_mate
                if anchor.contig == contig and anchor.reverse == (anchor_side == reverse_side):
                    stitch_side = 1 - anchor_side
                    budget[stitch_side] = max(0, mismatch_limit - anchor.mismatches)
            for (side, _), fragments in junction_pieces.items():
                for combine in product(*fragments):
                    hit = _legacy_annotated_arm(index, queries[side], contig, side == reverse_side,
                                                budget[side], combine)
                    if hit is None:
                        continue
                    splice_hits[side].add(hit)
                    span = hit.end - hit.start
                    score = _placement_score(hit) + _genomic_span_penalty(span)
                    transcripts.append((score, span, (hit, None) if side == 0 else (None, hit)))
            if stitch_side is not None:
                if len(anchor.blocks) == 1:
                    linear_seeds = [(offset, start, end - offset) for offset, end, start, _ in seeds[stitch_side]]
                    for first, second in product(linear_seeds, repeat=2):
                        splice_hits[stitch_side].update(_stitch_novel_window_pair(
                            index, sequence[stitch_side], anchor, first, second, budget[stitch_side]))
                window_hits[1 - stitch_side].add(anchor)
            for side in (0, 1):
                other = window_hits[1 - side] | splice_hits[1 - side]
                for score, span, a, b in paired_candidates(splice_hits[side], other, max_gap=max_mate_gap,
                                                            max_mismatches=mismatch_limit):
                    transcripts.append((score, span, (a, b) if side == 0 else (b, a)))
        if require_spliced_mate_coverage and not chimeric_alternates:
            transcripts = [entry for entry in transcripts if all(
                hit is None or _passes_spliced_mate_coverage(hit, size)
                for hit, size in zip(entry[2], sizes, strict=True))]
        if chimeric_alternates:
            return tuple((score, span, window, hits) for score, span, hits in
                         sorted(dict.fromkeys(transcripts), key=lambda entry: (-entry[0], entry[1])))
        if transcripts:
            best = min(transcripts, key=lambda entry: (-entry[0], entry[1]))
            if include_secondary:
                seen = set()
                for score, span, hits in sorted(transcripts, key=lambda entry: (-entry[0], entry[1])):
                    if score < best[0] - 1:
                        break
                    key = tuple((h.contig, h.start, h.reverse, h.cigar) if h else None for h in hits)
                    if key not in seen:
                        seen.add(key)
                        ordered.append((score, span, window, hits))
            else:
                score, span, hits = best
                ordered.append((score, span, window, hits))

    return sorted(ordered, key=lambda entry: (-entry[0], entry[1], entry[2]))


def _competing_stitched_expression_pairs(index, reads, selected, maximum, *, require_retained=False):
    """Compare a provisional expression pair to retained, jointly stitched transcripts."""
    fallback = ([], 0) if require_retained else (selected, 0)
    previous = selected[0]
    mates = previous[2:]
    if any(hit.gap_cigar for hit in mates):
        return fallback
    if not require_retained and not (any(hit.clip_left or hit.clip_right for hit in mates)
                                     or all(len(hit.blocks) > 1 for hit in mates)):
        return fallback
    # The previous pair remains reportable within outFilterMultimapScoreRange.
    # Replace it only when the complete window excludes it from that range.
    ranked = _legacy_window_transcripts(index, reads, maximum, spliced_arms=True,
                                        include_secondary=True, stitch_retained=True)
    if not ranked or (not require_retained and ranked[0][0] <= previous[0] + 1):
        return fallback
    best = ranked[0][0]
    by_window = defaultdict(dict)
    floor = int(0.66 * sum(map(len, reads)))
    for score, span, window, hits in ranked:
        if score < best - 1:
            break
        if not all(hits):
            return fallback
        first, second = hits
        edits = first.mismatches + second.mismatches
        if edits > maximum:
            continue
        if require_retained:
            aligned = sum(length for hit in hits for op, length in hit.cigar if op == 0)
            if score < floor or aligned - edits < floor:
                continue
        key = first.contig, first.blocks, first.cigar, second.blocks, second.cigar, first.reverse
        by_window[window].setdefault(key, (score, span, first, second))
    if not by_window:
        return fallback
    if sum(map(len, by_window.values())) > 10:
        return [], 0
    ordered = []
    for window, pairs in sorted(by_window.items()):
        ordered.extend(_order_window_pairs(index, reads, window, pairs.values()))
    primary = min(range(len(ordered)), key=lambda i: (-ordered[i][0], ordered[i][1]))
    return _order_competing_window_ties(index, reads, ordered, primary)


def _expression_short_linear_window(index, sequence, hits, maximum):
    """Apply the score filter when the selected linear ends share the retained window."""
    if any(h.gap_cost or len(h.blocks) != 1 for h in hits):
        return False
    if not any(h.clip_left if h.reverse else h.clip_right for h in hits):
        return False
    transcripts = _legacy_window_transcripts(index, sequence, maximum)
    if not transcripts:
        return False
    score, _, _, pair = transcripts[0]
    if score >= int(0.66 * sum(map(len, sequence))):
        return False
    def diagonal(hit):
        return hit.contig, hit.reverse, hit.start - hit.clip_left
    return all(full is not None and diagonal(short) == diagonal(full)
               for short, full in zip(hits, pair, strict=True))


def _rescue_expression_contiguous_window(index, sequence, placements, maximum, short_clip):
    """Extend retained STAR seeds to recover a missing ordinary mate."""
    fully_overlapping = sequence[0] == sequence[1].translate(_REVERSE_BASES)[::-1]
    if not fully_overlapping and not any(
            len(h.blocks) == 1 and not (h.gap_cost or h.clip_left or h.clip_right)
            for hits in placements for h in hits):
        return [], 0
    windows = _legacy_window_transcripts(index, sequence, maximum)
    if not windows:
        return [], 0
    score, span, _, hits = windows[0]
    minimum = int(0.66 * sum(map(len, sequence)))
    if score < minimum or (len(windows) > 1 and score - windows[1][0] <= 1):
        return [], 0
    if any(h is None or h.gap_cost or len(h.blocks) != 1 for h in hits):
        return [], 0
    clips = sorted(h.clip_left + h.clip_right for h in hits)
    if clips[1] and (clips[0] or clips[1] > short_clip or any(h.mismatches for h in hits)):
        return [], 0
    prior_count = sum(hit in prior for hit, prior in zip(hits, placements, strict=True))
    if prior_count != 1 and not (fully_overlapping and prior_count == 0 and hits[0].blocks == hits[1].blocks):
        return [], 0
    candidates = paired_candidates((hits[0],), (hits[1],), max_mismatches=maximum, index=index)
    if not candidates or candidates[0][:2] != (score, span):
        return [], 0
    return candidates, 0


def _window_query_extent(hits, lengths):
    # STAR ranks windows on read 1 followed by the reverse complement of read 2.
    width = sum(lengths)
    parts = []
    for side, hit in enumerate(hits):
        if hit is None:
            continue
        first, last = _raw_chimeric_bounds(hit, lengths[side])
        if side:
            first, last = width - last, width - first
        parts.append((first, last))
    return parts[0][0], parts[-1][1]


def _complete_multimapping_pair(windows, lengths, mismatch_limit, *, allow_splicing=False, uncalled=0):
    """Recover STAR's unmapped type 3 for competing full-length ordinary pairs."""
    if len(windows) < 2:
        return None
    best = windows[0][0]
    loci = set()
    best_edits = None
    for score, _, _, hits in windows:
        if score < best - 1:
            break
        for hit, width in zip(hits, lengths, strict=True):
            if hit is None:
                return None
            if hit.cigar != ((0, width),):
                if not allow_splicing or any(op not in (0, 3) for op, _ in hit.cigar):
                    return None
                if sum(size for op, size in hit.cigar if op == 0) != width:
                    return None
        edits = sum(hit.mismatches for hit in hits)
        if edits > mismatch_limit or (score == best and best_edits is not None and edits != best_edits):
            return None
        if score == best:
            best_edits = edits
        loci.add(tuple((hit.contig, hit.start, hit.reverse) for hit in hits))
    if len(loci) > 1 and best - uncalled >= int(0.66 * sum(lengths)):
        return best - uncalled, best_edits
    return None


def _retained_chain_multimapping_score(index, reads, ordered, retained):
    """Recover the ordinary score of competing full-length annotated seed chains."""
    if not ordered:
        return None
    lengths = tuple(map(len, reads))
    candidates = set()
    for _, _, window, mates in ordered:
        if not all(mates):
            continue
        anchors = [[], []]
        junctions = [set(), set()]
        for query, position, width, side, junction, anchor in retained.get(window, ()):
            if not anchor:
                continue
            offset = lengths[1 - side] + 1 if mates[side].reverse else 0
            anchors[side].append((query - offset, position, width, junction, anchor))
            if junction is not None:
                junctions[side].add(junction)
        if max(map(len, junctions)) < 2:
            continue
        contig = mates[0].contig
        queries = tuple((read.translate(_REVERSE_BASES)[::-1] if mate.reverse else read).translate(_ENCODE)
                        for read, mate in zip(reads, mates, strict=True))
        paths = []
        for side, mate in enumerate(mates):
            linear = mate.start - mate.clip_left if len(mate.blocks) == 1 else None
            paths.append(_annotated_window_anchor_paths(
                index, queries[side], contig, mate.reverse, anchors[side], linear))
        for left, right in product(*paths):
            if max(len(left.blocks), len(right.blocks)) < 3 or left.mismatches or right.mismatches:
                continue
            a, b = _extend_annotated_window_pair(index, queries, left, right, 0, left.reverse)
            if any(hit.clip_left or hit.clip_right or hit.mismatches for hit in (a, b)):
                continue
            for score, span, first, second in paired_candidates((a,), (b,), index=index, max_mismatches=0):
                if score > ordered[0][0]:
                    candidates.add((score, span, window, (first, second)))
    ranked = sorted(candidates, key=lambda row: (-row[0], row[1], row[2]))
    return _complete_multimapping_pair(ranked, lengths, 0, allow_splicing=True)


def _short_gap_pairs_from_retained_window(index, reads, mate_side, mate, seeds, maximum_gap, maximum_edits, *, gap_op=1, minimum_seed=14, allow_clipping=False):
    side = 1 - mate_side
    mate_offset = len(reads[side]) + 1 if mate.reverse else 0
    if not any(arm == mate_side and junction is None and anchor and position - (query - mate_offset) == mate.start
               for query, position, _, arm, junction, anchor in seeds):
        return []
    offset = len(reads[mate_side]) + 1 if not mate.reverse else 0
    anchors = {(mate.contig, not mate.reverse): [(query - offset, position, width)
               for query, position, width, arm, junction, anchor in seeds
               if arm == side and junction is None and (anchor or width >= 14)]}
    extend = index.anchored_deletion_placements if gap_op == 2 else index.anchored_insertion_placements
    hits = extend(reads[side], anchors, mate, maximum_gap, maximum_edits - mate.mismatches,
                  minimum_seed=minimum_seed)
    eligible = hits if allow_clipping else tuple(hit for hit in hits if not (hit.clip_left or hit.clip_right))
    first, second = ((mate,), eligible) if mate_side == 0 else (eligible, (mate,))
    return paired_candidates(first, second, max_mismatches=maximum_edits)


def _retained_same_window_insertion_cuts(index, reads, mate_side, mate, maximum_gap, maximum_edits):
    """Extend each retained prefix independently across the next insertion seed."""
    if mate.mismatches or mate.cigar != ((0, len(reads[mate_side])),):
        return []
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return []
    side = 1 - mate_side
    strand = mate.reverse != bool(mate_side)
    rank = windows.get((mate.contig, strand), {}).get(mate.start >> _WINDOW_BITS)
    seeds = retained.get(rank, ())
    mate_offset = len(reads[side]) + 1 if mate.reverse else 0
    if not any(arm == mate_side and junction is None and anchor and position - (query - mate_offset) == mate.start
               for query, position, _, arm, junction, anchor in seeds):
        return []
    offset = len(reads[mate_side]) + 1 if not mate.reverse else 0
    diagonals = defaultdict(list)
    for query, position, width, arm, junction, anchor in seeds:
        if arm == side and junction is None and anchor and width >= 14:
            start = query - offset
            diagonals[position - start].append((start, position, width))
    choices = {}
    for diagonal, prefixes in diagonals.items():
        # Two separate prefix fragments can leave different valid insertion boundaries.
        if not any(a[0] + a[2] <= b[0] for a, b in combinations(sorted(prefixes), 2)):
            continue
        for gap in range(1, maximum_gap + 1):
            following = diagonals.get(diagonal - gap)
            if not following:
                continue
            for prefix in prefixes:
                anchors = {(mate.contig, not mate.reverse): [prefix, *following]}
                hits = index.anchored_insertion_placements(reads[side], anchors, mate, gap, maximum_edits)
                first, second = ((mate,), hits) if mate_side == 0 else (hits, (mate,))
                for candidate in paired_candidates(first, second, max_mismatches=maximum_edits):
                    choices[candidate] = None
    best = max((choice[0] for choice in choices), default=0)
    return [choice for choice in choices if choice[0] >= best - 1]


def _retained_same_window_insertion_competes(index, reads, pair, maximum_gap, maximum_edits):
    for side, inserted in enumerate(pair[2:]):
        if tuple(op for op, _ in inserted.cigar) != (0, 1, 0):
            continue
        mate = pair[3 - side]
        options = _retained_same_window_insertion_cuts(index, reads, 1 - side, mate, maximum_gap, maximum_edits)
        matching = [choice for choice in options if choice[2 + side].blocks == inserted.blocks]
        if pair in matching and len(matching) > 1:
            score, _, first, second = max(matching, key=lambda choice: choice[0])
            return score, first.mismatches + second.mismatches
    return None


def _retained_clipped_expression_insertion_cuts(index, reads, pair, maximum_gap, maximum_edits):
    for side, clipped in enumerate(pair[2:]):
        if len(clipped.blocks) != 1 or clipped.gap_cost or not (bool(clipped.clip_left) != bool(clipped.clip_right)):
            continue
        mate = pair[3 - side]
        options = _retained_same_window_insertion_cuts(index, reads, 1 - side, mate, maximum_gap, maximum_edits)
        full = []
        for candidate in options:
            hit = candidate[2 + side]
            if (not (hit.clip_left or hit.clip_right) and candidate[0] > pair[0] + 1
                    and (hit.end == clipped.end if clipped.clip_left else hit.start == clipped.start)):
                full.append(candidate)
        if 1 < len(full) <= 10 and len({candidate[2 + side].blocks for candidate in full}) == 1:
            primary = min(range(len(full)), key=lambda i: (-full[i][0], full[i][1]))
            return full, primary
    return [], 0


def _retained_exact_insertion_multimappers(index, reads, placements, maximum_gap):
    """Rank full ordinary short insertions from exact mate anchors across retained windows."""
    mates = tuple(tuple(hit for hit in hits if not hit.mismatches and hit.cigar == ((0, len(read)),))
                  for read, hits in zip(reads, placements, strict=True))
    if sum(map(len, mates)) < 2:
        return [], 0
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return [], 0
    by_window = defaultdict(set)
    for mate_side, hits in enumerate(mates):
        for mate in hits:
            strand = mate.reverse != bool(mate_side)
            rank = windows.get((mate.contig, strand), {}).get(mate.start >> _WINDOW_BITS)
            choices = _short_gap_pairs_from_retained_window(index, reads, mate_side, mate, retained.get(rank, ()),
                                                            maximum_gap, 0)
            if choices:
                by_window[rank].update(choices)
    best_score = max((pair[0] for choices in by_window.values() for pair in choices), default=0)
    ranked = []
    for rank, choices in sorted(by_window.items()):
        eligible = sorted((pair for pair in choices if pair[0] >= best_score - 1),
                          key=lambda pair: (-pair[0], pair[1], _stable_placement_order(pair[2]), _stable_placement_order(pair[3])))
        for _, tied in groupby(eligible, key=lambda pair: pair[:2]):
            ranked.extend(_order_by_retained_anchors(reads, list(tied), retained[rank]))
    if len(ranked) < 2:
        return [], 0
    primary = min(range(len(ranked)), key=lambda i: (-ranked[i][0], ranked[i][1]))
    return ranked, primary


def _retained_short_gap_pairs(index, reads, pair, placements, maximum_gap, maximum_edits, *, gap_op=1):
    """Find competing retained placements for a complete pair with one short gap."""
    gapped = [side for side, hit in enumerate(pair[2:]) if tuple(op for op, _ in hit.cigar) == (0, gap_op, 0)]
    if len(gapped) != 1:
        return [], 0
    side, = gapped
    mate_side = 1 - side
    previous = pair[2 + mate_side]
    full_cigar = ((0, len(reads[mate_side])),)
    if previous.cigar != full_cigar:
        return [], 0
    mates = tuple(hit for hit in placements[mate_side] if hit != previous and hit.cigar == full_cigar
                  and hit.mismatches <= maximum_edits)
    if not mates:
        return [], 0
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return [], 0

    def window(hit):
        return windows.get((hit.contig, hit.reverse != bool(mate_side)), {}).get(hit.start >> _WINDOW_BITS)

    original_window = window(previous)
    if original_window is None:
        return [], 0
    by_window = {original_window: {pair}}
    for mate in mates:
        rank = window(mate)
        if rank is None or (gap_op == 1 and rank == original_window):
            continue
        choices = _short_gap_pairs_from_retained_window(index, reads, mate_side, mate, retained.get(rank, ()),
                                                        maximum_gap, maximum_edits, gap_op=gap_op)
        if choices:
            by_window.setdefault(rank, set()).update(choices)
    return _rank_retained_short_gap_pairs(index, reads, by_window, retained, use_anchor_order=(gap_op == 2))


def _rank_retained_short_gap_pairs(index, reads, by_window, retained, *, use_anchor_order):
    if sum(map(len, by_window.values())) < 2:
        return [], 0
    best_score = max(choice[0] for choices in by_window.values() for choice in choices)
    alternatives = []
    for rank, choices in sorted(by_window.items()):
        eligible = (choice for choice in choices if choice[0] >= best_score - 1)
        ordered = _order_window_pairs(index, reads, rank, eligible)
        if use_anchor_order:
            for _, tied in groupby(ordered, key=lambda choice: choice[:2]):
                alternatives.extend(_order_by_retained_anchors(reads, list(tied), retained.get(rank, ())))
        else:
            alternatives.extend(ordered)
    if len(alternatives) < 2:
        return [], 0
    primary = min(range(len(alternatives)), key=lambda i: (-alternatives[i][0], alternatives[i][1]))
    return alternatives, primary


def _retained_short_gap_multimappers(index, reads, placements, maximum_gap, maximum_edits, *,
                                     gap_op, minimum_seed=14, allow_clipping=False):
    """Recover competing short gaps from mates anchored in their retained windows."""
    mates = tuple(tuple(hit for hit in hits if hit.cigar == ((0, len(read)),) and hit.mismatches <= maximum_edits)
                  for read, hits in zip(reads, placements, strict=True))
    if not 1 < sum(map(len, mates)) <= 10:
        return [], 0
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return [], 0
    by_window = defaultdict(set)
    for mate_side, group in enumerate(mates):
        for mate in group:
            strand = mate.reverse != bool(mate_side)
            rank = windows.get((mate.contig, strand), {}).get(mate.start >> _WINDOW_BITS)
            choices = _short_gap_pairs_from_retained_window(index, reads, mate_side, mate, retained.get(rank, ()),
                                                            maximum_gap, maximum_edits, gap_op=gap_op,
                                                            minimum_seed=minimum_seed, allow_clipping=allow_clipping)
            if choices:
                by_window[rank].update(choices)
    selected, primary = _rank_retained_short_gap_pairs(index, reads, by_window, retained, use_anchor_order=True)
    if selected and selected[primary][0] < int(0.66 * sum(map(len, reads))):
        return [], 0
    return selected, primary


def _competing_retained_insertion(index, reads, pair, initial_limit, mismatch_limit):
    """Recover the ordinary pair score and edit count for tied seed-supported insertion cuts."""
    for side, hit in enumerate(pair[2:]):
        cigar = hit.cigar
        if len(cigar) != 3 or tuple(op for op, _ in cigar) != (0, 1, 0):
            continue
        (_, chosen), (_, gap), _ = cigar
        if gap <= initial_limit:
            continue
        windows, pieces = _rescue_seed_windows(index, reads)
        window = windows.get((hit.contig, hit.reverse != bool(side)), {}).get(hit.start >> _WINDOW_BITS)
        read_offset = len(reads[1 - side]) + 1 if hit.reverse else 0
        ends, starts = set(), set()
        for q, position, width, arm, junction, _ in (pieces or {}).get(window, ()):
            if arm != side or junction is not None:
                continue
            begin = q - read_offset
            diagonal = position - begin
            if diagonal == hit.start:
                ends.add(begin + width)
            if diagonal == hit.start - gap:
                starts.add((begin, begin + width))
        read = reads[side]
        query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE)
        origin = index.chromosome_offsets[hit.contig]
        target = index.genome[origin + hit.start:origin + hit.end]

        @cache
        def edits(cut):
            return _bounded_mismatches(query[:cut] + query[cut + gap:], target, len(query))

        cuts = set()
        for end in ends:
            for begin, stop in starts:
                if stop <= max(begin, end + gap):
                    continue
                cut = min(range(end, max(end, begin - gap) + 1), key=edits)
                if edits(cut) == edits(chosen):
                    cuts.add(cut)
        if len(cuts) <= 1:
            continue
        score = pair[0]
        mate = pair[3 - side]
        # The other end was extended from its retained seed in STAR. A
        # terminal extension can add a mismatch without improving its score.
        windows = _legacy_window_transcripts(index, reads, mismatch_limit, include_secondary=True)
        for _, _, _, placements in windows:
            retained = placements[1 - side]
            if retained is None or retained.contig != mate.contig or retained.reverse != mate.reverse:
                continue
            if (len(retained.blocks) != 1 or retained.gap_cost
                    or retained.start - retained.clip_left != mate.start - mate.clip_left):
                continue
            ends = ((hit,), (retained,)) if side == 0 else ((retained,), (hit,))
            ranked = paired_candidates(*ends, index=index, max_mismatches=mismatch_limit)
            if ranked and ranked[0][0] == score:
                return score, hit.mismatches + retained.mismatches
        return score, hit.mismatches + mate.mismatches
    return None


def _ordinary_filter_reason(index, sequence, score, hits, maximum, count, max_multi):
    """Apply ReadAlign::mappedFilter to the best retained ordinary transcript."""
    width = sum(map(len, sequence))
    minimum = int(0.66 * width)
    if score < minimum:
        return "1"
    aligned = edits = unknown = 0
    for read, hit in zip(sequence, hits, strict=True):
        if hit is None:
            continue
        aligned += sum(size for op, size in hit.cigar if op in (0, 7, 8))
        edits += hit.mismatches
        if b"N" in read:
            unknown += _neutral_query_bases(read, hit)
        unknown += _neutral_reference_bases(index, read, hit)
    if aligned - edits - unknown < minimum:
        return "1"
    if edits > min(maximum, width) or edits > 0.3 * aligned:
        return "2"
    if count > max_multi:
        return "3"
    return None


def _finish_unpaired_window(bam, index, name, reads, sequence, maximum, max_indel):
    """Resolve the final Within-BAM fallback after chimeric search has failed."""
    ranked = _legacy_window_transcripts(
        index, sequence, maximum, spliced_arms=True, include_secondary=True,
        stitch_retained=True, retained_indels=max_indel, stitch_limits=_CHIMERIC_STITCH_MISMATCHES)
    # stitchPieces clears nW when no transcript improves the zero-score
    # initial alignment. Its mismatch count is also reset.
    if not ranked or ranked[0][0] <= 0:
        _write_unmapped_pair(bam, index, name, reads, 0, 0, "0")
        return None
    score, span, _, hits = ranked[0]
    edits = sum(hit.mismatches for hit in hits if hit is not None)
    count = sum(candidate[0] >= score - 1 for candidate in ranked)
    reason = _ordinary_filter_reason(index, sequence, score, hits, maximum, count, 1)
    if reason is not None:
        _write_unmapped_pair(bam, index, name, reads, max(0, score), edits, reason)
        return None
    if all(hits):
        return score, span, *hits
    # Only one mate mapped in the best transcript. The unmapped end has
    # no own coordinates, but its next-reference fields describe the mate.
    for side, read in enumerate(reads):
        row = _alignment_row(index, bam.header, name, read, hits[side], hits[1 - side],
                             side, standard_chimeric=True, first_read=reads[0])
        if hits[side] is None:
            row.reference_id = row.reference_start = -1
            row.set_tags((("NH", 0), ("HI", 0), ("AS", score), ("nM", edits), ("uT", "4", "A")))
        else:
            row.set_tag("AS", score)
            row.set_tag("nM", edits)
        bam.write(row)
    return None


def _write_unmapped_pair(bam, index, name, reads, score, edits, reason):
    for side, read in enumerate(reads):
        row = _alignment_row(index, bam.header, name, read, None, None, side, first_read=reads[0])
        row.set_tags((("NH", 0), ("HI", 0), ("AS", score), ("nM", edits), ("uT", reason, "A")))
        bam.write(row)


def _possible_short_gap_in_window(hit, width, seeds):
    end = width - hit.clip_right
    diagonal = hit.start - hit.clip_left
    return any(0 < abs(position - offset - diagonal) < _INTRON_MIN and length >= 14
               and ((offset + length <= hit.clip_left and position < hit.start)
                    or (offset >= end and position >= hit.end))
               for offset, position, length in seeds)


@dataclass(slots=True, frozen=True)
class _RetainedGapChain:
    start: int
    stop: int
    read_stop: int
    mismatches: int
    gap_penalty: int
    inserted: int
    cigar: tuple[tuple[int, int], ...] = ()


def _retained_short_gap_chain(index, query, origin, seeds, maximum_gap):
    """Score a short-gap chain from a read's retained genomic pieces."""
    if len(seeds) < 2 or seeds[0][0] != 0:
        return None
    current = edits = gap_penalty = inserted = 0
    cigar = []
    for first, second in pairwise(seeds):
        lo, hi, diagonal = first
        next_lo, next_hi, next_diagonal = second
        gap = next_diagonal - diagonal
        if (not 0 < abs(gap) <= maximum_gap or next_lo <= lo or next_hi <= hi
                or next_hi + next_diagonal <= hi + diagonal):
            return None
        insertion = max(0, -gap)
        begin, end = ((hi, max(hi, next_lo - insertion) + 1) if insertion else (current + 1, next_hi))
        choices = []
        for cut in range(max(current + 1, begin), min(end, next_hi - insertion)):
            left = index.genome[origin + diagonal + current:origin + diagonal + cut]
            right = index.genome[origin + next_diagonal + cut + insertion:origin + next_diagonal + next_hi]
            left_edits = _bounded_mismatches(query[current:cut], left, len(query))
            right_edits = _bounded_mismatches(query[cut + insertion:next_hi], right, len(query))
            choices.append((left_edits + right_edits, cut, left_edits))
        if not choices:
            return None
        _, cut, left_edits = min(choices)
        edits += left_edits
        cigar.extend(((0, cut - current), (1 if insertion else 2, abs(gap))))
        current = cut + insertion
        inserted += insertion
        gap_penalty += 2 + 2 * abs(gap)
    _, end, diagonal = seeds[-1]
    edits += _bounded_mismatches(query[current:end], index.genome[origin + diagonal + current:origin + diagonal + end],
                                 len(query))
    cigar.append((0, end - current))
    return _RetainedGapChain(seeds[0][2], end + diagonal, end, edits, gap_penalty, inserted, tuple(cigar))


def _retained_mixed_gap_pair(index, reads, maximum_gap, maximum_edits, *, chim_segment=0):
    """Pair a complete mixed insertion/deletion chain within its retained window."""
    if any(read.translate(None, _BASES) for read in reads):
        return [], 0
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return [], 0
    lengths = tuple(map(len, reads))
    width = sum(lengths)
    floor = int(0.66 * width)
    placements = set()
    for (contig, reverse), bins in windows.items():
        left = int(reverse)
        right = 1 - left
        origin = index.chromosome_offsets[contig]
        queries = tuple((read.translate(_REVERSE_BASES)[::-1] if side == right else read).translate(_ENCODE)
                        for side, read in enumerate(reads))
        for window in set(bins.values()):
            pieces = [set(), set()]
            for query_pos, position, size, side, junction, _ in retained[window]:
                offset = query_pos - (lengths[left] + 1 if side == right else 0)
                if junction is None and 0 <= offset <= lengths[side] - size and position >= offset:
                    pieces[side].add((offset, offset + size, position - offset))
            seeds = tuple(sorted(group) for group in pieces)
            mixed = []
            for side, group in enumerate(seeds):
                shifts = {second[2] - first[2] for first, second in pairwise(group)}
                if shifts and min(shifts) < 0 < max(shifts):
                    mixed.append(side)
            if not mixed or not all(seeds):
                continue
            chains = tuple(_retained_short_gap_chain(index, query, origin, group, maximum_gap)
                           for query, group in zip(queries, seeds, strict=True))
            full = []
            for side, chain in enumerate(chains):
                hit = None
                if chain is not None and chain.read_stop == lengths[side] and chain.mismatches <= maximum_edits:
                    # STAR scores deletions against read length. StarPlacement stores reference span.
                    cost = chain.gap_penalty + sum(size for op, size in chain.cigar if op == 2)
                    hit = StarPlacement(contig, ((chain.start, chain.stop),), side == right,
                                        mismatches=chain.mismatches, gap_cost=cost, gap_cigar=chain.cigar)
                full.append(hit)
            for side in mixed:
                anchor = full[side]
                if anchor is None:
                    continue
                partner = 1 - side
                budget = maximum_edits - anchor.mismatches
                other = {full[partner]} if full[partner] is not None else set()
                for lo, hi, diagonal in seeds[partner]:
                    hit = StarPlacement(contig, ((lo + diagonal, hi + diagonal),), partner == right,
                                        clip_left=lo, clip_right=lengths[partner] - hi)
                    # Extend the mate-facing end before spending the rest of the pair's budget.
                    inward = partner == right
                    hit = _extend_retained_splice_end(index, queries[partner], hit, inward, budget)
                    hit = _extend_retained_splice_end(index, queries[partner], hit, not inward,
                                                     budget - hit.mismatches)
                    other.add(hit)
                first, second = (other, (anchor,)) if side else ((anchor,), other)
                placements.update(paired_candidates(first, second, max_mismatches=maximum_edits, index=index))
    ordered = sorted(placements, key=lambda item: (-item[0], item[1]))
    if not ordered or ordered[0][0] < floor or (len(ordered) > 1 and ordered[1][0] >= ordered[0][0] - 1):
        return [], 0
    if chim_segment:
        start, stop = _window_query_extent(ordered[0][2:], lengths)
        if start >= chim_segment or width - stop >= chim_segment:
            return [], 0
    return ordered[:1], 0


def _retained_short_gap_pair(index, reads, windows, retained, ranked, maximum, maximum_gap, minimum, gap, scoring):
    """Recover the ordinary filter score when both unmapped ends contain retained short gaps."""
    if not ranked or not maximum_gap or any(read.translate(None, _BASES) for read in reads):
        return None
    lengths = tuple(map(len, reads))
    width = sum(lengths)
    floor = int(0.66 * width)
    candidates = set()
    orientations = tuple((read.translate(_ENCODE), read.translate(_REVERSE_BASES)[::-1].translate(_ENCODE))
                         for read in reads)
    for (contig, reverse), bins in windows.items():
        left = int(reverse)
        right = 1 - left
        origin = index.chromosome_offsets[contig]
        contig_end = origin + index.lengths[contig]
        queries = orientations[0][left], orientations[1][right]
        for window in set(bins.values()):
            seeds = [set(), set()]
            for query, position, size, side, junction, _ in retained[window]:
                offset = query - (lengths[left] + 1 if side == right else 0)
                if junction is None and 0 <= offset <= lengths[side] - size and position >= offset:
                    seeds[side].add((offset, offset + size, position - offset))
            if min(map(len, seeds)) < 2:
                continue
            chains = [_retained_short_gap_chain(index, query, origin, sorted(group), maximum_gap)
                      for query, group in zip(queries, seeds, strict=True)]
            if any(chain is None for chain in chains):
                continue
            if chains[left].start > chains[right].start or chains[right].stop <= chains[left].start:
                continue
            edits = sum(chain.mismatches for chain in chains)
            if edits > maximum:
                continue
            ends = [chain.read_stop for chain in chains]
            for side in (left, right):
                position = origin + chains[side].stop
                target = index.genome[position:min(contig_end, position + lengths[side] - ends[side])]
                extension, additional = _extend_seed_end(queries[side][ends[side]:], target, maximum - edits)
                ends[side] += extension
                edits += additional
            span = chains[right].stop - chains[left].start + ends[right] - chains[right].read_stop
            matched = sum(ends) - sum(chain.inserted for chain in chains) - edits
            score = matched - edits - sum(chain.gap_penalty for chain in chains) + _genomic_span_penalty(span)
            start, stop = (lengths[0] - ends[0], width) if reverse else (0, lengths[0] + ends[1])
            candidates.add((score, edits, start, stop, contig, chains[0].start, chains[1].start))
    ordered = sorted(candidates, reverse=True)
    if not ordered:
        return None
    score, edits, start, stop, *_ = ordered[0]
    if not ranked[0][0] + 1 < score < floor or (len(ordered) > 1 and ordered[1][0] >= score - 1):
        return None
    chim_floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    for alternative, _, _, placements in ranked:
        lo, hi = _window_query_extent(placements, lengths)
        overlap = max(0, min(stop, hi) - max(start, lo))
        cross_mates = stop <= lengths[0] <= lo or hi <= lengths[0] <= start
        if (min(stop - start, hi - lo) > minimum + overlap + 1
                and (cross_mates or min(stop, hi) + gap >= max(start, lo))
                and score + alternative - overlap >= chim_floor):
            return None
    return score, edits


def _window_splice_orientation(index, placements):
    """Identify a shared canonical splice orientation in template order."""
    orientation = 0
    for side, hit in enumerate(placements):
        if hit is None:
            continue
        origin = index.chromosome_offsets[hit.contig]
        reverse = hit.reverse != bool(side)
        for (_, donor), (acceptor, _) in pairwise(hit.blocks):
            donor, acceptor = origin + donor, origin + acceptor
            motif = _MOTIF.get((index.genome[donor:donor + 2], index.genome[acceptor - 2:acceptor]))
            if motif is None:
                return 0
            direction = 1 if bool(motif % 2) != reverse else -1
            if orientation and orientation != direction:
                return 0
            orientation = direction
    return orientation


def _same_encompassing_diagonal(row, hit):
    """Compare a linear provisional mate with the retained exons in its window."""
    if (row.reference_id, row.is_reverse) != (hit.contig, hit.reverse):
        return False
    leading = row.cigartuples[0][1] if row.cigartuples[0][0] == 4 else 0
    diagonal = row.reference_start - leading
    query_start = hit.clip_left
    for start, stop in hit.blocks:
        if start - query_start == diagonal:
            return True
        query_start += stop - start
    return False


def _retained_encompassing_chimera(index, sequence, rows, maximum, minimum, scoring, max_indel):
    """Select an opposite mate from the winning transcripts of separate windows."""
    mapped = tuple(row for row in rows if not row.is_unmapped)
    spliced = [row for row in mapped if any(op == 3 for op, _ in row.cigartuples)]
    if len(spliced) != 1 or any(row.is_proper_pair for row in mapped):
        return None
    main_row = spliced[0]
    provisional = next((row for row in mapped if row.is_read2 != main_row.is_read2), None)
    if provisional is not None and (provisional.reference_id == main_row.reference_id
                                    or any(op not in (0, 4) for op, _ in provisional.cigartuples)):
        return None
    ranked = _legacy_window_transcripts(
        index, sequence, maximum, spliced_arms=True, stitch_retained=True,
        retained_indels=max_indel, stitch_limits=_CHIMERIC_STITCH_MISMATCHES)
    if not ranked:
        return None
    score, _, window, primary = ranked[0]
    side = int(main_row.is_read2)
    main = primary[side]
    width = sum(map(len, sequence))
    if (main is None or primary[1 - side] is not None or main.clip_left or main.clip_right
            or score >= int(0.66 * width) or (len(ranked) > 1 and ranked[1][0] >= score - 1)
            or (main.contig, main.start, main.reverse, main.cigar) != (
                main_row.reference_id, main_row.reference_start, main_row.is_reverse, tuple(main_row.cigartuples))):
        return None
    orientation = _window_splice_orientation(index, primary)
    _, retained = _rescue_seed_windows(index, sequence)
    if not orientation or retained is None or any(piece[3] != side for piece in retained[window]):
        return None

    chim_floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    candidates = []
    incompatible = False
    for other_score, _, _, other in ranked[1:]:
        combined_score = score + other_score
        if combined_score < chim_floor:
            break
        mate = other[1 - side]
        if mate is None:
            continue
        if other[side] is not None or mate.contig == main.contig:
            return None
        lo, hi = _raw_chimeric_bounds(mate, len(sequence[1 - side]))
        if hi - lo <= minimum + 1:
            continue
        direction = _window_splice_orientation(index, other)
        if direction == -orientation:
            if provisional is not None and _same_encompassing_diagonal(provisional, mate):
                incompatible = True
            continue
        if not direction and any(op == 3 for op, _ in mate.cigar):
            return None
        candidates.append((combined_score, mate))

    if not candidates:
        return (score, primary) if incompatible else None
    if len(candidates) > 1 and candidates[0][0] - candidates[1][0] <= scoring.separation:
        return None
    _, mate = candidates[0]
    return score, ((mate, main) if side else (main, mate))


def _short_encompassing_chimera(index, sequence, rows, mismatch_limit, minimum, scoring, max_indel):
    """Recover a short ordinary window which the old chimeric detector cannot extend."""
    spliced = tuple(any(op == 3 for op, _ in row.cigartuples) for row in rows)
    if rows[0].reference_id == rows[1].reference_id or any(row.is_proper_pair for row in rows) or not any(spliced):
        return None
    ranked = _legacy_window_transcripts(
        index, sequence, mismatch_limit, spliced_arms=True, stitch_retained=True,
        retained_indels=max_indel, stitch_limits=_CHIMERIC_STITCH_MISMATCHES)
    if not ranked:
        return None
    score, _, window, hits = ranked[0]
    width = sum(map(len, sequence))
    if all(hits):
        # The recursive search already examined short anchors and paired
        # fragments. A winning pair with no free outer end cannot start the
        # old detector, even when two single-end hits are individually strong.
        # Keep mappedFilter's short classification in that case.
        start, stop = _window_query_extent(hits, tuple(map(len, sequence)))
        if start < minimum and width - stop < minimum:
            reason = _ordinary_filter_reason(index, sequence, score, hits, mismatch_limit, 1, 1)
            if reason == "1":
                return score, sum(hit.mismatches for hit in hits)
        return None
    if score >= int(0.66 * width):
        return None
    side = int(hits[0] is None)
    main = hits[side]
    orientation = _window_splice_orientation(index, hits)
    if not orientation or main.clip_left or main.clip_right:
        return None

    reported = {(int(row.is_read2), row.reference_id, row.reference_start,
                 row.is_reverse, tuple(row.cigartuples)) for row in rows}

    def matches_reported(hits):
        return any((side, hit.contig, hit.start, hit.reverse, hit.cigar) in reported
                   for side, hit in enumerate(hits) if hit is not None)

    if not matches_reported(hits):
        return None
    _, retained = _rescue_seed_windows(index, sequence)
    if retained is None:
        return None
    mate_seeds = [piece for piece in retained[window] if piece[3] != side]
    # Every eligible seed is included in the first recursive scan. Running
    # it again with a smaller seed cutoff cannot discover a different pair.
    if not all(spliced):
        return None
    if mate_seeds:
        return None

    # A full main end overlaps any other transcript from that end in
    # its window. The other end needs its own seed to be a contender.
    chim_floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    conflicting = False
    for alternative_score, _, _, alternative in ranked[1:]:
        if score + alternative_score < chim_floor:
            break
        direction = _window_splice_orientation(index, alternative)
        if direction != -orientation:
            return None
        conflicting |= alternative[side] is None and matches_reported(alternative)
    return (score, main.mismatches) if conflicting else None


def _legacy_alignment_overlap(first, second):
    """Match read bases aligned to the same reference bases in either mate."""
    def segments(placement):
        query, genome = 0, placement.start
        for op, width in placement.cigar:
            if op == 0:
                yield query, query + width, genome - query
            if op in (0, 1, 4):
                query += width
            if op in (0, 2, 3):
                genome += width

    return sum(max(0, min(a_stop, b_stop) - max(a_start, b_start))
               for a, b in zip(first, second, strict=True)
               if a is not None and b is not None and (a.contig, a.reverse) == (b.contig, b.reverse)
               for a_start, a_stop, a_diagonal in segments(a)
               for b_start, b_stop, b_diagonal in segments(b)
               if a_diagonal == b_diagonal)


def _spliced_chimera_in_primary_window(index, reads, ranked, maximum, minimum, gap, scoring, max_indel):
    """Retain lower transcripts from the best window for legacy chimeric comparison."""
    lengths = tuple(map(len, reads))
    width = sum(lengths)
    score, _, window, primary = ranked[0]
    start, stop = _window_query_extent(primary, lengths)
    terminal_sides = {side for side, clip in enumerate((start, width - stop)) if clip >= minimum}
    _, retained = _rescue_seed_windows(index, reads)
    # The legacy detector compares every other retained transcript from
    # the main window. A linear arm can start at a genomic seed or at
    # either flank of an indexed junction, even if no splice is retained.
    if not retained or not any(piece[3] in terminal_sides for piece in retained.get(window, ())):
        return None

    local = _legacy_window_transcripts(
        index, reads, maximum, spliced_arms=True, stitch_retained=True, retained_indels=max_indel,
        linear_window=window, stitch_limits=_CHIMERIC_STITCH_MISMATCHES, chimeric_alternates=True)
    ordered = {window: local}
    for candidate in ranked[1:]:
        ordered.setdefault(candidate[2], (candidate,))

    orientation = _window_splice_orientation(index, primary)
    best_score = next_score = 0
    winner = None
    for candidate_window, alternatives in sorted(ordered.items()):
        for alternative_score, _, _, alternative in alternatives:
            if alternative == primary or _window_has_unstranded_splice(index, alternative):
                continue
            other_orientation = _window_splice_orientation(index, alternative)
            if orientation and other_orientation and orientation != other_orientation:
                continue
            lo, hi = _window_query_extent(alternative, lengths)
            overlap = max(0, min(stop, hi) - max(start, lo))
            across_mates = stop <= lengths[0] <= lo or hi <= lengths[0] <= start
            if min(stop - start, hi - lo) <= minimum + overlap + 1:
                continue
            if not across_mates and min(stop, hi) + gap < max(start, lo):
                continue
            joint_score = score + alternative_score - overlap
            is_same_alignment = (winner is not None and candidate_window == window
                                 and _legacy_alignment_overlap(alternative, winner[1]))
            if joint_score > best_score:
                if not is_same_alignment:
                    next_score = best_score
                best_score, winner = joint_score, (candidate_window, alternative)
            elif joint_score > next_score and not is_same_alignment:
                next_score = joint_score
    if (winner is None or winner[0] != window or best_score - next_score <= scoring.separation
            or best_score < max(scoring.minimum_score, width - scoring.maximum_drop)):
        return None
    alternative = winner[1]
    split_sides = [side for side in terminal_sides
                   if alternative[side] is not None and alternative[1 - side] is None]
    if len(split_sides) != 1:
        return None
    side = split_sides[0]
    extra = alternative[side]
    # A transcript without introns has no unstranded intron to reject.
    # Preserve the ordered same-strand jump check on the trimmed arms.
    arms = _trim_chimera_in_template_order(
        index, reads[side], side, primary[side], extra, scoring,
        same_contig_gap=_MAX_WINDOW_GAP, read_gap=gap, directional_gap=True)
    if arms is None:
        return None
    main, supplementary = arms
    mate = primary[1 - side]
    pairs = paired_candidates((main,), (mate,), index=index)
    if not pairs:
        return None
    # STAR scores the trimmed alignments again, including indexed junctions.
    supp_score = _placement_score(supplementary) + _genomic_span_penalty(supplementary.end - supplementary.start)
    return side, mate, main, supplementary, pairs[0][0], supp_score


def _retained_legacy_pair_decision(index, reads, rows, split, maximum, minimum, gap, scoring, max_indel):
    """Resolve an unpaired fallback from the retained ordinary window and its alternatives."""
    bare = (len(rows) == 2 and all(row.is_unmapped and not row.has_tag("uT") for row in rows))
    same_reference_split = (split and not any(row.is_proper_pair for row in rows)
                            and len({row.reference_id for row in rows if not row.is_unmapped}) == 1)
    local_split = same_reference_split and all(op in (0, 4) for row in split for op, _ in row.cigartuples)
    spliced_local_split = (same_reference_split and len(split) == 2 and split[0].is_reverse == split[1].is_reverse
                           and any(op == 3 for row in split for op, _ in row.cigartuples))
    undercovered_splice = any(not row.is_supplementary and not _passes_spliced_mate_coverage(
        row, len(reads[int(row.is_read2)])) for row in split)
    # A locally completed splice is not necessarily a retained transcript.
    # STAR checks each spliced mate before ranking windows, regardless of
    # whether the supplemental arm shares the primary chromosome.
    short_supplement = (
        not undercovered_splice and len(rows) == 3 and len(split) == 2
        and not any(row.is_proper_pair for row in rows)
        and any(row.is_supplementary and not _passes_spliced_mate_coverage(
            row, len(reads[int(row.is_read2)])) for row in split)
    )
    if not (bare or local_split or undercovered_splice or spliced_local_split or short_supplement):
        return None
    lengths = tuple(map(len, reads))
    width = sum(lengths)
    ranked = _legacy_window_transcripts(
        index, reads, maximum, spliced_arms=True, include_secondary=True, stitch_retained=True,
        retained_indels=max_indel, stitch_limits=_CHIMERIC_STITCH_MISMATCHES,
        linear_indexed_halves=undercovered_splice, retain_short_linear=short_supplement)
    if not ranked or not all(ranked[0][3]):
        return None
    score, span, window, hits = ranked[0]
    edits = sum(hit.mismatches for hit in hits)
    count = sum(entry[0] >= score - 1 for entry in ranked)
    reason = _ordinary_filter_reason(index, reads, score, hits, maximum, count, 1)
    too_short = reason == "1"
    short_linear = (bare and too_short and all(len(hit.blocks) == 1 and not hit.gap_cost
                    and (hit.clip_left or hit.clip_right) for hit in hits))
    start, stop = _window_query_extent(hits, lengths)
    terminal_room = start >= minimum or width - stop >= minimum
    splice_motif = _window_splice_orientation(index, hits)
    invalid_splice = not splice_motif and any(any(op == 3 for op, _ in hit.cigar) for hit in hits)
    if short_supplement:
        # Only replace a fallback whose primaries match a unique, valid pair.
        if reason is not None:
            return None
        primaries = {(int(row.is_read2), row.reference_id, row.reference_start, row.is_reverse, tuple(row.cigartuples))
                     for row in rows if not (row.is_supplementary or row.is_unmapped)}
        retained_pair = {(side, hit.contig, hit.start, hit.reverse, hit.cigar) for side, hit in enumerate(hits)}
        if not primaries or not primaries.issubset(retained_pair):
            return None
    if terminal_room and not invalid_splice:
        if bare or spliced_local_split:
            recovered = _spliced_chimera_in_primary_window(
                index, reads, ranked, maximum, minimum, gap, scoring, max_indel)
            if recovered is not None:
                return "chimeric", recovered
        if bare or undercovered_splice or short_supplement:
            recovered = _legacy_window_chimera(
                index, reads, maximum, minimum, gap, scoring, spliced_arms=True, stitch_retained=True,
                retained_indels=max_indel, same_contig_gap=_MAX_WINDOW_GAP, allow_annotated_read_gap=True,
                ordinary_candidate=ranked[0], retain_short_linear=short_supplement)
            if recovered is not None and recovered[2].contig != recovered[3].contig:
                return "chimeric", recovered
        chim_floor = max(scoring.minimum_score, width - scoring.maximum_drop)
        alternatives = ranked[1:]
        if short_linear:
            local = _legacy_window_transcripts(index, reads, maximum, include_secondary=True, linear_window=window)
            alternatives = (*alternatives, *local)
        for other_score, _, _, other in alternatives:
            lo, hi = _window_query_extent(other, lengths)
            overlap = max(0, min(stop, hi) - max(start, lo))
            across_mates = stop <= lengths[0] <= lo or hi <= lengths[0] <= start
            if (min(stop - start, hi - lo) > minimum + overlap + 1
                    and (across_mates or min(stop, hi) + gap >= max(start, lo))
                    and score + other_score - overlap >= chim_floor):
                return None
    if too_short:
        return ("unmapped", (score, edits, "1")) if invalid_splice or undercovered_splice or short_linear else None
    if reason is not None:
        return ("unmapped", (score, edits, reason)) if bare else None
    if bare and all(not (hit.clip_left or hit.clip_right) for hit in hits):
        return "paired", (score, span, *hits)
    if short_supplement:
        # No retained rival passed the joint score and read-gap tests.
        return "paired", (score, span, *hits)
    if not local_split or any(hit.contig != split[0].reference_id for hit in hits):
        return None
    if terminal_room and len(split) != 4:
        return None
    return "paired", (score, span, *hits)


def _legacy_short_pair(index, sequence, rows, anchors, mismatch_limit, minimum, gap, scoring, *, max_indel=0):
    """Return the original unmapped score and mismatch count for a short pair."""
    if scoring is None or scoring.max_segments != 2:
        return None
    split = [row for row in rows if row.has_tag("SA")]
    if len(rows) == 2 and not split and all(not row.is_unmapped for row in rows):
        return _short_encompassing_chimera(index, sequence, rows, mismatch_limit, minimum, scoring, max_indel)
    distant = any(x.is_read1 == y.is_read1 and (x.reference_id != y.reference_id
                  or abs(x.reference_start - y.reference_start) > _MAX_WINDOW_GAP)
                  for x in split for y in split)
    if not distant and sum(row.is_unmapped for row in rows) != 1:
        return None
    if any(row.cigartuples and any(op not in (0, 3, 4) for op, _ in row.cigartuples) for row in rows):
        return None
    spliced = any(row.cigartuples and any(op == 3 for op, _ in row.cigartuples) for row in rows)
    spliced_single = spliced and not split and len(rows) == 2
    if spliced and not spliced_single and (not distant or len({row.is_read1 for row in split}) != 2):
        return None
    windows = _legacy_window_transcripts(index, sequence, mismatch_limit, spliced_arms=spliced)
    if not windows:
        return None
    score, _, _, hits = windows[0]
    if not all(hits) or (len(windows) > 1 and score - windows[1][0] <= scoring.separation):
        return None
    lengths = tuple(map(len, sequence))
    width = sum(lengths)
    mismatches = sum(hit.mismatches for hit in hits)
    matched = sum(sum(stop - start for start, stop in hit.blocks) for hit in hits) - mismatches
    floor = int(0.66 * width)
    if score >= floor and matched >= floor:
        return None
    if any(_possible_short_gap_in_window(h, length, seeds.get((h.contig, h.reverse), ()))
           for h, length, seeds in zip(hits, lengths, anchors, strict=True)):
        return None
    if spliced_single:
        mapped = next(row for row in rows if not row.is_unmapped)
        side = int(mapped.is_read2)
        anchor, partner = hits[side], hits[1 - side]
        if ((anchor.contig, anchor.start, anchor.reverse, anchor.cigar)
                != (mapped.reference_id, mapped.reference_start, mapped.is_reverse, tuple(mapped.cigartuples))
                or not _is_exact_annotated_chimeric_mate(index, anchor)
                or partner.gap_cost or len(partner.blocks) != 1
                or not (partner.clip_left or partner.clip_right)):
            return None
    elif not distant and not (score < floor <= matched
                              and any(not (hit.clip_left or hit.clip_right) for hit in hits)):
        if len(rows) != 2 or split or not all(hit.clip_left or hit.clip_right for hit in hits):
            return None
        mapped = next(row for row in rows if not row.is_unmapped)
        side = int(mapped.is_read2)
        anchor = hits[side]
        if (mapped.cigartuples != [(0, lengths[side])]
                or (anchor.contig, anchor.start - anchor.clip_left, anchor.reverse)
                   != (mapped.reference_id, mapped.reference_start, mapped.is_reverse)):
            return None
    first, last = _window_query_extent(hits, lengths)
    chim_floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    orientation = _window_splice_orientation(index, hits) if spliced_single else 0
    for alternative, _, _, placements in windows[1:]:
        if orientation and _window_splice_orientation(index, placements) == -orientation:
            continue
        start, stop = _window_query_extent(placements, lengths)
        overlap = max(0, min(last, stop) - max(first, start))
        cross_mates = last <= lengths[0] <= start or stop <= lengths[0] <= first
        if (min(last - first, stop - start) > minimum + overlap + 1
                and (cross_mates or min(last, stop) + gap >= max(first, start))
                and score + alternative - overlap >= chim_floor):
            return None
    return score, mismatches


def _legacy_split_with_insertion(index, sequence, side, mate, maximum, minimum, scoring):
    """Recover an exact chimeric segment carrying one short insertion."""
    if (scoring is None or scoring.max_segments != 2 or mate.mismatches or mate.gap_cost
            or mate.clip_left or mate.clip_right or len(mate.blocks) != 1):
        return None
    read = sequence[side]
    width = len(read)
    reverse = read.translate(_REVERSE_BASES)[::-1]
    candidates = {}
    segment_min = max(minimum, scoring.overhang)
    for prefix in (True, False):
        terminal, _, _ = index.longest_seed(read if prefix else reverse)
        if not segment_min <= terminal <= width // 2:
            continue
        cut = terminal if prefix else width - terminal
        terminal_read, main_read = (read[:cut], read[cut:]) if prefix else (read[cut:], read[:cut])
        extras = index.exact_placements(terminal_read, max_suffixes=1)
        if len(extras) != 1:
            continue
        extra = extras[0]
        if extra.contig == mate.contig or len(extra.blocks) != 1:
            continue

        def pad(hit, begin, end):
            clip_left, clip_right = (width - end, begin) if hit.reverse else (begin, width - end)
            cigar = hit.gap_cigar
            if cigar:
                if clip_left:
                    cigar = ((4, clip_left),) + cigar
                if clip_right:
                    cigar += ((4, clip_right),)
            return replace(hit, clip_left=clip_left, clip_right=clip_right, gap_cigar=cigar)

        anchors, _ = index.indel_anchors((main_read, b""))
        for hit in index.one_indel_placements(main_read, maximum, anchors=anchors):
            if (hit.contig != mate.contig or hit.reverse == mate.reverse or len(hit.blocks) != 1
                    or len(hit.cigar) != 3 or hit.cigar[1][0] != 1):
                continue
            main, sig = (pad(hit, cut, width), pad(extra, 0, cut)) if prefix else (
                        pad(hit, 0, cut), pad(extra, cut, width))
            pairs = paired_candidates((mate,), (main,), max_mismatches=0)
            if not pairs:
                continue
            score = pairs[0][0]
            total = score + terminal + _genomic_span_penalty(terminal)
            if total >= max(scoring.minimum_score, sum(map(len, sequence)) - scoring.maximum_drop):
                candidates[(side, mate, main, sig)] = score
    if len(candidates) != 1:
        return None
    return next(iter(candidates.items()))


def _legacy_supplementary_insertion(index, sequence, mate_side, mismatch_limit, max_indel, minimum, scoring):
    """Stitch a short insertion on a back-jumping supplementary arm."""
    if scoring is None or scoring.max_segments != 2:
        return None
    ranked = _legacy_window_transcripts(index, sequence, mismatch_limit)
    if not ranked or not all(ranked[0][3]):
        return None
    score, _, _, placements = ranked[0]
    if len(ranked) > 1 and score - ranked[1][0] <= scoring.separation:
        return None
    mate = placements[mate_side]
    split_side = 1 - mate_side
    main = placements[split_side]
    if (mate.clip_left or mate.clip_right
            or any(h.mismatches or h.gap_cost or len(h.blocks) != 1 for h in placements)):
        return None
    if bool(main.clip_left) == bool(main.clip_right):
        return None
    read = sequence[split_side]
    width = len(read)
    clip = main.clip_left or main.clip_right
    segment_min = max(minimum, scoring.overhang)
    if min(clip, width - clip) < segment_min:
        return None

    prefix = bool(main.clip_left) != main.reverse
    start, end = (0, clip) if prefix else (width - clip, width)
    fragment = read[start:end]
    anchors = index.indel_anchors((fragment, b""))[0]
    acceptable = []
    for alt in index.one_indel_placements(fragment, max_indel, anchors=anchors):
        if alt.contig != main.contig or alt.reverse != main.reverse or len(alt.blocks) != 1:
            continue
        if len(alt.cigar) != 3 or alt.cigar[1][0] != 1:
            continue
        (_, leading), (_, insert), (_, trailing) = alt.cigar
        if min(leading, trailing) < segment_min:
            continue
        # The alternate arm jumps backwards in genomic alignment order.
        if (main.clip_left and alt.start < max(main.end, mate.end)
                or main.clip_right and alt.end > min(main.start, mate.start)):
            continue
        offset = alt.start
        seeds = anchors.get((alt.contig, alt.reverse), ())
        downstream = leading + insert
        if not (any(g - q == offset and min(q + n, leading) - q >= segment_min for q, g, n in seeds)
                and any(g - q == offset - insert and q + n - max(q, downstream) >= segment_min
                        for q, g, n in seeds)):
            continue
        extra_score = _placement_score(alt) + _genomic_span_penalty(alt.end - alt.start)
        if score + extra_score < max(scoring.minimum_score, sum(map(len, sequence)) - scoring.maximum_drop):
            continue
        missing_left, missing_right = (width - end, start) if alt.reverse else (start, width - end)
        cigar = ((4, missing_left),) + alt.cigar if missing_left else alt.cigar
        if missing_right:
            cigar += ((4, missing_right),)
        supplementary = replace(alt, clip_left=missing_left, clip_right=missing_right, gap_cigar=cigar)
        acceptable.append((split_side, mate, main, supplementary, score, extra_score))
    return acceptable[0] if len(acceptable) == 1 else None


def _reversed_novel_supplements(index, sequence, side, leading, maximum):
    """Stitch retained seeds on the strand opposite the paired primary arm."""
    windows, pieces = _rescue_seed_windows(index, sequence)
    if not pieces:
        return ()
    reverse = not leading.reverse
    forward_side = 1 - side if reverse else side
    bins = windows.get((leading.contig, bool(forward_side)), {})
    offset = len(sequence[forward_side]) + 1 if reverse else 0
    candidates = set()
    for window in set(bins.values()):
        seeds = sorted({(query - offset, position, width)
                        for query, position, width, seed_side, junction, _ in pieces.get(window, ())
                        if seed_side == side and junction is None and width >= 14
                        and 0 <= query - offset <= len(sequence[side]) - width})
        for first, second in combinations(seeds, 2):
            for hit in _stitch_novel_window_pair(index, sequence[side], leading, first, second, maximum):
                span = hit.end - hit.start
                pair = (None, hit) if side else (hit, None)
                candidates.add((_placement_score(hit) + _genomic_span_penalty(span), span, window, pair))
    return tuple(candidates)


def _retained_annotated_supplements(index, sequence, side, leading, reported=None):
    """Rebuild a supplement across consecutive indexed junctions in a retained window."""
    windows, retained = _rescue_seed_windows(index, sequence)
    if not retained:
        return ()
    read = sequence[side]
    contig = leading.contig if reported is None else reported.reference_id
    reverse = not leading.reverse if reported is None else reported.is_reverse
    forward_side = 1 - side if reverse else side
    bins = windows.get((contig, bool(forward_side)), {})
    offset = len(sequence[forward_side]) + 1 if reverse else 0
    query = (read.translate(_REVERSE_BASES)[::-1] if reverse else read).translate(_ENCODE)
    candidates = set()
    for window in set(bins.values()):
        seeds = [(q - offset, position, width, junction, anchor)
                 for q, position, width, seed_side, junction, anchor in retained[window] if seed_side == side
                 and junction is not None and anchor and 0 <= q - offset <= len(read) - width]
        if len({junction for _, _, _, junction, _ in seeds}) < 2:
            continue
        for hit in _annotated_window_anchor_paths(index, query, contig, reverse, seeds, None):
            if len(hit.blocks) < 3 or hit.mismatches:
                continue
            if reported is not None and (hit.start, hit.cigar) != (
                    reported.reference_start, tuple(reported.cigartuples)):
                continue
            span = hit.end - hit.start
            pair = (None, hit) if side else (hit, None)
            candidates.add((_placement_score(hit) + _genomic_span_penalty(span), span, window, pair))
    return tuple(candidates)


def _window_has_unstranded_splice(index, hits):
    """Detect the unstranded junction category in STAR's legacy chimeric filter."""
    for hit in hits:
        if hit is None:
            continue
        position = index.chromosome_offsets[hit.contig] + hit.start
        for op, width in hit.cigar:
            if op == 3:
                end = position + width
                strand = index.junction_strands.get((position, end))
                if strand == 0 or (strand is None and
                                   (index.genome[position:position + 2], index.genome[end - 2:end]) not in _MOTIF):
                    return True
            if op in (0, 2, 3, 7, 8):
                position += width
    return False


def _legacy_window_chimera(index, sequence, maximum, minimum, gap, scoring, *, split_side=None,
                           requires_short_pair=False, annotated_mate=None, short_seed_mate=None,
                           spliced_arms=False, arm_budget_mate=None, same_contig_gap=None,
                           reversed_novel=False, retained_chain=False, allow_annotated_read_gap=False,
                           reported_supplement=None, allow_insertion_mate=False, ordinary_candidate=None,
                           stitch_retained=False, retained_indels=0, ordinary_window_split=False, same_window_alternates=False,
                           legacy_pair_rejections=None, retain_short_linear=False):
    """Choose the winning complete pair and its legacy secondary window."""
    complete_short_windows = stitch_retained and short_seed_mate is not None
    ordered = _legacy_window_transcripts(index, sequence, maximum, annotated_mate=annotated_mate,
                                         short_seed_mate=short_seed_mate, short_seed_minimum=minimum, spliced_arms=spliced_arms,
                                         arm_budget_mate=arm_budget_mate, stitch_retained=stitch_retained,
                                         retained_indels=retained_indels, stitch_limits=_CHIMERIC_STITCH_MISMATCHES,
                                         short_splice_seeds=complete_short_windows, retain_short_linear=retain_short_linear,
                                         require_spliced_mate_coverage=not stitch_retained and (
                                             spliced_arms or annotated_mate is not None))
    if ordinary_candidate is not None:
        score, span, window, _ = ordinary_candidate
        previous = next((item for item in ordered if item[2] == window), None)
        if previous is None or (score, -span) > (previous[0], -previous[1]):
            ordered = (*tuple(item for item in ordered if item[2] != window), ordinary_candidate)
            ordered = tuple(sorted(ordered, key=lambda item: (-item[0], item[1], item[2])))
    if not ordered or scoring is None or scoring.max_segments != 2:
        return None
    score, _, _, primary = ordered[0]
    if requires_short_pair and score >= int(0.66 * sum(map(len, sequence))):
        return None
    if not all(primary):
        return None
    open_ended = [side for side, h in enumerate(primary) if max(h.clip_left, h.clip_right) >= minimum]
    if split_side is None:
        if len(open_ended) != 1:
            return None
        split_side = open_ended[0]
        mate = primary[1 - split_side]
        if not (requires_short_pair or stitch_retained) and (mate.clip_left or mate.clip_right):
            return None
    elif split_side not in open_ended:
        return None
    side = split_side
    leading, mate = primary[side], primary[1 - side]
    if (leading.gap_cost and not stitch_retained) or (not spliced_arms and len(leading.blocks) != 1):
        return None
    if arm_budget_mate is not None and (1 - side, mate) != arm_budget_mate:
        return None
    clipped_insertion = mate.gap_cost and (stitch_retained or (allow_insertion_mate and arm_budget_mate is not None))
    if annotated_mate is None:
        if (not spliced_arms and len(mate.blocks) != 1) or (mate.gap_cost and not clipped_insertion):
            return None
    elif (1 - side, mate) != annotated_mate:
        return None
    if ((mate.clip_left or mate.clip_right) and not (clipped_insertion or stitch_retained)
            and (mate.mismatches or (mate.clip_left and mate.clip_right))):
        return None

    recovered_supplements = ()
    if reversed_novel or retained_chain:
        if (len(leading.blocks) != 1 or len(mate.blocks) != 1 or leading.mismatches
                or mate.clip_left or mate.clip_right or (reversed_novel and mate.mismatches)):
            return None
        if reversed_novel:
            recovered_supplements = _reversed_novel_supplements(index, sequence, side, leading, maximum)
        else:
            recovered_supplements = _retained_annotated_supplements(
                index, sequence, side, leading, reported_supplement)
        if not recovered_supplements:
            return None
        ordered += recovered_supplements
    lengths = tuple(map(len, sequence))
    start, stop = _window_query_extent(primary, lengths)
    candidates = []
    following = ordered[1:]
    if same_window_alternates:
        local = _legacy_window_transcripts(index, sequence, maximum, linear_window=ordered[0][2])
        following = (*following, *dict.fromkeys(entry for entry in local if entry[3][side] is not None))
    for score2, _, window, hits in following:
        if complete_short_windows and _window_has_unstranded_splice(index, hits):
            continue
        lo, hi = _window_query_extent(hits, lengths)
        overlap = max(0, min(stop, hi) - max(start, lo))
        if min(stop - start, hi - lo) <= minimum + overlap + 1 or min(stop, hi) + gap < max(start, lo):
            continue
        candidates.append((score + score2 - overlap, window, hits))
    candidates.sort(key=lambda candidate: (-candidate[0], candidate[1]))
    if not candidates:
        return None
    best, _, alternative = candidates[0]
    if best < max(scoring.minimum_score, sum(map(len, sequence)) - scoring.maximum_drop):
        return None
    if len(candidates) > 1 and best - candidates[1][0] <= scoring.separation:
        if legacy_pair_rejections is not None and candidates[0][1] != candidates[1][1]:
            legacy_pair_rejections.append((score, ordered[0][1], *primary))
        return None
    if (alternative[side] is None or alternative[1 - side] is not None
            or (recovered_supplements and not any(hits == alternative for _, _, _, hits in recovered_supplements))):
        return None
    if ordinary_window_split:
        supplement = alternative[side]
        if leading.contig == supplement.contig:
            if leading.reverse == supplement.reverse:
                return None
        else:
            # A complete paired splice window can win with a short read gap
            # to a separately scored cross-reference segment.
            other_start, other_stop = _window_query_extent(alternative, lengths)
            read_gap = max(start, other_start) - min(stop, other_stop)
            if (not 0 < read_gap <= gap or any(len(hit.blocks) == 1 for hit in primary)
                    or _window_has_unstranded_splice(index, primary)):
                return None
    if legacy_pair_rejections is not None and not _legacy_join_has_exon_overhang(
            leading, alternative[side], lengths[side], scoring.overhang):
        # mappedFilter already assigned an ordinary outcome before STAR tried
        # the best chimera. A rejected seam cannot promote a lower transcript.
        legacy_pair_rejections.append((score, ordered[0][1], *primary))
        return None
    repeat_margin_rejection = [] if legacy_pair_rejections is not None else None
    pieces = _trim_chimera_in_template_order(index, sequence[side], side, leading, alternative[side], scoring,
                                            same_contig_gap=same_contig_gap,
                                            read_gap=gap if reversed_novel or allow_annotated_read_gap else 0,
                                            allow_indels=stitch_retained, directional_gap=same_window_alternates,
                                            repeat_margin_rejection=repeat_margin_rejection)
    if pieces is None:
        if repeat_margin_rejection:
            legacy_pair_rejections.append((score, ordered[0][1], *primary))
        return None
    main, supplement = pieces
    paired_mismatches = main.mismatches + mate.mismatches
    if ordinary_window_split or stitch_retained:
        # The chromosome windows are filtered before chimJunction shifts the
        # breakpoint. Extending the supplementary segment across the read gap
        # can legitimately raise its reported edit distance above this limit.
        if max(leading.mismatches + mate.mismatches, alternative[side].mismatches) > maximum:
            return None
    elif arm_budget_mate is not None:
        # The paired primary transcript and the supplementary window are scored independently.
        if max(paired_mismatches, supplement.mismatches) > maximum:
            return None
    elif paired_mismatches + supplement.mismatches > maximum:
        return None
    if short_seed_mate is not None and ((1 - side, mate) != short_seed_mate or main.end - main.start >= 14):
        return None
    if annotated_mate is not None or spliced_arms:
        if (spliced_arms and not stitch_retained and
                len(main.blocks) == len(supplement.blocks) == len(mate.blocks) == 1):
            # The primary transcript has already passed its mismatch limit,
            # including differences in the fully aligned companion mate.
            if (main.contig == supplement.contig or mate.clip_left or mate.clip_right
                    or any(index.names[arm.contig].endswith("_decoy") for arm in (main, supplement))):
                return None
        pairs = paired_candidates((main,), (mate,))
        if not pairs:
            return None
        return (side, mate, main, supplement, pairs[0][0],
                _placement_score(supplement) + _genomic_span_penalty(supplement.end - supplement.start))
    return side, mate, main, supplement


def _retained_chimeric_primary_insertion(index, reads, provisional, maximum_indel, maximum,
                                         minimum, gap, scoring):
    """Compare an indexed-mate split with insertions stitched from its original seeds."""
    side, mate, leading, supplement = provisional[:4]
    if (leading.contig == supplement.contig or any(len(hit.blocks) != 1 or hit.gap_cost
                                                  for hit in (leading, supplement))):
        return provisional
    windows, pieces = _rescue_seed_windows(index, reads)
    if not pieces:
        return provisional
    bins = windows.get((leading.contig, leading.reverse != bool(side)), {})
    window = bins.get(leading.start >> _WINDOW_BITS)
    if window is None or bins.get(mate.start >> _WINDOW_BITS) != window:
        return provisional

    read = reads[side]
    shift = len(reads[1 - side]) + 1 if leading.reverse else 0
    # STAR can stitch a genomic half from an indexed junction without using
    # the opposite half. Even a short retained anchor can support this join.
    anchors = [(offset - shift, start, width)
               for offset, start, width, mate_side, _, anchor in pieces.get(window, ())
               if mate_side == side and anchor and 0 <= offset - shift <= len(read) - width]
    inserted = index.retained_insertion_placements(read, anchors, leading.contig, leading.reverse,
                                                   maximum_indel, maximum - mate.mismatches,
                                                   minimum_seed=6, allow_both_clips=True)
    candidates = [hit for hit in inserted if (
        hit.start - hit.clip_left == leading.start - leading.clip_left
        or hit.end + hit.clip_right == leading.end + leading.clip_right)]
    pairs = paired_candidates(candidates, (mate,), max_mismatches=maximum, index=index)
    if not pairs:
        return provisional
    score, span, main, mate = min(pairs, key=lambda pair: (-pair[0], pair[1], _stable_placement_order(pair[2])))
    ordered = (mate, main) if side else (main, mate)
    recovered = _legacy_window_chimera(
        index, reads, maximum, minimum, gap, scoring, split_side=side, spliced_arms=True,
        stitch_retained=True, same_contig_gap=_MAX_WINDOW_GAP, ordinary_candidate=(score, span, window, ordered))
    if (recovered is not None and recovered[2].gap_cost and recovered[3] == supplement
            and recovered[4] > provisional[4]):
        return recovered
    return provisional


def _prefer_annotated_chimeric_main(index, reads, legacy, known, maximum, minimum, gap, scoring):
    """Compare an exact annotated mate's primary window for the same supplementary segment."""
    if legacy is None:
        return None
    side, mate, main, supplement = legacy[:4]
    if len(mate.blocks) != 1 or not mate.mismatches:
        return legacy
    ordinary = paired_candidates((mate,), (main,), index=index)
    if not ordinary:
        return legacy
    alternatives = set()
    for anchor in known[1 - side]:
        if len(anchor.blocks) < 3 or not _is_exact_annotated_chimeric_mate(index, anchor, allow_multiple=True):
            continue
        alternate = _legacy_window_chimera(
            index, reads, maximum, minimum, gap, scoring, split_side=side,
            annotated_mate=(1 - side, anchor), spliced_arms=True)
        if alternate is None:
            continue
        _, _, replacement, secondary, score, _ = alternate
        if (secondary == supplement and replacement.reverse == main.reverse
                and (replacement.clip_left, replacement.clip_right) == (main.clip_left, main.clip_right)
                and score > ordinary[0][0] + scoring.separation):
            alternatives.add(alternate)
    ordered = sorted(alternatives, key=lambda candidate: -candidate[4])
    if not ordered or (len(ordered) > 1 and ordered[0][4] - ordered[1][4] <= scoring.separation):
        return legacy
    return ordered[0]


def _trim_chimera_in_template_order(index, read, side, leading, extra, scoring, *,
                                     same_contig_gap=None, read_gap=0, allow_indels=False, directional_gap=False,
                                     repeat_margin_rejection=None):
    if not side:
        return _trim_legacy_window_chimera(index, read, leading, extra, scoring,
                                           same_contig_gap=same_contig_gap, read_gap=read_gap,
                                           allow_indels=allow_indels, directional_gap=directional_gap,
                                           repeat_margin_rejection=repeat_margin_rejection)
    read = read.translate(_REVERSE_BASES)[::-1]
    leading = replace(leading, reverse=not leading.reverse)
    extra = replace(extra, reverse=not extra.reverse)
    pieces = _trim_legacy_window_chimera(index, read, leading, extra, scoring,
                                         same_contig_gap=same_contig_gap, read_gap=read_gap, allow_indels=allow_indels,
                                         directional_gap=directional_gap,
                                         repeat_margin_rejection=repeat_margin_rejection)
    return tuple(replace(hit, reverse=not hit.reverse) for hit in pieces) if pieces is not None else None


def _is_exact_annotated_chimeric_mate(index, mate, *, allow_multiple=False):
    if (len(mate.blocks) < 2 or (len(mate.blocks) > 2 and not allow_multiple)
            or any((mate.mismatches, mate.gap_cost, mate.clip_left, mate.clip_right))):
        return False
    origin = index.chromosome_offsets[mate.contig]
    for left, right in pairwise(mate.blocks):
        donor, acceptor = left[1], right[0]
        motif = (index.genome[origin + donor:origin + donor + 2],
                 index.genome[origin + acceptor - 2:origin + acceptor])
        if motif not in _MOTIF or not index.known_splice(mate.contig, donor, acceptor):
            return False
    return True


def _legacy_annotated_mate_attachment(index, sequence, anchors, acceptor_anchors, maximum, mismatch_limit,
                                      scoring, split_side, leader, supplementary):
    """Attach a complete spliced insertion alignment when no ordinary mate survives."""
    if (scoring is None or scoring.max_segments != 2 or leader.contig == supplementary.contig
            or any(hit.mismatches or hit.gap_cost or len(hit.blocks) != 1 for hit in (leader, supplementary))):
        return None
    side = 1 - split_side
    ordinary, acceptors = anchors[side], acceptor_anchors[side]
    if not acceptors or not ordinary:
        return None
    candidates = {}
    read = sequence[split_side]
    minimum_score = max(scoring.minimum_score, sum(map(len, sequence)) - scoring.maximum_drop)
    for rough, alternate in ((leader, supplementary), (supplementary, leader)):
        key = rough.contig, not rough.reverse
        hits = index.anchored_annotated_insertions(sequence[side], ordinary.get(key, ()),
                                                  acceptors.get(key, ()), rough, maximum, mismatch_limit)
        for mate in hits:
            raw = paired_candidates((rough,), (mate,), max_mismatches=mismatch_limit)
            if not raw:
                continue
            nonoverlap = sum(stop - start for start, stop in alternate.blocks)
            if raw[0][0] + nonoverlap + _genomic_span_penalty(nonoverlap) < minimum_score:
                continue
            trimmed = _trim_chimera_in_template_order(index, read, split_side, rough, alternate, scoring)
            if trimmed is None:
                continue
            main, extra = trimmed
            pairs = paired_candidates((main,), (mate,), max_mismatches=mismatch_limit)
            if pairs and main.mismatches + extra.mismatches + mate.mismatches <= mismatch_limit:
                candidates[(split_side, mate, main, extra)] = pairs[0][0]
    return next(iter(candidates.items())) if len(candidates) == 1 else None


def _rescue_chimeric_ordinary_indels(index, sequence, placements, anchors, maximum, mismatch_limit, ambiguous, *,
                                     acceptor_anchors=None):
    """Rank seed-supported ordinary gaps against clipped pairs before split detection."""
    recovered = []
    for side, (read, loci) in enumerate(zip(sequence, anchors, strict=True)):
        longest = maximum
        for seeds in loci.values():
            diagonals = sorted({position - offset for offset, position, width in seeds if width >= 14})
            for i, start in enumerate(diagonals):
                end = bisect_left(diagonals, start + _INTRON_MIN, i + 1)
                if end > i + 1:
                    longest = max(longest, diagonals[end - 1] - start)
        hits = index.one_indel_placements(read, longest, anchors=loci) if longest > maximum else ()
        gapped = {hit for hit in hits if any(op == 2 and width > maximum for op, width in hit.cigar)}
        insertions = {hit for hit in hits if any(op == 1 and width > maximum for op, width in hit.cigar)}
        mate_side = 1 - side
        for mate in _expression_mate_anchor(placements[mate_side], 0):
            if mate.mismatches > mismatch_limit:
                continue
            if insertions and not mate.mismatches and mate.cigar == ((0, len(sequence[mate_side])),):
                # An insertion supported by the retained window competes
                # with linear transcripts before legacy split detection.
                windows, retained = _rescue_seed_windows(index, sequence)
                if retained:
                    strand = mate.reverse != bool(mate_side)
                    rank = windows.get((mate.contig, strand), {}).get(mate.start >> _WINDOW_BITS)
                    stitched = _short_gap_pairs_from_retained_window(
                        index, sequence, mate_side, mate, retained.get(rank, ()), longest, 0)
                    gapped.update(pair[2 + side] for pair in stitched if pair[2 + side] in insertions)
            remaining = mismatch_limit - mate.mismatches
            if remaining and ((len(mate.blocks) == 1 and mate.mismatches)
                              or _is_exact_annotated_chimeric_mate(index, mate)):
                insertion_hits = index.anchored_insertion_placements(read, loci, mate, longest, remaining)
                gapped.update(hit for hit in insertion_hits if hit.mismatches and not (hit.clip_left or hit.clip_right))
            if acceptor_anchors is None:
                continue
            at_locus = mate.contig, not mate.reverse
            acceptors = acceptor_anchors[side].get(at_locus, ())
            ordinary = loci.get(at_locus, ())
            if len(mate.blocks) == 1:
                sizes = set()
                for seed in acceptors:
                    if seed.width < 14 or abs(seed.start - mate.start) > _MAX_WINDOW_GAP:
                        continue
                    diagonal = seed.start - seed.query_start
                    sizes.update(position - offset - diagonal for offset, position, width in ordinary
                                 if width >= 14 and offset > seed.query_start
                                 and maximum < position - offset - diagonal < _INTRON_MIN)
                if sizes:
                    paths = index.annotated_indel_placements(read, max(sizes), (mate,), minimum_junctions=1)
                    gapped.update(hit for hit in paths if any(op == 2 and width in sizes for op, width in hit.cigar))
            if not mate.mismatches and remaining:
                gapped.update(index.anchored_annotated_insertions(read, ordinary, acceptors, mate, maximum, remaining))
        recovered.append(gapped)
    if not any(recovered):
        return [], 0
    first, second = (set(hits) | found for hits, found in zip(placements, recovered, strict=True))
    selected, primary = _select_pairs(index, sequence, first, second, ambiguous, False, mismatch_limit)
    if not selected:
        return [], 0
    windows = _legacy_window_transcripts(index, sequence, mismatch_limit)
    candidate_score, _, a, b = selected[primary]
    if not windows or windows[0][0] < candidate_score:
        return selected, primary
    score, span, _, clipped = windows[0]
    # Favor a higher-scoring zero-mismatch clipped pair only when both candidates
    # anchor to the same loci. A tied or unrelated window remains unresolved here.
    if score > candidate_score and score >= int(0.66 * sum(map(len, sequence))) and all(
        hit is not None and not hit.mismatches and (hit.clip_left or hit.clip_right)
        and (hit.contig, hit.start, hit.reverse) == (old.contig, old.start, old.reverse)
        for hit, old in zip(clipped, (a, b), strict=True)
    ):
        return [(score, span, *clipped)], 0
    return [], 0


def _rescue_clipped_chimeric_pair(index, sequence, maximum, minimum, gap, scoring, rows):
    """Retain a supported ordinary clipped pair when no split window passes."""
    if scoring is None or scoring.max_segments != 2:
        return [], 0
    annotated = any(row.cigarstring and "N" in row.cigarstring for row in rows if not row.is_supplementary)
    ranked = _legacy_window_transcripts(index, sequence, maximum, spliced_arms=annotated, include_secondary=annotated)
    if not ranked:
        return [], 0
    score, span, _, primary = ranked[0]
    lengths = tuple(map(len, sequence))
    width = sum(lengths)
    alignment_minimum = int(0.66 * width)
    if (not all(primary) or score < alignment_minimum
            or sum(sum(stop - start for start, stop in hit.blocks) - hit.mismatches
                   for hit in primary) < alignment_minimum):
        return [], 0
    if annotated:
        # Legacy chimeric detection requires space at an outer end of the
        # entire paired transcript. An inside soft clip alone is insufficient.
        start, stop = _window_query_extent(primary, lengths)
        if max(start, width - stop) >= minimum or (len(ranked) > 1 and ranked[1][0] >= score - 1):
            return [], 0
        anchors = {(row.is_read2, row.reference_id, row.reference_start, row.is_reverse)
                   for row in rows if not (row.is_supplementary or row.is_unmapped)}
        if all((bool(side), hit.contig, hit.start, hit.reverse) in anchors for side, hit in enumerate(primary)):
            return [(score, span, *primary)], 0
        return [], 0
    clips = [max(hit.clip_left, hit.clip_right) for hit in primary]
    if max(clips) < minimum:
        return [], 0
    if min(clips) < minimum:
        loci = {(row.reference_id, row.reference_start, row.is_reverse) for row in rows if not row.is_unmapped}
        if any(hit.mismatches or (hit.contig, hit.start, hit.reverse) not in loci for hit in primary):
            return [], 0
    elif not any(
        not row.is_unmapped and row.reference_id == hit.contig and abs(row.reference_start - hit.start) <= minimum
        and row.is_reverse == hit.reverse for hit in primary for row in rows
    ):
        return [], 0
    if len(ranked) > 1 and ranked[1][0] >= score - 1:
        return [], 0

    start, stop = _window_query_extent(primary, lengths)
    floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    for alt_score, _, _, alternative in ranked[1:]:
        lo, hi = _window_query_extent(alternative, lengths)
        overlap = max(0, min(stop, hi) - max(start, lo))
        if (min(stop - start, hi - lo) > minimum + overlap + 1 and min(stop, hi) + gap >= max(start, lo)
                and score + alt_score - overlap >= floor):
            return [], 0
    return [(score, span, *primary)], 0


def _retained_spliced_ordinary_before_split(index, reads, recovered, maximum, minimum):
    """Use the complete ordinary splice when it leaves no qualifying split end."""
    side, mate, leading, supplement, *scores = recovered
    if (len(mate.blocks) != 1 or mate.mismatches or mate.clip_left or mate.clip_right or mate.gap_cost
            or len(leading.blocks) != 1 or leading.contig == supplement.contig
            or bool(leading.clip_left) == bool(leading.clip_right)):
        return None
    ranked = _legacy_window_transcripts(index, reads, maximum, include_secondary=True, spliced_arms=True)
    if not ranked:
        return None
    score, span, _, hits = ranked[0]
    ordinary = hits[side]
    if (hits[1 - side] != mate or ordinary is None or ordinary.contig != leading.contig
            or ordinary.reverse != leading.reverse or len(ordinary.blocks) != 2 or ordinary.gap_cost
            or max(ordinary.clip_left, ordinary.clip_right) >= minimum
            or not index.known_splice(ordinary.contig, ordinary.blocks[0][1], ordinary.blocks[1][0])
            or (ordinary.end != leading.end if leading.clip_left else ordinary.start != leading.start)
            or score < int(0.66 * sum(map(len, reads)))
            or (len(ranked) > 1 and ranked[1][0] >= score - 1)):
        return None
    if not scores:
        first, second = ((mate,), (leading,)) if side else ((leading,), (mate,))
        old = paired_candidates(first, second, index=index, max_mismatches=maximum)
        if not old:
            return None
        scores = (old[0][0],)
    if score <= scores[0] + 1:
        return None
    return score, span, *hits


def _reattach_reported_annotated_chain(index, reads, maximum, minimum, gap, scoring, placements, split):
    """Rejoin a reported two-junction supplement and its retained ordinary pair."""
    leading, supplement = sorted(split, key=lambda row: row.is_supplementary)
    if (not supplement.is_supplementary or leading.is_supplementary or not supplement.cigarstring
            or supplement.cigarstring.count("N") < 2 or leading.reference_id == supplement.reference_id
            or {op for op, _ in leading.cigartuples} != {0, 4}):
        return None
    side = int(leading.is_read2)
    ranked = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring,
                                    split_side=side, requires_short_pair=True, spliced_arms=True,
                                    allow_annotated_read_gap=True, retained_chain=True,
                                    reported_supplement=supplement)
    if ranked is None:
        return None
    _, mate, main, extra, *_ = ranked
    if (mate not in placements[1 - side] or (main.contig, main.reverse) != (leading.reference_id, leading.is_reverse)
            or (main.end != leading.reference_end if leading.cigartuples[0][0] == 4
                else main.start != leading.reference_start)
            or (extra.contig, extra.reverse) != (supplement.reference_id, supplement.is_reverse)):
        return None
    reported_blocks = supplement.get_blocks()
    if tuple((left[1], right[0]) for left, right in pairwise(extra.blocks)) != tuple(
            (left[1], right[0]) for left, right in pairwise(reported_blocks)):
        return None
    if supplement.cigartuples[0][0] == 4:
        if extra.end != supplement.reference_end or abs(extra.start - supplement.reference_start) > gap:
            return None
    elif extra.start != supplement.reference_start or abs(extra.end - supplement.reference_end) > gap:
        return None
    return ranked


def _retained_chimeric_insertion_mates(index, reads, side, leading, partial, window, maximum, maximum_indel, clip_limit):
    if (partial.contig != leading.contig or len(partial.blocks) != 1 or partial.gap_cost
            or not (bool(partial.clip_left) != bool(partial.clip_right))):
        return ()
    if leading.mismatches > maximum:
        return ()
    mate_side = 1 - side
    _, retained = _rescue_seed_windows(index, reads)
    offset = len(reads[side]) + 1 if partial.reverse else 0
    seeds = [(query - offset, position, width)
             for query, position, width, arm, junction, _ in (retained or {}).get(window, ())
             if arm == mate_side and junction is None]
    anchors = {(partial.contig, partial.reverse): seeds}
    variants = index.anchored_insertion_placements(reads[mate_side], anchors, leading, maximum_indel,
                                                   maximum - leading.mismatches)
    return tuple(mate for mate in sorted(variants, key=_stable_placement_order)
                 if max(mate.clip_left, mate.clip_right) <= clip_limit
                 and (mate.end == partial.end if partial.clip_left else mate.start == partial.start))


def _rescue_unmapped_chimeric_insertion_mate(index, reads, maximum, minimum, gap, scoring, maximum_indel):
    """Rebuild a paired primary window when its clipped ordinary mate needs a short insertion."""
    if scoring is None or scoring.max_segments != 2:
        return None
    ranked = _legacy_window_transcripts(index, reads, maximum, spliced_arms=True)
    if not ranked:
        return None
    candidates = set()
    for _, _, window, pair in ranked:
        if not all(pair):
            continue
        for side, leading in enumerate(pair):
            if (leading.gap_cost or len(leading.blocks) != 1
                    or not (bool(leading.clip_left) != bool(leading.clip_right))
                    or max(leading.clip_left, leading.clip_right) < minimum):
                continue
            mate_side = 1 - side
            has_spliced_supplement = any(arms[mate_side] is None and arms[side] is not None
                                        and arms[side].contig != leading.contig and len(arms[side].blocks) > 1
                                        for _, _, _, arms in ranked)
            if not has_spliced_supplement:
                continue
            for mate in _retained_chimeric_insertion_mates(
                    index, reads, side, leading, pair[mate_side], window, maximum, maximum_indel, minimum - 1):
                first, second = ((mate,), (leading,)) if side else ((leading,), (mate,))
                for score, span, left, right in paired_candidates(first, second, max_mismatches=maximum, index=index):
                    if score > ranked[0][0] + 1:
                        candidates.add((score, span, window, (left, right), side))
    ordered = sorted(candidates, key=lambda item: (-item[0], item[1], item[2]))
    if not ordered or (len(ordered) > 1 and ordered[0][0] <= ordered[1][0] + 1):
        return None
    score, span, window, pair, side = ordered[0]
    return _legacy_window_chimera(
        index, reads, maximum, minimum, gap, scoring, split_side=side, spliced_arms=True,
        arm_budget_mate=(1 - side, pair[1 - side]), allow_insertion_mate=True,
        ordinary_candidate=(score, span, window, pair))


def _rescue_chimeric_insertion_mate(index, reads, maximum, minimum, gap, scoring, split, maximum_indel, clip_ends):
    """Recover an ordinary insertion when the fallback split both ends."""
    if scoring is None or scoring.max_segments != 2 or len(split) != 4 or any(row.is_proper_pair for row in split):
        return None
    arms = tuple(tuple(row for row in split if row.is_read2 == bool(side)) for side in (0, 1))
    if any(len(rows) != 2 for rows in arms):
        return None
    across = [side for side, rows in enumerate(arms) if rows[0].reference_id != rows[1].reference_id]
    if len(across) != 1:
        return None
    side, = across
    mate_side = 1 - side
    primary = next((row for row in arms[side] if not row.is_supplementary), None)
    supplementary = next((row for row in arms[side] if row.is_supplementary), None)
    if primary is None or supplementary is None or "N" not in primary.cigarstring:
        return None
    if any(row.reference_id != primary.reference_id or row.is_reverse != arms[mate_side][0].is_reverse
           or any(op not in (0, 4) for op, _ in row.cigartuples) for row in arms[mate_side]):
        return None
    ordered = _legacy_window_transcripts(index, reads, maximum, spliced_arms=True)
    if not ordered:
        return None
    _, _, window, pair = ordered[0]
    leading, partial = pair[side], pair[mate_side]
    if (leading is None or partial is None or
            (leading.contig, leading.start, leading.reverse, leading.cigar) !=
            (primary.reference_id, primary.reference_start, primary.is_reverse, tuple(primary.cigartuples))):
        return None
    candidates = []
    for mate in _retained_chimeric_insertion_mates(
            index, reads, side, leading, partial, window, maximum, maximum_indel, clip_ends):
        recovered = _legacy_window_chimera(
            index, reads, maximum, minimum, gap, scoring, split_side=side, spliced_arms=True,
            arm_budget_mate=(mate_side, mate), allow_insertion_mate=True)
        if recovered is not None:
            extra = recovered[3]
            if (extra.contig, extra.reverse) == (supplementary.reference_id, supplementary.is_reverse):
                candidates.append(recovered)
    return candidates[0] if len(candidates) == 1 else None


def _retained_split_after_ordinary_pair(index, reads, pair, maximum, minimum, gap, scoring, max_indel):
    """Check retained split windows after obtaining a complete ordinary pair."""
    lengths = tuple(map(len, reads))
    total = sum(lengths)
    start, stop = _window_query_extent(pair[2:], lengths)
    floor = max(scoring.minimum_score, total - scoring.maximum_drop)
    eligible_sides = [(side, width) for side, width in enumerate((start, total - stop))
                      if width >= minimum and pair[0] + width >= floor]
    if not eligible_sides:
        return None
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return None
    for side, width in eligible_sides:
        leading, mate = pair[side + 2], pair[3 - side]
        strand = leading.reverse != bool(side)
        bins = windows.get((leading.contig, strand), {})
        window = bins.get(leading.start >> _WINDOW_BITS)
        if window is None or bins.get(mate.start >> _WINDOW_BITS) != window:
            continue
        genomic_left = (side == 0) != strand
        shift = lengths[1 - side] + 1 if leading.reverse else 0
        # A backward split has an anchor in an exposed read end at a locus
        # beyond the primary arm in the opposite genomic direction.
        if genomic_left:
            backward = any(arm == side and junction is None and anchor and g >= leading.end
                            and q - shift < leading.clip_left
                            for q, g, _, arm, junction, anchor in retained.get(window, ()))
        else:
            backward = any(arm == side and junction is None and anchor and g + width <= leading.start
                            and q - shift + width > lengths[side] - leading.clip_right
                            for q, g, width, arm, junction, anchor in retained.get(window, ()))
        # An opposite-strand window can also align the exposed end.
        # In the paired template each eligible end is the prefix of its
        # original read. Normalize opposite-window seed coordinates to it.
        opposite_bins = windows.get((leading.contig, not strand), {})
        opposite_reverse = not leading.reverse
        opposite_shift = lengths[1 - side] + 1 if opposite_reverse else 0
        opposite_ranks = set()
        if all(len(hit.blocks) == 1 and not hit.gap_cost for hit in (leading, mate)):
            for rank in set(opposite_bins.values()):
                for q, _, size, arm, junction, anchor in retained.get(rank, ()):
                    local = q - opposite_shift
                    read_start = lengths[side] - local - size if opposite_reverse else local
                    if arm == side and anchor and junction is None and 0 <= read_start < width:
                        opposite_ranks.add(rank)
                        break
        if not (backward or opposite_ranks):
            continue
        candidate = _legacy_window_chimera(
            index, reads, maximum, minimum, gap, scoring, split_side=side,
            spliced_arms=True, stitch_retained=True, retained_indels=max_indel,
            same_contig_gap=_MAX_WINDOW_GAP, same_window_alternates=backward)
        if candidate is None:
            continue
        _, retained_mate, primary, supplementary = candidate[:4]
        if ((retained_mate.contig, retained_mate.reverse, retained_mate.start, retained_mate.cigar)
                != (mate.contig, mate.reverse, mate.start, mate.cigar)
                or (primary.contig, primary.reverse) != (leading.contig, leading.reverse)
                or supplementary.contig != leading.contig or len(supplementary.blocks) != 1):
            continue
        if supplementary.reverse == opposite_reverse:
            if opposite_bins.get(supplementary.start >> _WINDOW_BITS) in opposite_ranks:
                return candidate
        elif (backward
              and (supplementary.start >= primary.end if genomic_left else supplementary.end <= primary.start)
              and bins.get(supplementary.start >> _WINDOW_BITS) == window):
            return candidate
    return None


def _reattach_retained_window_chimera(index, reads, maximum, minimum, gap, scoring, split):
    """Keep the reported breakpoint when assigning its complete ordinary mate window."""
    if (len(split) != 2 or any(row.is_proper_pair for row in split)
            or split[0].is_read2 != split[1].is_read2):
        return None
    candidate = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring,
                                       split_side=int(split[0].is_read2), spliced_arms=True,
                                       stitch_retained=True, same_contig_gap=_MAX_WINDOW_GAP)
    if candidate is not None:
        reported = {(row.reference_id, row.reference_start, row.is_reverse, tuple(row.cigartuples))
                    for row in split}
        if reported == {(hit.contig, hit.start, hit.reverse, hit.cigar) for hit in candidate[2:4]}:
            return candidate
        if _reported_chimera_exceeds_retained_read_gap(index, reads, maximum, gap, split, candidate):
            return candidate
    if ((split[0].reference_id, split[0].is_reverse) != (split[1].reference_id, split[1].is_reverse)
            or any(op not in (0, 4) for row in split for op, _ in row.cigartuples)):
        return None
    local = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring,
                                   split_side=int(split[0].is_read2), spliced_arms=True, stitch_retained=True,
                                   same_contig_gap=_MAX_WINDOW_GAP, same_window_alternates=True)
    if local is None or any(len(hit.blocks) != 1 or hit.gap_cost for hit in local[2:4]):
        return None

    def reported_diagonal(row):
        clip = row.cigartuples[0][1] if row.cigartuples[0][0] == 4 else 0
        return row.reference_id, row.is_reverse, row.reference_start - clip

    if {reported_diagonal(row) for row in split} == {
            (hit.contig, hit.reverse, hit.start - hit.clip_left) for hit in local[2:4]}:
        return local
    return None


def _reported_chimera_exceeds_retained_read_gap(index, reads, maximum, gap, split, candidate):
    """Use the retained-window winner if a provisional same-window arm cannot reach the breakpoint."""
    side, _, main = candidate[:3]
    leader, provisional = split
    if leader.is_supplementary:
        leader, provisional = provisional, leader
    if (leader.is_supplementary or not provisional.is_supplementary
            or (leader.reference_id, leader.reference_start, leader.is_reverse, tuple(leader.cigartuples))
            != (main.contig, main.start, main.reverse, main.cigar)
            or (provisional.reference_id, provisional.is_reverse) != (main.contig, main.reverse)
            or any(op not in (0, 4) for op, _ in provisional.cigartuples)):
        return False
    bins = index.alignment_windows(reads).get((main.contig, main.reverse != bool(side)), {})
    window = bins.get(main.start >> _WINDOW_BITS)
    if window is None or bins.get(provisional.reference_start >> _WINDOW_BITS) != window:
        return False
    leading_clip = provisional.cigartuples[0][1] if provisional.cigartuples[0][0] == 4 else 0
    diagonal = provisional.reference_start - leading_clip
    length = len(reads[side])
    start, stop = _raw_chimeric_bounds(main, length)
    retained = _legacy_window_transcripts(index, reads, maximum, linear_window=window)
    intervals = [_raw_chimeric_bounds(hits[side], length) for _, _, _, hits in retained
                 if hits[side] is not None and hits[side].start - hits[side].clip_left == diagonal]
    return bool(intervals) and all(max(start - hi, lo - stop) > gap for lo, hi in intervals)


def _rescue_chimeric_primary_pair(index, reads, maximum, minimum, gap, scoring, placements, split, *,
                                  allow_spliced_split=False, allow_reversed_novel=False):
    """Join two retained chimeric arms to their ordinary mate."""
    if (len(split) == 2 and all(not row.is_proper_pair for row in split)
            and split[0].is_read2 == split[1].is_read2):
        split_side = int(split[0].is_read2)
        if any("N" in (row.cigarstring or "") for row in split):
            ranked = _legacy_window_transcripts(index, reads, maximum, spliced_arms=True, include_secondary=True)
            if ranked:
                mate = ranked[0][3][1 - split_side]
                if (mate is not None and len(mate.blocks) == 1 and not (mate.mismatches or mate.gap_cost)
                        and 0 < mate.clip_left + mate.clip_right < minimum):
                    recovered = _legacy_window_chimera(
                        index, reads, maximum, minimum, gap, scoring, split_side=split_side, spliced_arms=True,
                        arm_budget_mate=(1 - split_side, mate), allow_annotated_read_gap=True)
                    if recovered is not None:
                        reported = {(row.reference_id, row.reference_start, row.is_reverse, tuple(row.cigartuples))
                                    for row in split}
                        if reported == {(h.contig, h.start, h.reverse, h.cigar) for h in recovered[2:4]}:
                            return recovered
        reattached = _reattach_reported_annotated_chain(index, reads, maximum, minimum, gap, scoring, placements, split)
        if reattached is not None:
            return reattached
        mates = [hit for hit in placements[1 - split_side]
                 if len(hit.blocks) == 2 and hit.mismatches <= maximum and not hit.gap_cost]
        simple_arms = all(all(op in (0, 4) for op, _ in row.cigartuples) for row in split)
        unique_unclipped = len(placements[1 - split_side]) == len(mates) == 1 and not (
            mates[0].clip_left or mates[0].clip_right)
        if mates and (simple_arms or unique_unclipped):
            retained = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring,
                                              split_side=split_side, spliced_arms=True,
                                              same_contig_gap=_MAX_WINDOW_GAP)
            if retained is None and len(mates) == 1 and mates[0].mismatches:
                retained = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring,
                                                  split_side=split_side, spliced_arms=True,
                                                  arm_budget_mate=(1 - split_side, mates[0]),
                                                  same_contig_gap=_MAX_WINDOW_GAP)
            if retained is not None:
                _, partner, main, extra, *_ = retained
                reported = {(row.reference_id, row.reference_start, row.is_reverse, tuple(row.cigartuples))
                            for row in split}
                if (partner in mates and reported ==
                        {(arm.contig, arm.start, arm.reverse, arm.cigar) for arm in (main, extra)}):
                    return retained
        # The partner can change the selected breakpoint within an overlap.
        # Preserve the two window positions and splice sites when reranking the split.
        if (not simple_arms and split[0].reference_id == split[1].reference_id
                and split[0].is_reverse != split[1].is_reverse):
            ranked = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring,
                                            split_side=split_side, spliced_arms=True,
                                            same_contig_gap=_MAX_WINDOW_GAP, allow_annotated_read_gap=True)
            if ranked is not None:
                mate = ranked[1]
                exact = _expression_mate_anchor(placements[1 - split_side], 0)
                spliced_mate = (len(mate.blocks) > 1 and not mate.gap_cost and not mate.mismatches
                                and all(index.known_splice(mate.contig, left[1], right[0])
                                        for left, right in pairwise(mate.blocks)))
                if (mate in exact and not mate.mismatches) or spliced_mate:
                    def coordinates(contig, strand, blocks, cigar):
                        # Moving the join in an overlap preserves the opposite, unclipped end.
                        leading_clip = cigar[0][0] == 4
                        outer = blocks[-1][1] if leading_clip else blocks[0][0]
                        junctions = tuple((left[1], right[0]) for left, right in pairwise(blocks))
                        return contig, strand, leading_clip, outer, junctions
                    reported = {coordinates(r.reference_id, r.is_reverse, r.get_blocks(), r.cigartuples)
                                for r in split}
                    selected = {coordinates(h.contig, h.reverse, h.blocks, h.cigar) for h in ranked[2:4]}
                    if selected == reported:
                        return ranked
        candidate = _reattach_retained_window_chimera(index, reads, maximum, minimum, gap, scoring, split)
        if candidate is not None:
            return candidate
    if bool(placements[0]) == bool(placements[1]):
        return None
    mate_side = int(bool(placements[1]))
    if split and (len(split) != 2 or any(row.is_proper_pair or int(row.is_read2) == mate_side for row in split)):
        return None
    exact = {(hit.contig, hit.blocks, hit.reverse, hit.cigar) for hit in placements[mate_side]
             if not (hit.mismatches or hit.clip_left or hit.clip_right or hit.gap_cost)
             and len(hit.blocks) <= 2 and not index.names[hit.contig].endswith("_decoy")}
    if not exact:
        return None
    existing = {(row.reference_id, row.reference_start, row.is_reverse, tuple(row.cigartuples)) for row in split}
    for spliced in (False, True):
        options = {"spliced_arms": True} if spliced else {"split_side": 1 - mate_side}
        candidate = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring, **options)
        if candidate is None:
            continue
        side, mate, main, supplement, *_ = candidate
        if (side != 1 - mate_side or (mate.contig, mate.blocks, mate.reverse, mate.cigar) not in exact
                or main.contig == supplement.contig or index.names[supplement.contig].endswith("_decoy")
                or len(supplement.blocks) != 1):
            continue
        if len(main.blocks) != 1:
            if (allow_spliced_split and spliced and not existing and len(mate.blocks) == 1
                    and len(main.blocks) == 2 and not (main.mismatches or supplement.mismatches)
                    and index.known_splice(main.contig, main.blocks[0][1], main.blocks[1][0])):
                return candidate
            continue
        if spliced and len(mate.blocks) != 2:
            continue
        if existing and (len(mate.blocks) != 2 or existing != {
                (arm.contig, arm.start, arm.reverse, arm.cigar) for arm in (main, supplement)}):
            continue
        return candidate
    if allow_reversed_novel and not existing and len(exact) == 1:
        candidate = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring,
                                          split_side=1 - mate_side, requires_short_pair=True, spliced_arms=True,
                                          same_contig_gap=_MAX_WINDOW_GAP, reversed_novel=True)
        if candidate is not None:
            mate = candidate[1]
            if (mate.contig, mate.blocks, mate.reverse, mate.cigar) in exact:
                return candidate
    return None


def _clipped_spliced_primary_window(index, reads, rows, maximum, minimum, gap, scoring):
    """Recover a clipped paired primary supported by both halves of an indexed junction."""
    if scoring is None or scoring.max_segments != 2 or any(r.is_proper_pair for r in rows):
        return None
    _, windows = _rescue_seed_windows(index, reads)
    if not windows:
        return None
    junction_arms = {}
    mate_sides = set()
    for window, seeds in windows.items():
        for _, position, width, side, junction, _ in seeds:
            if junction is None:
                continue
            key = window, side, junction
            half = 1 if position + width == junction[0] else 2 if position == junction[1] else 0
            junction_arms[key] = junction_arms.get(key, 0) | half
            if junction_arms[key] == 3:
                mate_sides.add(side)
                if len(mate_sides) > 1:
                    return None
    if not mate_sides:
        return None
    mate_side, = mate_sides
    result = _legacy_window_chimera(index, reads, maximum, minimum, gap, scoring, split_side=1 - mate_side,
                                    spliced_arms=True)
    if result is None:
        return None
    _, mate, main, extra, *_ = result
    if (len(mate.blocks) != 2 or not 0 < mate.clip_left + mate.clip_right <= minimum
            or main.contig == extra.contig or len(main.blocks) != 1 or len(extra.blocks) != 1):
        return None
    return result


def _retained_terminal_splice_multimap(index, reads, rows, split, maximum, minimum, gap, scoring):
    """Recognize a tied ordinary terminal splice in an apparent unpaired split."""
    if (len(rows) != 3 or len(split) != 2 or any(row.is_proper_pair or row.is_unmapped for row in rows)
            or split[0].is_supplementary == split[1].is_supplementary
            or scoring is None or scoring.max_segments != 2):
        return None
    leading = next(row for row in split if not row.is_supplementary)
    companion = next(row for row in rows if not row.has_tag("SA"))
    if "N" not in companion.cigarstring:
        return None
    ranked = _legacy_window_transcripts(index, reads, maximum, include_secondary=True, spliced_arms=True)
    if not ranked:
        return None
    score, _, window, primary = ranked[0]
    lengths = tuple(map(len, reads))
    width = sum(lengths)
    side = int(leading.is_read2)
    hit, mate = primary[side], primary[1 - side]
    if (hit is None or mate is None or score < int(0.66 * width)
            or hit.clip_left or not hit.clip_right or mate.clip_left or mate.clip_right
            or min(len(hit.blocks), len(mate.blocks)) < 2
            or any(h.mismatches or h.gap_cost for h in primary)
            or (hit.contig, hit.start, hit.reverse) != (leading.reference_id, leading.reference_start, leading.is_reverse)
            or (mate.contig, mate.start, mate.reverse, mate.cigar) !=
               (companion.reference_id, companion.reference_start, companion.is_reverse, tuple(companion.cigartuples))):
        return None
    start, stop = _window_query_extent(primary, lengths)
    chim_floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    for alternative, _, _, hits in ranked[1:]:
        lo, hi = _window_query_extent(hits, lengths)
        overlap = max(0, min(stop, hi) - max(start, lo))
        cross_mates = stop <= lengths[0] <= lo or hi <= lengths[0] <= start
        if (min(stop - start, hi - lo) > minimum + overlap + 1
                and (cross_mates or min(stop, hi) + gap >= max(start, lo))
                and score + alternative - overlap >= chim_floor):
            return None

    _, retained = _rescue_seed_windows(index, reads)
    read = reads[side]
    query = (read.translate(_REVERSE_BASES)[::-1] if hit.reverse else read).translate(_ENCODE)
    offset = lengths[1 - side] + 1 if hit.reverse else 0
    cut = len(query) - hit.clip_right
    origin = index.chromosome_offsets[hit.contig]
    donor = origin + hit.end
    splice_score = 2 * (len(hit.blocks) - 1) if hit.junction_score is None else hit.junction_score
    for q, position, segment, other_side, junction, _ in retained[window]:
        if (other_side != side or junction is not None or q != cut + offset or segment != hit.clip_right
                or not _INTRON_MIN <= position - hit.end <= _MAX_WINDOW_GAP
                or index.known_splice(hit.contig, hit.end, position)):
            continue
        acceptor = origin + position
        if ((index.genome[donor:donor + 2], index.genome[acceptor - 2:acceptor]) in _MOTIF
                or index.genome[donor - 1] == index.genome[acceptor - 1]
                or index.genome[acceptor:acceptor + segment] != query[cut:]):
            continue
        extended = replace(hit, blocks=(*hit.blocks, (position, position + segment)),
                           clip_right=0, junction_score=splice_score - 8)
        if not index.valid_splice_overhangs(extended):
            continue
        first, second = ((mate,), (extended,)) if side else ((extended,), (mate,))
        if any(score - 1 <= other <= score for other, *_ in
               paired_candidates(first, second, index=index, max_mismatches=maximum)):
            return score, 0
    return None


def _rescue_partial_ordinary_pair(index, reads, rows, split, maximum, minimum, gap, scoring):
    """Confirm an ordinary pair when an apparent split's second window contains both mates."""
    if (len(rows) != 3 or len(split) != 2 or any(row.is_proper_pair or row.is_unmapped for row in rows)
            or scoring is None or scoring.max_segments != 2 or split[0].is_read2 != split[1].is_read2
            or split[0].is_supplementary == split[1].is_supplementary):
        return []
    leading, supplemental = sorted(split, key=lambda row: row.is_supplementary)
    mate, = (row for row in rows if not row.has_tag("SA"))
    if "N" not in mate.cigarstring or leading.reference_id == supplemental.reference_id:
        return []
    side = int(leading.is_read2)
    ranked = _legacy_window_transcripts(index, reads, maximum, include_secondary=True, spliced_arms=True)
    if not ranked:
        return []
    score, span, _, primary = ranked[0]
    lengths = tuple(map(len, reads))
    width = sum(lengths)
    floor = int(0.66 * width)
    if (not all(primary) or score < floor or (len(ranked) > 1 and ranked[1][0] >= score - 1)
            or sum(stop - start for hit in primary for start, stop in hit.blocks)
               - sum(hit.mismatches for hit in primary) < floor):
        return []

    def same_endpoint(hit, row):
        return (hit is not None and (hit.contig, hit.start, hit.reverse)
                == (row.reference_id, row.reference_start, row.is_reverse))

    if (not same_endpoint(primary[side], leading) or not same_endpoint(primary[1 - side], mate)
            or primary[1 - side].cigar != tuple(mate.cigartuples)):
        return []
    previous = [(window, hits[side]) for _, _, window, hits in ranked[1:]
                if hits[1 - side] is None and same_endpoint(hits[side], supplemental)]
    if len(previous) != 1:
        return []
    alternate_window, supplemental_hit = previous[0]
    _, retained = _rescue_seed_windows(index, reads)
    if not any(other_side == 1 - side and junction is None and minimum <= size < 14
               for _, _, size, other_side, junction, _ in retained[alternate_window]):
        return []
    expanded = _legacy_window_transcripts(index, reads, maximum, include_secondary=True, spliced_arms=True,
                                          short_seed_mate=(side, supplemental_hit), short_seed_minimum=minimum)
    if not expanded or expanded[0] != ranked[0]:
        return []
    if not any(window == alternate_window and all(hits) and same_endpoint(hits[side], supplemental)
               and sum(stop - start for start, stop in hits[1 - side].blocks) < 14
               for _, _, window, hits in expanded[1:]):
        return []

    start, stop = _window_query_extent(primary, lengths)
    chim_floor = max(scoring.minimum_score, width - scoring.maximum_drop)
    for alternative, _, _, hits in expanded[1:]:
        lo, hi = _window_query_extent(hits, lengths)
        overlap = max(0, min(stop, hi) - max(start, lo))
        cross_mates = stop <= lengths[0] <= lo or hi <= lengths[0] <= start
        if (min(stop - start, hi - lo) > minimum + overlap + 1
                and (cross_mates or min(stop, hi) + gap >= max(start, lo))
                and score + alternative - overlap >= chim_floor):
            return []
    return [(score, span, *primary)]


def _retained_novel_clipped_multimap(index, reads, pair, placements, maximum, minimum):
    """Look for competing nearly complete splice pairs behind a clipped ordinary rescue."""
    old_score, _, *hits = pair
    clipped = [side for side, hit in enumerate(hits) if max(hit.clip_left, hit.clip_right) >= minimum]
    if len(clipped) != 1 or any(len(hit.blocks) != 1 or hit.gap_cost for hit in hits):
        return None
    side, = clipped
    anchor_side = 1 - side
    hit, mate = hits[side], hits[anchor_side]
    if mate.clip_left or mate.clip_right or bool(hit.clip_left) == bool(hit.clip_right):
        return None
    windows, retained = _rescue_seed_windows(index, reads)
    if not retained:
        return None
    bins = windows.get((hit.contig, hit.reverse != bool(side)), {})
    window = bins.get(hit.start >> _WINDOW_BITS)
    if window is None or bins.get(mate.start >> _WINDOW_BITS) != window:
        return None
    pieces = retained[window]
    offset = len(reads[anchor_side]) + 1 if hit.reverse else 0
    mate_offset = len(reads[side]) + 1 if mate.reverse else 0
    seeds = sorted({(q - offset, g, width) for q, g, width, arm, junction, anchor in pieces
                    if arm == side and junction is None and anchor and width >= 14
                    and 0 <= q - offset <= len(reads[side]) - width})
    candidates = set()
    for other in placements[anchor_side]:
        if ((other.contig, other.reverse) != (mate.contig, mate.reverse)
                or other.clip_left or other.clip_right or other.gap_cost or len(other.blocks) != 1
                or other.mismatches > maximum
                or not _retained_seed_overlaps_block(pieces, anchor_side, mate_offset, other.start, other.end)):
            continue
        for first, second in combinations(seeds, 2):
            for arm in _stitch_novel_window_pair(index, reads[side], other, first, second, maximum - other.mismatches):
                if max(arm.clip_left, arm.clip_right) >= minimum or not index.valid_splice_overhangs(arm):
                    continue
                a, b = ((other,), (arm,)) if side else ((arm,), (other,))
                candidates.update(paired_candidates(a, b, index=index, max_mismatches=maximum))
    if len(candidates) < 2:
        return None
    score = max(candidate[0] for candidate in candidates)
    if score <= old_score + 1 or score < int(0.66 * sum(map(len, reads))):
        return None
    competing = [candidate for candidate in candidates if candidate[0] >= score - 1]
    loci = {tuple((arm.contig, arm.start, arm.reverse, arm.cigar) for arm in candidate[2:])
            for candidate in competing}
    if len(loci) < 2:
        return None
    if not any(candidate[2 + anchor_side] == mate
               and (candidate[2 + side].end == hit.end if hit.clip_left else candidate[2 + side].start == hit.start)
               for candidate in competing):
        return None
    edits = {sum(arm.mismatches for arm in candidate[2:]) for candidate in competing if candidate[0] == score}
    return (score, edits.pop()) if len(edits) == 1 else None


def _rescue_chimeric_ordinary_mate(index, reads, maximum, minimum, rows):
    """Pair ordinary ends when no supported chimeric split remains."""
    mapped = [row for row in rows if not row.is_unmapped]
    if len(rows) == len(mapped) == 2:
        return _rescue_chimeric_complete_pair(index, reads, maximum, mapped)
    if len(mapped) != 1 or len(mapped[0].cigartuples) != 1 or mapped[0].cigartuples[0][0] != 0:
        return [], 0
    single, = mapped
    recovered = _rescue_chimeric_long_clipped_mate(index, reads, maximum, minimum, single)
    if recovered:
        return recovered, 0
    return _rescue_chimeric_short_clipped_mate(index, reads, maximum, minimum, single), 0


def _rescue_retained_novel_chimeric_mate(index, reads, rows, placements, maximum, minimum):
    """Stitch an otherwise unmapped end using its retained ordinary mate."""
    if len(rows) != 2:
        return [], 0
    mapped = [row for row in rows if not row.is_unmapped]
    if len(mapped) != 1:
        return [], 0
    anchor, = mapped
    side = int(anchor.is_read2)
    if anchor.cigartuples != [(0, len(reads[side]))]:
        return [], 0
    matches = [hit for hit in placements[side] if not hit.mismatches and
               (hit.contig, hit.start, hit.reverse, hit.cigar) ==
               (anchor.reference_id, anchor.reference_start, anchor.is_reverse, tuple(anchor.cigartuples))]
    if len(matches) != 1:
        return [], 0
    hints = ((), matches) if side else (matches, ())
    selected, primary = _rescue_expression_novel_window(index, reads, hints, 0, False, maximum)
    if len(selected) != 1:
        return [], 0
    stitched = selected[primary][3 - side]
    if max(stitched.clip_left, stitched.clip_right) >= minimum or not index.valid_splice_overhangs(stitched):
        return [], 0
    return selected, primary


def _rescue_chimeric_long_clipped_mate(index, reads, maximum, minimum, single):
    side = int(single.is_read2)
    ranked = _legacy_window_transcripts(index, reads, maximum)
    if not ranked:
        return []
    score, span, _, hits = ranked[0]
    if not all(hits) or (len(ranked) > 1 and ranked[1][0] >= score - 1):
        return []
    known, missing = hits[side], hits[1 - side]
    if ((known.contig, known.start, known.end, known.reverse)
            != (single.reference_id, single.reference_start, single.reference_end, single.is_reverse)
            or known.clip_left or known.clip_right or missing.mismatches or missing.gap_cost or len(missing.blocks) != 1
            or min(missing.clip_left, missing.clip_right) or max(missing.clip_left, missing.clip_right) < minimum):
        return []
    matched = sum(end - start for hit in hits for start, end in hit.blocks) - known.mismatches
    if min(matched, score) < int(0.66 * sum(map(len, reads))):
        return []
    return [(score, span, *hits)]


def _rescue_chimeric_short_clipped_mate(index, reads, maximum, minimum, single):
    """Recover an ordinary mate with too little clipped sequence for a chimeric arm."""
    side = int(single.is_read2)
    existing = single.reference_id, single.reference_start, single.reference_end, single.is_reverse
    floor = int(0.66 * sum(map(len, reads)))
    for splice in (False, True):
        ranked = _legacy_window_transcripts(index, reads, maximum, include_secondary=True, spliced_arms=splice)
        if not ranked:
            continue
        score, span, _, hits = ranked[0]
        if not all(hits) or (len(ranked) > 1 and ranked[1][0] >= score - 1):
            continue
        known, missing = hits[side], hits[1 - side]
        edits = known.mismatches + missing.mismatches
        if ((known.contig, known.start, known.end, known.reverse) != existing
                or known.clip_left or known.clip_right or known.gap_cost or len(known.blocks) != 1
                or edits > maximum or missing.gap_cost or len(missing.blocks) != (2 if splice else 1)
                or not 0 < max(missing.clip_left, missing.clip_right) < minimum
                or min(missing.clip_left, missing.clip_right)):
            continue
        forward, reverse = sorted(hits, key=lambda hit: hit.reverse)
        if forward.end > reverse.start and (forward.start > reverse.start + forward.clip_left
                                            or forward.end > reverse.end + reverse.clip_right):
            continue
        matched = sum(end - start for hit in hits for start, end in hit.blocks) - edits
        if min(matched, score) >= floor:
            return [(score, span, *hits)]
    return []


def _rescue_chimeric_complete_pair(index, reads, maximum, rows):
    first, second = sorted(rows, key=lambda row: row.is_read2)
    if (first.reference_id != second.reference_id or first.is_reverse == second.is_reverse
            or first.is_read2 == second.is_read2
            or any(row.is_proper_pair or row.is_supplementary or len(row.cigartuples) != 1
                   or row.cigartuples[0][0] != 0 for row in rows)):
        return [], 0
    ranked = _legacy_window_transcripts(index, reads, maximum, include_secondary=True)
    if not ranked:
        return [], 0
    score, span, _, hits = ranked[0]
    if (not all(hits) or score < int(0.66 * sum(map(len, reads)))
            or (len(ranked) > 1 and ranked[1][0] >= score - 1)):
        return [], 0
    for hit, row in zip(hits, (first, second), strict=True):
        if ((hit.contig, hit.start, hit.end, hit.reverse)
                != (row.reference_id, row.reference_start, row.reference_end, row.is_reverse)
                or hit.clip_left or hit.clip_right or len(hit.blocks) != 1 or hit.gap_cost):
            return [], 0
    return [(score, span, *hits)], 0


def _rescue_gap_near_complete_mate(index, sequence, placements, anchors, maximum, mismatch_limit,
                                  clip_ends, scoring, ambiguous):
    """Test ordinary short gaps near a complete mate before emitting a split."""
    if bool(placements[0]) == bool(placements[1]) or scoring is None or scoring.max_segments != 2:
        return [], 0
    side = int(bool(placements[0]))
    supported = _expression_mate_anchor(placements[1 - side], 0)
    if not supported:
        complete = [hit for hit in placements[1 - side] if len(hit.blocks) == 1
                    and not (hit.gap_cost or hit.clip_left or hit.clip_right)]
        if not 1 < len(complete) <= 10 or len({(hit.contig, hit.reverse) for hit in complete}) != 1:
            return [], 0
        best_mismatches = min(hit.mismatches for hit in complete)
        candidates = set()
        for mate in complete:
            if mate.mismatches != best_mismatches or mate.mismatches > mismatch_limit:
                continue
            deletions = index.anchored_deletion_placements(
                sequence[side], anchors[side], mate, maximum, mismatch_limit - mate.mismatches,
                require_equivalent_splits=True)
            if deletions:
                first, second = ((mate,), deletions) if side else (deletions, (mate,))
                candidates.update(paired_candidates(first, second, ambiguous_bases=ambiguous,
                                                    max_mismatches=mismatch_limit))
        ranked = sorted(candidates, key=lambda item: (-item[0], item[1]))
        if not ranked or ranked[0][0] < sum(map(len, sequence)) - scoring.maximum_drop:
            return [], 0
        if len(ranked) > 1 and ranked[0][0] - ranked[1][0] <= scoring.separation:
            return [], 0
        return ranked[:1], 0
    mate = supported[0]
    if len(mate.blocks) != 1 or mate.mismatches > mismatch_limit:
        return [], 0
    remaining = mismatch_limit - mate.mismatches
    read = sequence[side]
    hits = index.anchored_deletion_placements(read, anchors[side], mate, maximum, remaining,
                                             require_equivalent_splits=True)
    hits.update(index.anchored_insertion_placements(read, anchors[side], mate, maximum, remaining))
    if not hits:
        # Cropping the genomic-right end leaves the retained seed offsets unchanged.
        for clip in range(1, min(clip_ends + 1, len(read))):
            cropped = read[:-clip] if mate.reverse else read[clip:]
            shortened = index.anchored_deletion_placements(cropped, anchors[side], mate, maximum, remaining,
                                                           require_equivalent_splits=True)
            if shortened:
                hits.update(replace(hit, clip_right=clip, gap_cigar=(*hit.gap_cigar, (4, clip))) for hit in shortened)
                break
    ordinary = {hit for hit in hits if max(hit.clip_left, hit.clip_right) <= clip_ends}
    first, second = ((mate,), ordinary) if side else (ordinary, (mate,))
    candidates, primary = _select_pairs(index, sequence, first, second, ambiguous, False, mismatch_limit)
    minimum = sum(map(len, sequence)) - scoring.maximum_drop
    return (candidates, primary) if candidates and candidates[primary][0] >= minimum else ([], 0)


def write_exact_star_pairs(index: StarSuffixIndex, reads: tuple[Path, ...], output: Path, *,
                           extend_annotated: bool = False, novel: bool = False,
                           noncanonical: bool = False, max_mismatches: int = 0,
                           multimapping: bool = False, clip_ends: int = 0,
                           max_indel: int = 0, chimeric: bool = False, keep_unpaired: bool = False,
                           keep_unmapped: bool | None = None,
                           chim_segment_min: int = 10, chim_read_gap: int = 3,
                           chim_scoring: ChimeraScoring | None = None, records=None, junction_output=None,
                           progress=None, junction_capacity=None, sort_sample=None) -> dict[str, int]:
    """Write paired alignments from the enabled stages as BAM."""
    if max_mismatches < 0 or clip_ends < 0 or chim_segment_min < 8 or chim_read_gap < 0:
        raise ValueError("Mismatch and soft clipping limits must be nonnegative")
    if not 0 <= max_indel < _INTRON_MIN:
        raise ValueError("A short STAR indel must be smaller than the minimum intron")
    if keep_unmapped is None:
        keep_unmapped = keep_unpaired
    header = {"HD": {"VN": "1.4", "SO": "unsorted"},
              "SQ": [{"SN": name, "LN": length} for name, length in zip(index.names, index.lengths, strict=True)]}
    total = written = 0
    expression = keep_unpaired and not chimeric and not keep_unmapped
    legacy_chimeric = (chimeric and keep_unmapped and not multimapping
                       and chim_scoring is not None and chim_scoring.max_segments == 2)
    # The two paired profiles are full short-read mappings. Exact matching,
    # clipped-end recovery and short indel searches below are for callers
    # that explicitly request the older, partial search stages.
    use_window_tables = (extend_annotated and novel and keep_unpaired
                         and ((expression and multimapping) or legacy_chimeric))
    if use_window_tables:
        profile = "chimeric" if chimeric else "expression"
        header["HD"].pop("SO")
        header["PG"] = [{"ID": "nextneopi-star", "PN": "nextneopi-workflow"}]
        header["CO"] = [f"nextneopi.star_alignment.write_exact_star_pairs profile={profile}"]
    stitch_limits = _CHIMERIC_STITCH_MISMATCHES if chimeric else _EXPRESSION_STITCH_MISMATCHES
    pair_mismatch_limit = max_mismatches if expression else None
    select_pairs = _select_chimeric_pairs if chimeric else _select_pairs
    place = index.annotated_placements if extend_annotated or novel or noncanonical else index.exact_placements
    with ExitStack() as inputs:
        if records is None:
            if len(reads) != 2:
                raise ValueError("Paired STAR alignment requires two FASTQs")
            if use_window_tables:
                from .star_paired_input import paired_records
                records = paired_records(inputs, reads)
            else:
                records = zip(*(inputs.enter_context(FastxFile(str(path))) for path in reads), strict=True)
        bam = inputs.enter_context(AlignmentFile(output, "wb", header=header))
        if sort_sample is not None:
            bam = sort_sample.wrap(bam)
        if junction_output is not None:
            from .star_junction_output import JunctionWriter
            bam = JunctionWriter(bam, index, junction_output, progress=progress, capacity=junction_capacity)
            inputs.callback(bam.finish)
        for left, right in records:
            if junction_output is not None:
                bam.advance()
            total += 1
            name = left.name.split("/", 1)[0]
            if name != right.name.split("/", 1)[0]:
                raise ValueError("STAR FASTQ mate identifiers differ")
            if use_window_tables:
                left, right = _clean_paired_input(left), _clean_paired_input(right)
            sequence = _search_bases(left), _search_bases(right)
            if use_window_tables:
                if not all(sequence):
                    raise ValueError("STAR requires a nonempty sequence for each mate")
                if sum(map(len, sequence)) + 1 > _PAIRED_QUERY_MAX:
                    raise ValueError("STAR paired query exceeds DEF_readSeqLengthMax including the spacer")
                # readLoad checks the original token (including '@') before
                # trimming the slash suffix from the copied first header.
                if len(left.name.encode("utf-8")) + 1 >= 50_000 - 1:
                    raise ValueError("STAR read name exceeds DEF_readNameLengthMax")
                if (left.quality is None) != (right.quality is None):
                    raise ValueError("STAR mate input formats differ")
                if any(read.quality is not None and len(read.quality) != len(read.sequence) for read in (left, right)):
                    raise ValueError("STAR FASTQ quality and sequence lengths differ")
                windows, pieces = _rescue_seed_windows(index, sequence)
                written += write_paired_windows(
                    index, bam, name, (left, right), tuple(read.translate(_ENCODE_UNKNOWN) for read in sequence),
                    max_mismatches, stitch_limits, windows, pieces, StarPlacement, segment_min=chim_segment_min,
                    read_gap=chim_read_gap, scoring=chim_scoring if chimeric else None)
                continue
            ambiguous = sum(item.count(b"N") + item.count(b"n") for item in sequence)
            a, b = place(sequence[0]), place(sequence[1])
            known_a, known_b = a, b
            selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
            # Expression records from the initial search also require a retained
            # window. STAR clears all windows when one overflows with anchors.
            check_rescued_windows = expression or (not selected and legacy_chimeric)
            if not selected and novel:
                a = a or index.annotated_placements(sequence[0], novel=True, mates=b)
                b = b or index.annotated_placements(sequence[1], novel=True, mates=a)
                selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
            if not selected and noncanonical:
                if not known_a:
                    a = index.annotated_placements(sequence[0], novel=True, noncanonical=True, mates=known_b)
                if not known_b:
                    b = index.annotated_placements(sequence[1], novel=True, noncanonical=True, mates=known_a or a)
                selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
            if not selected and max_mismatches > 0:
                a = set(a) | index.substitution_placements(sequence[0], max_mismatches, clip_ends=clip_ends)
                b = set(b) | index.substitution_placements(sequence[1], max_mismatches, clip_ends=clip_ends)
                selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
                if (expression and multimapping and not ambiguous and len(selected) == 1
                        and not _local_indexed_terminal_has_seed(index, sequence, selected[0][2:])):
                    selected, primary = _competing_stitched_expression_pairs(
                        index, sequence, selected, max_mismatches, require_retained=True)
                elif expression and multimapping and max_indel and not ambiguous and len(selected) == 1:
                    deletion = _competing_exact_expression_deletion(
                        index, sequence, selected[0], max_indel, max_mismatches)
                    if deletion:
                        side, hits = deletion
                        (a, b)[side].update(hits)
                        selected, primary = select_pairs(
                            index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
                elif expression and multimapping and max_indel and not ambiguous and len(selected) > 1:
                    lengths = tuple(map(len, sequence))
                    # An exact single-base insertion loses one aligned base and four gap points.
                    insertion_ceiling = sum(lengths) - 5 + _genomic_span_penalty(max(1, max(lengths) - 1))
                    if (insertion_ceiling > selected[primary][0] + 1
                            and all(all(hit.cigar == ((0, length),)
                                        for hit, length in zip(pair[2:], lengths, strict=True)) for pair in selected)):
                        alternatives, best = _retained_exact_insertion_multimappers(index, sequence, (a, b), max_indel)
                        if alternatives and alternatives[best][0] > selected[primary][0] + 1:
                            if len(alternatives) > 10:
                                continue
                            selected, primary = alternatives, best
            if not selected and max_indel > 0:
                acceptor_anchors = (defaultdict(set), defaultdict(set)) if chimeric else None
                anchors_a, anchors_b = index.indel_anchors(sequence, acceptor_anchors=acceptor_anchors)
                a = set(a) | index.one_indel_placements(sequence[0], max_indel, anchors=anchors_a)
                b = set(b) | index.one_indel_placements(sequence[1], max_indel, anchors=anchors_b)
                selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
                if (not selected and chimeric and not multimapping and keep_unmapped and not ambiguous
                        and chim_scoring is not None and chim_scoring.max_segments == 2
                        and any(tuple(op for op, _ in hit.cigar) == (0, 1, 0) for hits in (a, b) for hit in hits)):
                    alternatives, best = _retained_exact_insertion_multimappers(index, sequence, (a, b), max_indel)
                    if alternatives:
                        _write_unmapped_pair(bam, index, name, (left, right), alternatives[best][0], 0, "3")
                        continue
                report_competitors = expression and multimapping
                reject_competitors = (chimeric and keep_unmapped and not multimapping and chim_scoring is not None
                                      and chim_scoring.max_segments == 2)
                if len(selected) == 1 and not ambiguous and (report_competitors or reject_competitors):
                    alternatives, best = _retained_short_gap_pairs(
                        index, sequence, selected[0], (a, b), max_indel, max_mismatches)
                    if alternatives:
                        if reject_competitors:
                            score, _, first, second = alternatives[best]
                            _write_unmapped_pair(bam, index, name, (left, right), score,
                                                 first.mismatches + second.mismatches, "3")
                            continue
                        if len(alternatives) > 10:
                            continue
                        selected, primary = alternatives, best
                if expression and not selected:
                    for side, (exact, anchors) in enumerate(((known_b, anchors_a), (known_a, anchors_b))):
                        if len(exact) > 10:
                            continue
                        placements = a if side == 0 else b
                        for mate in exact:
                            if mate.mismatches or mate.clip_left or mate.clip_right or len(mate.blocks) != 1:
                                continue
                            placements.update(index.anchored_deletion_placements(
                                sequence[side], anchors, mate, max_indel, max_mismatches))
                    selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping,
                                                       pair_mismatch_limit)
            if not selected and max_indel > 0:
                a = set(a) | index.annotated_indel_placements(sequence[0], max_indel, known_b)
                b = set(b) | index.annotated_indel_placements(sequence[1], max_indel, known_a)
                selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
            if not selected and extend_annotated and max_mismatches > 0:
                a = a | index.annotated_placements(sequence[0], mates=b, max_mismatches=max_mismatches)
                b = b | index.annotated_placements(sequence[1], mates=a, max_mismatches=max_mismatches)
                selected, primary = select_pairs(index, sequence, a, b, ambiguous, multimapping, pair_mismatch_limit)
            if selected and check_rescued_windows:
                if not _rescue_pair_has_seed_window(index, sequence):
                    if keep_unmapped:
                        _write_unmapped_pair(bam, index, name, (left, right), 0, 0, "0")
                    continue
                check_rescued_windows = False
            if (chimeric and selected and max_mismatches > 0
                    and selected[primary][2].mismatches + selected[primary][3].mismatches > max_mismatches):
                chimera = _legacy_window_chimera(index, sequence, max_mismatches, chim_segment_min,
                                                 chim_read_gap, chim_scoring)
                if chimera is not None:
                    for row in _write_exact_paired_legacy_chimera(
                            index, bam.header, name, (left, right), *chimera):
                        bam.write(row)
                    continue
            if not selected and chimeric and max_indel:
                selected, primary = _rescue_chimeric_ordinary_indels(
                    index, sequence, (a, b), (anchors_a, anchors_b), max_indel, max_mismatches, ambiguous,
                    acceptor_anchors=acceptor_anchors)
                if not selected and check_rescued_windows and not ambiguous and bool(known_a) != bool(known_b):
                    mate_side = int(bool(known_b))
                    known_mates = (known_a, known_b)[mate_side]
                    if len(known_mates) == 1:
                        mate, = known_mates
                        recovered = _retained_same_window_insertion_cuts(
                            index, sequence, mate_side, mate, max_indel, max_mismatches)
                        if (len(recovered) == 1 and recovered[0][0] >= int(0.66 * sum(map(len, sequence)))
                                and max(recovered[0][3 - mate_side].clip_left,
                                        recovered[0][3 - mate_side].clip_right) > clip_ends):
                            selected, primary = recovered, 0
                if (selected and keep_unmapped and not multimapping and not ambiguous
                        and chim_scoring is not None and chim_scoring.max_segments == 2):
                    multiple = _competing_retained_insertion(index, sequence, selected[primary], max_indel,
                                                             max_mismatches)
                    if multiple is not None:
                        _write_unmapped_pair(bam, index, name, (left, right), *multiple, "3")
                        continue
                if not selected:
                    selected, primary = _rescue_gap_near_complete_mate(
                        index, sequence, (a, b), (anchors_a, anchors_b), max_indel, max_mismatches,
                        clip_ends, chim_scoring, ambiguous)
            if not selected and chimeric and max_indel and not ambiguous and any(
                    len(hit.gap_cigar) == 3 and hit.gap_cigar[1][0] == 1
                    and not (hit.mismatches or hit.clip_left or hit.clip_right) for arm in (a, b) for hit in arm):
                ordinary, best = _rescue_expression_anchored_deletions(
                    index, sequence, (a, b), (known_a, known_b), (anchors_a, anchors_b),
                    ambiguous, False, max_indel, max_mismatches)
                if ordinary:
                    hits = ordinary[best][2:]
                    if (all(not (hit.clip_left or hit.clip_right) for hit in hits)
                            and {op for hit in hits for op, _ in hit.cigar if op in (1, 2)} == {1, 2}):
                        selected, primary = ordinary, best
            if (expression and multimapping and max_mismatches > 0 and not ambiguous
                    and (not selected or any(hit.clip_left or hit.clip_right for hit in selected[primary][2:]))):
                long_pairs, long_primary = _rescue_long_spliced_window_pairs(index, sequence, max_mismatches, clip_ends)
                if long_pairs and (not selected or long_pairs[long_primary][0] > selected[primary][0]):
                    selected, primary = long_pairs, long_primary
            if not selected and keep_unpaired and not chimeric and not keep_unmapped and max_mismatches > 0:
                clipped_placements = _expression_end_lookup(index, sequence, max_mismatches, clip_ends)
                selected, primary = _rescue_expression_ends(index, sequence, known_a, known_b, ambiguous,
                                                            multimapping, max_mismatches, clipped_placements, clip_ends)
                if selected and max_indel:
                    selected, primary = _prefer_expression_anchored_insertion(
                        index, sequence, selected, primary, (anchors_a, anchors_b), ambiguous,
                        multimapping, max_indel, max_mismatches)
                if not selected and max_indel:
                    selected, primary = _rescue_expression_spliced_indel(index, sequence, a, b, ambiguous,
                                                                         multimapping, max_mismatches)
                if not selected:
                    anchor_a = _expression_mate_anchor(a, clip_ends)
                    anchor_b = _expression_mate_anchor(b, clip_ends)
                    if ((anchor_a and anchor_a[0] not in known_a) or (anchor_b and anchor_b[0] not in known_b)):
                        selected, primary = _rescue_expression_ends(index, sequence, anchor_a, anchor_b, ambiguous,
                                                                    multimapping, max_mismatches, clipped_placements,
                                                                    clip_ends)
                    if not selected:
                        selected, primary = _rescue_expression_both_ends(index, sequence, ambiguous, multimapping,
                                                                         max_mismatches, clipped_placements)
                        if ambiguous and max_indel and multimapping and len(selected) == 1:
                            insertion = _competing_ambiguous_shared_insertion(
                                index, sequence, selected[0], max_indel, max_mismatches)
                            if insertion:
                                selected, primary = insertion, 0
                    if not selected:
                        # Preserve the existing mapped-end fallback before local-seed rescue.
                        original_rows = tuple(_mapped_mate_records(index, bam.header, name, (left, right),
                                                                   sequence, (a, b), multimapping, max_mismatches))
                        if original_rows:
                            for row in original_rows:
                                bam.write(row)
                            continue
                        selected, primary = _rescue_expression_local_splice(index, sequence, a, b, ambiguous,
                                                                            multimapping, max_mismatches, clip_ends)
                    if not selected:
                        selected, primary = _rescue_expression_shared_spliced_window(
                            index, sequence, ambiguous, multimapping, max_mismatches, clip_ends)
                if not selected and max_indel:
                    selected, primary = _rescue_expression_anchored_deletions(
                        index, sequence, (a, b), (known_a, known_b), (anchors_a, anchors_b),
                        ambiguous, multimapping, max_indel, max_mismatches)
                if not selected and max_indel and multimapping and not ambiguous:
                    alternatives, best = _retained_short_gap_multimappers(
                        index, sequence, (a, b), max_indel, max_mismatches, gap_op=2, minimum_seed=1)
                    if len(alternatives) > 10:
                        continue
                    selected, primary = alternatives, best
                if not selected and max_indel:
                    selected, primary = _rescue_expression_anchored_insertions(
                        index, sequence, (known_a, known_b), (anchors_a, anchors_b),
                        ambiguous, multimapping, max_indel, max_mismatches)
                if not selected:
                    selected, primary = _rescue_expression_mixed_ends(
                        index, sequence, a, b, ambiguous, multimapping, max_mismatches, clip_ends,
                        clipped_placements)
                if not selected and novel:
                    selected, primary = _rescue_expression_novel_window(
                        index, sequence, (a, b), ambiguous, multimapping, max_mismatches)
                if not selected and multimapping:
                    selected, primary = _rescue_expression_window_pair(index, sequence, a, b, ambiguous, max_mismatches)
                if not selected:
                    selected, primary = _rescue_expression_outer_clip(
                        sequence, a, b, ambiguous, max_mismatches, clip_ends, index=index)
                if not selected and not ambiguous:
                    selected, primary = _rescue_expression_contiguous_window(
                        index, sequence, (a, b), max_mismatches, clip_ends)
                if not selected and max_indel and not ambiguous:
                    selected, primary = _rescue_expression_shared_deletion(
                        index, sequence, (anchors_a, anchors_b), max_indel, max_mismatches)
                if not selected and not ambiguous and multimapping:
                    selected, primary = _rescue_expression_mixed_ends(
                        index, sequence, a, b, ambiguous, multimapping, max_mismatches, clip_ends,
                        clipped_placements, retained_window=True)
                if not selected and not ambiguous and novel:
                    ordered = _legacy_window_transcripts(index, sequence, max_mismatches)
                    selected, primary = _rescue_expression_novel_short_mate(
                        index, sequence, ordered, multimapping, max_mismatches, clip_ends)
                    if not selected and multimapping:
                        selected, primary = _rescue_expression_repeated_novel(
                            index, sequence, ordered, max_mismatches, clip_ends)
                    if not selected and max_indel:
                        selected, primary = _expression_shared_spliced_deletion(
                            index, sequence, ordered, max_mismatches, clip_ends)
                    if not selected:
                        selected, primary = _rescue_expression_clipped_novel_mates(
                            index, sequence, ordered, multimapping, max_mismatches, clip_ends)
                    if not selected and multimapping:
                        selected, primary = _rescue_expression_projected_acceptor(
                            index, sequence, ordered, max_mismatches)
                    if not selected:
                        selected, primary = _rescue_expression_clipped_linear_window(
                            index, sequence, ordered, max_mismatches)
                    if not selected and multimapping:
                        selected, primary = _rescue_expression_repeated_linear_window(
                            index, sequence, ordered, max_mismatches)
                        if not selected and max_indel:
                            selected, primary = _rescue_expression_shared_insertion(
                                index, sequence, max_indel, max_mismatches)
                        if not selected:
                            selected, primary = _rescue_expression_single_clipped_window(
                                index, sequence, ordered, max_mismatches)
                    if not selected:
                        selected, primary = _rescue_expression_clipped_linear_window(
                            index, sequence, ordered, max_mismatches, late_clip=clip_ends)
                    if not selected:
                        selected, primary = _rescue_expression_retained_novel_pair(
                            index, sequence, max_mismatches, clip_ends, multimapping=multimapping)
                    if not selected:
                        selected, primary = _rescue_expression_retained_annotated_chain(
                            index, sequence, max_mismatches)
                    if not selected and max_indel:
                        selected, primary = _rescue_expression_insertion_with_clipped_mate(
                            index, sequence, max_indel, max_mismatches)
            if not selected and max_indel and not ambiguous:
                selected, primary = _retained_mixed_gap_pair(
                    index, sequence, max_indel, max_mismatches, chim_segment=chim_segment_min if chimeric else 0)
            if not selected:
                if keep_unpaired and not chimeric and not keep_unmapped:
                    for row in _mapped_mate_records(index, bam.header, name, (left, right), sequence, (a, b),
                                                     multimapping, max_mismatches):
                        bam.write(row)
                elif chimeric or keep_unpaired or keep_unmapped:
                    if (chimeric and keep_unmapped and not multimapping and not ambiguous
                            and chim_scoring is not None and chim_scoring.max_segments == 2):
                        _, retained = _rescue_seed_windows(index, sequence)
                        if not retained:
                            _write_unmapped_pair(bam, index, name, (left, right), 0, 0, "0")
                            continue
                        windows = _legacy_window_transcripts(index, sequence, max_mismatches, include_secondary=True)
                        multiple = _complete_multimapping_pair(windows, tuple(map(len, sequence)), max_mismatches)
                        if multiple is not None:
                            score, edits = multiple
                            if a and b:
                                # Ordinary mapping can already have a stronger pair of
                                # competing spliced transcripts, including novel junctions.
                                alternatives, best = ranked_paired_candidates(
                                    index, sequence, a, b, max_mismatches=max_mismatches)
                                if (len(alternatives) > 1 and alternatives[best][0] > score
                                        and all(not (hit.clip_left or hit.clip_right or hit.mismatches or hit.gap_cost)
                                                for hit in alternatives[best][2:])):
                                    score, _, first_hit, second_hit = alternatives[best]
                                    edits = first_hit.mismatches + second_hit.mismatches
                            _write_unmapped_pair(bam, index, name, (left, right), score, edits, "3")
                            continue
                    def short_paired_window(split_side, mate):
                        if chim_segment_min >= 14:
                            return None
                        # The other mate anchors the window even when it has mismatches
                        # or exons. The paired window enforces its mismatch budget.
                        return _legacy_window_chimera(
                            index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                            chim_scoring, split_side=split_side, requires_short_pair=True,
                            short_seed_mate=(1 - split_side, mate), spliced_arms=True,
                            stitch_retained=True, retained_indels=max_indel)

                    legacy_pair_rejections = []

                    def paired_window(side, leading, supplementary):
                        if side is None:
                            if max_indel and bool(a) != bool(b):
                                best = _expression_mate_anchor(a or b, 0)
                                if best:
                                    mate, split_side = best[0], int(bool(a))
                                    if _is_exact_annotated_chimeric_mate(index, mate, allow_multiple=True):
                                        recovered = _legacy_window_chimera(
                                            index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                                            chim_scoring, split_side=split_side, annotated_mate=(1 - split_side, mate))
                                        if recovered is not None:
                                            return _retained_chimeric_primary_insertion(
                                                index, sequence, recovered, max_indel, max_mismatches,
                                                chim_segment_min, chim_read_gap, chim_scoring)
                                    recovered = _legacy_split_with_insertion(
                                        index, sequence, split_side, mate, max_indel, chim_segment_min, chim_scoring)
                                    if recovered is not None:
                                        chimera, score = recovered
                                        return (*chimera, score)
                                    recovered = short_paired_window(split_side, mate)
                                    if recovered is not None:
                                        return recovered
                            if ambiguous or (a and b):
                                return None
                            recovered = _legacy_window_chimera(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring,
                                requires_short_pair=True)
                            if recovered is not None or not max_indel or bool(a) == bool(b):
                                return recovered
                            best = _expression_mate_anchor(a or b, 0)
                            if not best:
                                return None
                            mate, split_side = best[0], int(bool(a))
                            if _is_exact_annotated_chimeric_mate(index, mate) and chim_segment_min < 14:
                                recovered = _legacy_window_chimera(
                                    index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                                    chim_scoring, split_side=split_side, spliced_arms=True,
                                    short_seed_mate=(1 - split_side, mate))
                                if recovered is not None:
                                    return recovered
                            recovered = _legacy_window_chimera(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                                chim_scoring, split_side=split_side, spliced_arms=True)
                            if recovered is not None:
                                return recovered
                            return _legacy_window_chimera(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                                chim_scoring, split_side=split_side, spliced_arms=True,
                                arm_budget_mate=(1 - split_side, mate))
                        if max_indel and not (a or b):
                            attached = _legacy_annotated_mate_attachment(
                                index, sequence, (anchors_a, anchors_b), acceptor_anchors,
                                max_indel, max_mismatches, chim_scoring, side, leading, supplementary)
                            if attached is not None:
                                chimera, score = attached
                                return (*chimera, score)
                        if (leading.contig != supplementary.contig and len(leading.blocks) > 1
                                and not _passes_spliced_mate_coverage(leading, len(sequence[side]))):
                            anchor = _expression_mate_anchor(a if side else b, 0)
                            if anchor:
                                recovered = short_paired_window(side, anchor[0])
                                if recovered is not None:
                                    return recovered
                        if (leading.contig != supplementary.contig and len(leading.blocks) == 1
                                and len(supplementary.blocks) > 1 and not (leading.gap_cost or supplementary.gap_cost)):
                            # The single-read rescue can propose a splice with too little
                            # mate coverage. Compare complete transcripts in the paired windows.
                            retained = _legacy_window_chimera(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                                chim_scoring, split_side=side, spliced_arms=True, stitch_retained=True,
                                retained_indels=max_indel,
                                legacy_pair_rejections=legacy_pair_rejections if legacy_chimeric else None)
                            if retained is not None:
                                return retained
                        if any(len(hit.blocks) != 1 or hit.gap_cost for hit in (leading, supplementary)):
                            return None
                        ordinary = _legacy_window_chimera(index, sequence, max_mismatches,
                                                          chim_segment_min, chim_read_gap, chim_scoring,
                                                          split_side=side, same_contig_gap=_MAX_WINDOW_GAP)
                        return _prefer_annotated_chimeric_main(
                            index, sequence, ordinary, (known_a, known_b), max_mismatches,
                            chim_segment_min, chim_read_gap, chim_scoring)

                    rows = tuple(fallback_records(index, bam.header, name, (left, right), (a, b),
                                                  chimeric=chimeric, minimum=chim_segment_min,
                                                  mismatch_limit=max_mismatches, gap_limit=chim_read_gap,
                                                  scoring=chim_scoring,
                                                  paired_window=paired_window if chimeric and max_mismatches else None))
                    if legacy_pair_rejections:
                        pair = legacy_pair_rejections[0]
                        score, _, first, second = pair
                        edits = first.mismatches + second.mismatches
                        aligned = sum(length for hit in (first, second) for op, length in hit.cigar if op == 0)
                        score_floor = int(0.66 * sum(map(len, sequence)))
                        if score < score_floor or aligned - edits < score_floor:
                            _write_unmapped_pair(bam, index, name, (left, right), score, edits, "1")
                            continue
                        # A rejected chimera leaves the ordinary paired alignment in place.
                        ranked = _legacy_window_transcripts(
                            index, sequence, max_mismatches, spliced_arms=True, stitch_retained=True,
                            retained_indels=max_indel, stitch_limits=_CHIMERIC_STITCH_MISMATCHES,
                            include_secondary=True)
                        if (ranked and ranked[0][0] == score and ranked[0][3] == (first, second)
                                and (len(ranked) == 1 or ranked[1][0] < score - 1)):
                            selected, primary = [pair], 0
                    split = tuple(row for row in rows if row.has_tag("SA"))
                    if (not selected and chimeric and keep_unmapped and not multimapping and not ambiguous
                            and chim_scoring is not None and chim_scoring.max_segments == 2):
                        decision = _retained_legacy_pair_decision(
                            index, sequence, rows, split, max_mismatches, chim_segment_min,
                            chim_read_gap, chim_scoring, max_indel)
                        if decision is not None:
                            kind, payload = decision
                            if kind == "unmapped":
                                _write_unmapped_pair(bam, index, name, (left, right), *payload)
                                continue
                            if kind == "chimeric":
                                for row in _write_exact_paired_legacy_chimera(
                                        index, bam.header, name, (left, right), *payload):
                                    bam.write(row)
                                continue
                            selected, primary = [payload], 0
                    if (not selected and chimeric and max_mismatches and not ambiguous and split
                            and len({row.reference_id for row in split}) == 2
                            and not any(row.is_proper_pair for row in split)):
                        selected, primary = _rescue_clipped_chimeric_pair(
                            index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring, rows)
                    if (not selected and chimeric and not ambiguous and not multimapping
                            and max_mismatches and bool(a) != bool(b)
                            and chim_scoring is not None and chim_scoring.max_segments == 2):
                        anchors = _expression_mate_anchor(a or b, 0)
                        if anchors and len(anchors[0].blocks) > 2 and _is_exact_annotated_chimeric_mate(
                                index, anchors[0], allow_multiple=True):
                            side = int(bool(a))
                            mate = anchors[0]
                            anchor = (1 - side, mate)
                            options = dict(annotated_mate=anchor, arm_budget_mate=anchor, spliced_arms=True)
                            ranked = _legacy_window_transcripts(index, sequence, max_mismatches,
                                                                include_secondary=True, **options)
                            if ranked:
                                score, span, _, pair = ranked[0]
                                if (pair[1-side] == mate and pair[side] is not None and len(pair[side].blocks) > 1
                                        and score >= int(0.66 * sum(map(len, sequence)))
                                        and (len(ranked) == 1 or ranked[1][0] < score - 1)
                                        and _legacy_window_chimera(
                                            index, sequence, max_mismatches, chim_segment_min,
                                            chim_read_gap, chim_scoring, split_side=side,
                                            same_contig_gap=_MAX_WINDOW_GAP, **options) is None):
                                    selected, primary = [(score, span, *pair)], 0
                    if not selected and chimeric and not split and max_indel and not ambiguous:
                        mapped = [row for row in rows if not row.is_unmapped]
                        if len(mapped) == 1:
                            selected, primary = _rescue_compound_window_mate(
                                index, sequence, mapped[0], (a, b), max_mismatches)
                        if len(mapped) == 1 and not selected:
                            recovery = _legacy_supplementary_insertion(
                                index, sequence, int(mapped[0].is_read2), max_mismatches,
                                max_indel, chim_segment_min, chim_scoring)
                            if recovery is not None:
                                for row in _write_exact_paired_legacy_chimera(
                                        index, bam.header, name, (left, right), *recovery):
                                    bam.write(row)
                                continue
                    if (not selected and chimeric and not ambiguous and max_mismatches
                            and chim_scoring is not None and chim_scoring.max_segments == 2
                            and not split and len(rows) == 2 and all(row.is_unmapped for row in rows)):
                        ordinary = _ordinary_spliced_inner_clips(index, sequence, max_mismatches,
                                                               chim_segment_min, clip_ends)
                        if ordinary is None:
                            ordinary = _ordinary_spliced_inner_clips(index, sequence, max_mismatches,
                                                                   chim_segment_min, clip_ends, noncanonical=True)
                        if ordinary is not None:
                            selected, primary = [ordinary], 0
                    if not selected and chimeric and ambiguous:
                        recovered = _reattach_retained_window_chimera(
                            index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring, split)
                        if recovered is not None:
                            for row in _write_exact_paired_legacy_chimera(
                                    index, bam.header, name, (left, right), *recovered):
                                bam.write(row)
                            continue
                    if not selected and chimeric and not ambiguous:
                        recovered = None
                        if max_indel and len(split) == 4:
                            recovered = _rescue_chimeric_insertion_mate(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring,
                                split, max_indel, clip_ends)
                        if recovered is None:
                            recovered = _rescue_chimeric_primary_pair(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring, (a, b), split,
                                allow_spliced_split=len(rows) == 2 and all(row.is_unmapped for row in rows),
                                allow_reversed_novel=len(rows) == 2 and not split and sum(row.is_unmapped for row in rows) == 1)
                        if recovered is None:
                            recovered = _clipped_spliced_primary_window(
                                index, sequence, rows, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring)
                        if (recovered is None and max_indel and len(rows) == 2
                                and all(row.is_unmapped for row in rows)):
                            recovered = _rescue_unmapped_chimeric_insertion_mate(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring, max_indel)
                        if recovered is None and len(rows) == 2 and all(row.is_unmapped for row in rows):
                            recovered = _legacy_window_chimera(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring,
                                requires_short_pair=True, spliced_arms=True, same_contig_gap=_MAX_WINDOW_GAP,
                                retained_chain=True)
                            if recovered is None:
                                ranked = _legacy_window_transcripts(index, sequence, max_mismatches,
                                                                    spliced_arms=True, include_secondary=True)
                                if ranked and all(ranked[0][3]):
                                    # A near-complete linear mate anchors the window even when its
                                    # terminal base was clipped before the opposite splice was stitched.
                                    anchors = [(side, hit) for side, hit in enumerate(ranked[0][3])
                                               if len(hit.blocks) == 1 and not (hit.mismatches or hit.gap_cost)
                                               and 0 < hit.clip_left + hit.clip_right < chim_segment_min]
                                    if len(anchors) == 1:
                                        side, anchor = anchors[0]
                                        candidate = _legacy_window_chimera(
                                            index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                                            chim_scoring, split_side=1 - side, spliced_arms=True,
                                            arm_budget_mate=(side, anchor), allow_annotated_read_gap=True)
                                        if candidate is not None and len(candidate[2].blocks) > 1:
                                            recovered = candidate
                        if recovered is not None:
                            ordinary = _retained_spliced_ordinary_before_split(
                                index, sequence, recovered, max_mismatches, chim_segment_min)
                            if ordinary is not None:
                                selected, primary = [ordinary], 0
                            else:
                                for row in _write_exact_paired_legacy_chimera(
                                        index, bam.header, name, (left, right), *recovered):
                                    bam.write(row)
                                continue
                    if (not selected and chimeric and keep_unmapped and max_indel and max_mismatches
                            and not any(row.is_proper_pair for row in split)):
                        short = _legacy_short_pair(index, sequence, rows, (anchors_a, anchors_b), max_mismatches,
                                                   chim_segment_min, chim_read_gap, chim_scoring, max_indel=max_indel)
                        if short is not None:
                            score, mismatches = short
                            _write_unmapped_pair(bam, index, name, (left, right), score, mismatches, "1")
                            continue
                    if not selected and chimeric and split and not ambiguous:
                        if keep_unmapped:
                            multiple = _retained_terminal_splice_multimap(
                                index, sequence, rows, split, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring)
                            if multiple is not None:
                                _write_unmapped_pair(bam, index, name, (left, right), *multiple, "3")
                                continue
                        selected = _rescue_partial_ordinary_pair(
                            index, sequence, rows, split, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring)
                        primary = 0
                    if not selected and chimeric and not split and not ambiguous:
                        selected, primary = _rescue_chimeric_ordinary_mate(
                            index, sequence, max_mismatches, chim_segment_min, rows)
                        if selected and keep_unmapped and len(rows) == 2 and any(row.is_unmapped for row in rows):
                            multiple = _retained_novel_clipped_multimap(
                                index, sequence, selected[primary], (a, b), max_mismatches, chim_segment_min)
                            if multiple is not None:
                                _write_unmapped_pair(bam, index, name, (left, right), *multiple, "3")
                                continue
                        if not selected:
                            selected, primary = _rescue_retained_novel_chimeric_mate(
                                index, sequence, rows, (a, b), max_mismatches, chim_segment_min)
                        if not selected and max_indel and len(rows) == 2:
                            mapped = [row for row in rows if not row.is_unmapped]
                            if len(mapped) == 1:
                                ordinary = _retained_terminal_deletion_pair(
                                    index, sequence, max_mismatches, max_indel, mapped=mapped[0])
                                if ordinary is not None:
                                    selected, primary = [ordinary], 0
                    if (not selected and not split and chimeric and keep_unmapped and not multimapping
                            and not ambiguous and chim_scoring is not None and chim_scoring.max_segments == 2
                            and len(rows) == 2 and any(row.is_unmapped for row in rows)):
                        ranked = _legacy_window_transcripts(index, sequence, max_mismatches, spliced_arms=True,
                                                            include_secondary=True, stitch_retained=True,
                                                            retained_indels=max_indel,
                                                            stitch_limits=_CHIMERIC_STITCH_MISMATCHES)
                        score_floor = int(0.66 * sum(map(len, sequence)))
                        if ranked and all(ranked[0][3]) and ranked[0][0] >= score_floor:
                            score, span, _, (first, second) = ranked[0]
                            if not any(candidate[0] >= score - 1 and all(candidate[3]) for candidate in ranked[1:]):
                                if any(max(h.clip_left, h.clip_right) >= chim_segment_min for h in (first, second)):
                                    recovered = _legacy_window_chimera(
                                        index, sequence, max_mismatches, chim_segment_min, chim_read_gap,
                                        chim_scoring, spliced_arms=True, same_contig_gap=_MAX_WINDOW_GAP,
                                        allow_annotated_read_gap=True, stitch_retained=True,
                                        retained_indels=max_indel, ordinary_window_split=True)
                                    if recovered is not None:
                                        for row in _write_exact_paired_legacy_chimera(
                                                index, bam.header, name, (left, right), *recovered):
                                            bam.write(row)
                                        continue
                                selected, primary = [(score, span, first, second)], 0
                        elif ranked:
                            recovered = _legacy_window_chimera(
                                index, sequence, max_mismatches, chim_segment_min, chim_read_gap, chim_scoring,
                                spliced_arms=True, requires_short_pair=True, same_contig_gap=_MAX_WINDOW_GAP,
                                stitch_retained=True, retained_indels=max_indel)
                            if recovered is not None:
                                for row in _write_exact_paired_legacy_chimera(
                                        index, bam.header, name, (left, right), *recovered):
                                    bam.write(row)
                                continue
                    if not selected:
                        if (chimeric and keep_unmapped and chim_scoring is not None and chim_scoring.max_segments == 2
                                and len(rows) == 2 and all(row.is_unmapped for row in rows)):
                            windows, retained = _rescue_seed_windows(index, sequence)
                            if not retained:
                                # STAR clears nW when a window overflows with anchored seeds.
                                _write_unmapped_pair(bam, index, name, (left, right), 0, 0, "0")
                                continue
                            ranked = _legacy_window_transcripts(index, sequence, max_mismatches,
                                                                spliced_arms=True, include_secondary=True)
                            if not ambiguous:
                                long_pairs, best = _rescue_long_spliced_window_pairs(
                                    index, sequence, max_mismatches, clip_ends, include_short=True)
                                if long_pairs:
                                    score, _, first, second = long_pairs[best]
                                    # STAR mappedFilter checks the minimum score before the multimapping limit.
                                    if score < int(0.66 * sum(map(len, sequence))):
                                        _write_unmapped_pair(bam, index, name, (left, right), score,
                                                             first.mismatches + second.mismatches, "1")
                                        continue
                            multiple = _complete_multimapping_pair(
                                ranked, tuple(map(len, sequence)), max_mismatches, allow_splicing=True,
                                uncalled=sum(len(read.translate(None, _BASES)) for read in sequence))
                            if multiple is None and not ambiguous:
                                multiple = _retained_chain_multimapping_score(index, sequence, ranked, retained)
                            if multiple is None and max_indel and not ambiguous:
                                alternatives, best = _retained_short_gap_multimappers(
                                    index, sequence, (a, b), max_indel, max_mismatches, gap_op=1, allow_clipping=True)
                                if alternatives:
                                    score, _, first, second = alternatives[best]
                                    multiple = score, first.mismatches + second.mismatches
                            if multiple is not None:
                                _write_unmapped_pair(bam, index, name, (left, right), *multiple, "3")
                                continue
                            if not ambiguous:
                                short = _retained_short_gap_pair(
                                    index, sequence, windows, retained, ranked, max_mismatches, max_indel,
                                    chim_segment_min, chim_read_gap, chim_scoring)
                                if short is not None:
                                    _write_unmapped_pair(bam, index, name, (left, right), *short, "1")
                                    continue
                        if (chimeric and keep_unmapped and not multimapping and not ambiguous and not split
                                and len(rows) == 2 and chim_scoring is not None and chim_scoring.max_segments == 2):
                            encompassing = _retained_encompassing_chimera(
                                index, sequence, rows, max_mismatches, chim_segment_min, chim_scoring, max_indel)
                            if encompassing is not None:
                                score, hits = encompassing
                                if all(hits):
                                    for side, read in enumerate((left, right)):
                                        bam.write(_alignment_row(index, bam.header, name, read, hits[side], hits[1 - side],
                                                                 side, standard_chimeric=True, first_read=left))
                                else:
                                    edits = sum(hit.mismatches for hit in hits if hit is not None)
                                    _write_unmapped_pair(bam, index, name, (left, right), score, edits, "1")
                                continue
                        if legacy_chimeric and not split and len(rows) == 2 and any(row.is_unmapped for row in rows):
                            pair = _finish_unpaired_window(bam, index, name, (left, right), sequence,
                                                           max_mismatches, max_indel)
                            if pair is None:
                                continue
                            selected, primary = [pair], 0
                        else:
                            for row in rows:
                                if keep_unmapped or not row.is_unmapped:
                                    bam.write(row)
                if not selected:
                    continue
            if check_rescued_windows and not _rescue_pair_has_seed_window(index, sequence):
                if keep_unmapped:
                    _write_unmapped_pair(bam, index, name, (left, right), 0, 0, "0")
                continue
            count = len(selected)
            if count == 1 and max_indel and not ambiguous:
                report_competitors = expression and multimapping
                reject_competitors = (chimeric and keep_unmapped and not multimapping and chim_scoring is not None
                                      and chim_scoring.max_segments == 2)
                if report_competitors or reject_competitors:
                    alternatives, best = _retained_short_gap_pairs(
                        index, sequence, selected[0], (a, b), max_indel, max_mismatches, gap_op=2)
                    if alternatives:
                        if reject_competitors:
                            score, _, first, second = alternatives[best]
                            _write_unmapped_pair(bam, index, name, (left, right), score,
                                                 first.mismatches + second.mismatches, "3")
                            continue
                        if len(alternatives) > 10:
                            continue
                        selected, primary = alternatives, best
                        count = len(selected)
            if expression and count == 1 and clip_ends:
                chained = _chain_spliced_mate(index, sequence, selected[0], max_mismatches, clip_ends)
                pair = chained or selected[0]
                if not ambiguous and max_indel and max_mismatches:
                    pair = _prefer_unique_inserted_pair(index, sequence, pair, max_indel, max_mismatches)
                    pair = _prefer_supported_deleted_pair(index, sequence, pair, max_indel, max_mismatches, clip_ends)
                if not ambiguous:
                    pair = _clip_single_terminal_mismatch(index, sequence, pair, clip_ends)
                    pair = _clip_seed_anchored_end(index, sequence, pair, clip_ends, max_mismatches)
                    pair = _clip_seed_anchored_end(index, sequence, pair, clip_ends, max_mismatches, leading=True)
                    pair = _rerank_linear_overlap(index, sequence, pair, max_mismatches)
                    pair = _rerank_terminal_novel_splice(index, sequence, pair, max_mismatches)
                    pair = _rerank_seed_extensions(index, sequence, pair, max_mismatches)
                    if max_indel and max_mismatches:
                        deletion = _retained_terminal_deletion_pair(
                            index, sequence, max_mismatches, max_indel, previous=pair)
                        if deletion is not None:
                            pair = deletion
                score, span, left_hit, right_hit = pair
                left_hit, right_hit = _clip_expression_pair_overlap(index, sequence, left_hit, right_hit, clip_ends)
                selected = [(score, span, left_hit, right_hit)]
                if not ambiguous:
                    restored = _rescue_short_annotated_terminal(index, sequence, selected[0], max_mismatches)
                    if restored is not None:
                        score, span, left_hit, right_hit = restored
                        selected = [restored]
                    if max_indel and max_mismatches:
                        improved = _retained_short_terminal_insertion(
                            index, sequence, selected[0], max_indel, max_mismatches, multimapping=multimapping)
                        best = 0
                        if not improved and multimapping:
                            improved, best = _retained_clipped_expression_insertion_cuts(
                                index, sequence, selected[0], max_indel, max_mismatches)
                        if improved:
                            selected, primary = improved, best
                            count = len(selected)
                            score, span, left_hit, right_hit = selected[best]
                if (all(h.clip_left or h.clip_right for h in (left_hit, right_hit))
                        and any(len(h.blocks) > 1 for h in (left_hit, right_hit))):
                    _, retained = _rescue_seed_windows(index, sequence)
                    if retained is None:
                        continue
                if (novel and multimapping and not ambiguous and _expression_novel_multimap_excess(
                        index, sequence, selected[0], max_mismatches, clip_ends)):
                    continue
                if multimapping and not ambiguous and count == 1:
                    selected, primary = _competing_stitched_expression_pairs(
                        index, sequence, selected, max_mismatches)
                    if len(selected) == 1 and max_indel:
                        terminal_choices = _competing_retained_terminal_deletion(
                            index, sequence, selected[0], max_mismatches)
                        if terminal_choices:
                            selected, primary = terminal_choices, 0
                    count = len(selected)
                    if not count:
                        continue
            elif chimeric and count == 1 and clip_ends and not ambiguous:
                if max_indel and keep_unmapped and not multimapping and chim_scoring is not None and chim_scoring.max_segments == 2:
                    competing = _retained_same_window_insertion_competes(
                        index, sequence, selected[0], max_indel, max_mismatches)
                    if competing is not None:
                        _write_unmapped_pair(bam, index, name, (left, right), *competing, "3")
                        continue
                pair = _prefer_budgeted_linear_pair(index, sequence, selected[0], max_mismatches)
                pair = _prefer_retained_clipped_novel_splice(index, sequence, pair, max_mismatches)
                pair = _prefer_retained_short_annotated_end(index, sequence, pair, max_mismatches)
                pair = _clip_unseeded_terminal_deletion(index, sequence, pair, max_mismatches)
                pair = _clip_seed_anchored_end(index, sequence, pair, clip_ends, max_mismatches, ties_only=True)
                pair = _clip_seed_anchored_end(
                    index, sequence, pair, clip_ends, max_mismatches, leading=True, ties_only=True)
                selected = [pair]
                if legacy_chimeric and max_mismatches > 0:
                    split = _retained_split_after_ordinary_pair(
                        index, sequence, pair, max_mismatches, chim_segment_min, chim_read_gap,
                        chim_scoring, max_indel)
                    if split is not None:
                        for row in _write_exact_paired_legacy_chimera(index, bam.header, name, (left, right), *split):
                            bam.write(row)
                        continue
            if expression or legacy_chimeric:
                # Chimeric records have already been emitted. Only the winning
                # ordinary transcript determines whether all its alternatives pass.
                score, _, first, second = selected[primary]
                reason = _ordinary_filter_reason(index, sequence, score, (first, second), max_mismatches,
                                                 count, 10 if multimapping else 1)
                if reason is not None:
                    if keep_unmapped:
                        _write_unmapped_pair(bam, index, name, (left, right), max(0, score),
                                             first.mismatches + second.mismatches, reason)
                    continue
            written += 1
            mapq = (0, 255, 3, 1, 1)[count] if count < 5 else 0
            for number, (score, span, a, b) in enumerate(selected):
                for side, (read, placement, mate) in enumerate(((left, a, b), (right, b, a))):
                    row = AlignedSegment(bam.header)
                    row.query_name = name
                    row.flag = 3 | (0x40 if side == 0 else 0x80) | (0x10 if placement.reverse else 0x20)
                    if number != primary:
                        row.flag |= 0x100
                    if _failed_qc(left):
                        row.flag |= 0x200
                    row.reference_id = row.next_reference_id = placement.contig
                    row.reference_start, row.next_reference_start = placement.start, mate.start
                    row.mapping_quality, row.template_length = mapq, -span if placement.reverse else span
                    row.cigartuples = placement.cigar
                    row.query_sequence = read.sequence.translate(_RC)[::-1] if placement.reverse else read.sequence
                    if read.quality is not None:
                        row.query_qualities = qualitystring_to_array(read.quality[::-1] if placement.reverse else read.quality)
                    row.set_tags((("NH", count), ("HI", number + 1), ("AS", score), ("nM", a.mismatches + b.mismatches)))
                    if chimeric:
                        row.set_tag("NM", alignment_edit_distance(index, placement, row.query_sequence))
                    bam.write(row)
    return {"input_pairs": total, "written_pairs": written}


_SEQUENCE_CONTROLS = dict.fromkeys(range(32))


def _clean_paired_input(read):
    """Apply readLoad's sequence-line cleanup before checking quality length."""
    if read.sequence.isprintable():
        return read
    from types import SimpleNamespace
    return SimpleNamespace(name=read.name, comment=read.comment, quality=read.quality,
                           sequence=read.sequence.translate(_SEQUENCE_CONTROLS))


def write_single_star_reads(index, reads: Path | None, output: Path, *, max_mismatches=3, clip_ends=3, max_indel=3,
                            chimeric=True, keep_unmapped=True, chim_segment_min=10, chim_read_gap=3,
                            chim_scoring=None, records=None, junction_output=None):
    header = {"HD": {"VN": "1.4", "SO": "unsorted"},
              "SQ": [{"SN": name, "LN": length} for name, length in zip(index.names, index.lengths, strict=True)]}
    with ExitStack() as inputs:
        if records is None:
            if reads is None:
                raise ValueError("Single-end STAR alignment requires a FASTQ")
            records = inputs.enter_context(FastxFile(str(reads)))
        bam = inputs.enter_context(AlignmentFile(output, "wb", header=header))
        if junction_output is not None:
            from .star_junction_output import JunctionWriter
            bam = JunctionWriter(bam, index, junction_output)
            inputs.callback(bam.finish)
        for read in records:
            if junction_output is not None:
                bam.advance()
            sequence = _search_bases(read)
            placements = index.annotated_placements(sequence, novel=True)
            if not placements and max_mismatches:
                placements = index.substitution_placements(sequence, max_mismatches, clip_ends=clip_ends)
            if not placements and max_indel:
                placements = index.one_indel_placements(sequence, max_indel)
            name = read.name.split("/", 1)[0]
            for row in fallback_records(index, bam.header, name, (read,), (placements,), chimeric=chimeric,
                                        minimum=chim_segment_min, mismatch_limit=max_mismatches, gap_limit=chim_read_gap,
                                        scoring=chim_scoring):
                if keep_unmapped or not row.is_unmapped:
                    bam.write(row)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=Path)
    parser.add_argument("read1", type=Path)
    parser.add_argument("read2", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--annotated", action="store_true", help="Extend through multiple annotated junctions")
    parser.add_argument("--novel", action="store_true", help="Search for canonical junctions beyond the annotation")
    parser.add_argument("--noncanonical", action="store_true", help="Also search for noncanonical junctions")
    parser.add_argument("--max-mismatches", type=int, default=0)
    parser.add_argument("--clip-ends", type=int, default=0)
    parser.add_argument("--max-indel", type=int, default=0)
    parser.add_argument("--multimapping", action="store_true")
    options = parser.parse_args()
    with StarSuffixIndex.open(options.index) as index:
        report = write_exact_star_pairs(index, (options.read1, options.read2), options.output,
                                        extend_annotated=options.annotated, novel=options.novel,
                                        noncanonical=options.noncanonical, max_mismatches=options.max_mismatches,
                                        clip_ends=options.clip_ends, multimapping=options.multimapping,
                                        max_indel=options.max_indel)
    print(json.dumps(report))


if __name__ == "__main__":
    main()
