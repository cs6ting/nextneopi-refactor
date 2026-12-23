"""Collect RNA fusion candidates from STAR chimeric BAM evidence."""

from array import array
from collections import Counter, defaultdict
from bisect import bisect_left, bisect_right
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from ctypes import c_float
import csv
from dataclasses import dataclass, field, replace
from functools import lru_cache, partial
from gzip import open as open_gzip
from itertools import chain, pairwise, takewhile
from math import expm1, floor, log1p
from multiprocessing import get_context
from pathlib import Path
import re

from pysam import AlignmentFile, FastaFile, VariantFile

from .coding_sequence import translate
from .fusion_reference import COMPLEMENT
from .fusion_relative_partners import _active_key_order, relative_partner_graph as _relative_partner_graph
from .fusion_confidence import (
    assign_fusion_confidence, direction_window, filter_fusions_without_genomic_support, fragment_coverage,
)
from .fusion_fragment_length import estimate_gap_limit, index_padding, mean_read_length, signed_gap
from .fusion_multimappers import AlignmentHit, FusionHitGroups, alignment_score, original_qname, physical_label, ranked_hits
from .fusion_tandem_recovery import DuplicationRate, recover_tandem
from .fusion_in_vitro import expression_cutoff, rt_artifact, rt_breakpoint_counts, rt_clipped_count
from .fusion_annotation_cache import cached_gene_annotation
from .fusion_contig_filters import contig_filter_reason, contig_matches, contig_patterns, viral_contig_filters
from .fusion_optional_annotations import OptionalFusionAnnotations
from .fusion_protein_output import FusionProteinTarget, fusion_protein_calls
from .fusion_read_consensus import ProperMatePair
from .fusion_realign import FusionRealigner, PendingRealignments, SeedWindows
from .fusion_gtf import _contig as _annotation_contig, load_gene_set_order, transcript_models

try:
    import numpy as np

    from ._fusion_seed_array import has_repeated_trimer, homologous_by_sampled_words
    from .fusion_rule_array import point_filter
except ImportError:
    has_repeated_trimer = None
    homologous_by_sampled_words = None
    point_filter = None


_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
_BIN = 65536
_COVERAGE_WINDOW = 20
_PARALLEL_FUSION_SCAN_MIN_BAM_BYTES = 64 * 1024
_COVERAGE_SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800
_REFERENCE_TILE_SIZE = 8192
_HOMOLOGY_BASE_CODES = bytes.maketrans(b"ACGTN", bytes(range(5)))
_ENTROPY_BASE_CODES = bytes({67: 1, 71: 2, 84: 3}.get(code, 0) for code in range(256))
ARRIBA_FALLBACK_MATE_DISTANCE = 200
ARRIBA_INTERESTING_CONTIGS = (*(str(i) for i in range(1, 23)), "X", "Y", "AC_*", "NC_*")
_COLUMNS = ("gene1", "gene2", "breakpoint1", "breakpoint2", "direction1", "direction2",
            "split_reads", "discordant_mates", "filter", "fusion_id", "gene_id1", "gene_id2",
            "split_reads1", "split_reads2", "site1", "site2", "event_type", "confidence",
            "expected_support", "genomic_breakpoint1", "genomic_breakpoint2", "coverage1", "coverage2", "rescued_by",
            "arriba_site1", "arriba_site2", "arriba_type", "arriba_filters",
            "arriba_genomic_breakpoint1", "arriba_genomic_breakpoint2",
            "transcript_id1", "transcript_id2", "reading_frame", "fusion_transcript", "peptide_sequence",
            "read_identifiers", "strand1(gene/fusion)", "strand2(gene/fusion)", "tags", "retained_protein_domains")
_NO_TRANSCRIPT = (".",) * 5
_NO_OPTIONAL_ANNOTATIONS = (".", ".")
_REGION = re.compile(r"([+-]?)(.+):(\d+)(?:-(\d+))?$")
_BREAKEND = re.compile(r"\[([^\[\]]+):(\d+)\[|\]([^\[\]]+):(\d+)\]")
_BLACKLIST_SPECIAL = frozenset(("any", "split_read_donor", "split_read_acceptor", "split_read_any",
                                "discordant_mates", "read_through", "low_support", "filter_spliced",
                                "not_both_spliced"))
_BLACKLIST_RANGE_BIN = 16_384
_ARRIBA_SUBSAMPLING_THRESHOLD = 300
_FILTERS = frozenset("""
duplicates uninteresting_contigs viral_contigs top_expressed_viral_contigs low_coverage_viral_contigs
read_through inconsistently_clipped homopolymer small_insert_size long_gap same_gene hairpin
mismatches low_entropy multimappers merge_adjacent non_coding_neighbors intragenic_exonic
min_support relative_support internal_tandem_duplication intronic known_fusions in_vitro spliced
select_best marginal_read_through many_spliced no_genomic_support blacklist short_anchor end_to_end
no_coverage homologs mismappers genomic_support isoforms
""".split())


def _disabled_filters(value):
    values = value.replace(",", " ").split() if isinstance(value, str) else value or ()
    disabled = frozenset(values)
    if disabled - _FILTERS:
        raise ValueError(f"Unknown Arriba filters: {', '.join(sorted(disabled - _FILTERS))}")
    return disabled


@dataclass(frozen=True, order=True, slots=True)
class Breakpoint:
    chrom: str
    position: int
    direction: str


@dataclass(frozen=True, slots=True)
class Segment:
    chrom: str
    start: int
    end: int
    reverse: bool
    query_start: int
    query_end: int
    edits: int
    short_anchor_gap: int
    blocks: tuple[tuple[int, int], ...] = ()
    operations: tuple[tuple[int, str], ...] = ()

    def edge(self, *, first: bool) -> Breakpoint:
        left = first != self.reverse
        return Breakpoint(self.chrom, self.start if left else self.end - 1, "upstream" if left else "downstream")

    def unclipped_start(self):
        return self.chrom, self.end - 1 + self.query_start if self.reverse else self.start - self.query_start


@dataclass(slots=True)
class Evidence:
    split_reads: dict[str, tuple[int, int, int]] = field(default_factory=dict)
    discordant_mates: set[str] = field(default_factory=set)
    discarded_reads: Counter = field(default_factory=Counter)
    anchor_spans: dict[str, tuple[int, int]] = field(default_factory=dict)
    exonic_support: bool = False
    readthrough_splits: set[str] = field(default_factory=set)
    merged_split_names: set[str] | None = None
    count_only_splits: set[str] | None = None
    seed_spans: dict[tuple[int, str], tuple[int, int]] | None = None
    outer_anchors: tuple[int, int] | None = None
    seed_strand_counts: tuple[int, int] | None = None
    seed_has_split: bool | None = None
    seed_active_split: bool | None = None
    seed_filter: tuple[str, str] | None = None
    seed_name: str | None = None
    premerge_filter: str | None = None
    multimapper_exhausted: bool = False
    assembled: bool = False
    physical_multihits: int = 0
    physical_support: int | None = None
    excluded_mate_contigs: bool = False
    filtered_mate_pair: bool = False
    overlapping_tandem_reads: set[str] | None = None
    filtered_fragments: set[tuple[int, str]] | None = None
    duplicate_members: set[tuple[int, str]] | None = None
    adjacent_split_evidence: list[tuple[int, "Evidence"]] | None = None
    realigned_splits: set[tuple[int, str]] | None = None
    late_realign_anchors: dict[str, tuple[tuple[int, int, int], tuple[int, int]]] | None = None
    strand_votes: dict[tuple[int, str], bool | None] | None = None
    strand_exonic: int = 0
    filtered_mate_strand_members: frozenset[str] | None = None
    selected_hits: dict[tuple[int, str], int] | None = None
    tandem_hits: dict[tuple[int, str], tuple[Segment, Segment, str, bool, tuple[Segment, str] | None]] | None = None
    readthrough_hits: dict[tuple[int, str], tuple[Segment, Segment, str, Segment, str]] | None = None
    split_rejections: list[tuple[int, str, str]] | None = None
    itd_recovery: dict | None = None
    # A read object is unique, but an ITD may append the same list element
    # through two different neighbors. Snapshot the vectors at merge time.
    itd_lists: tuple[tuple[str, ...], tuple[str, ...]] | None = None
    extra_split_votes: tuple[int, int] = (0, 0)

    def split_lists(self):
        if self.itd_lists is not None:
            return self.itd_lists
        members = [[], []]
        for name, (_, _, side) in self.split_reads.items():
            if name not in (self.count_only_splits or ()):
                members[side].append(name)
        for side, name, _ in self.split_rejections or ():
            members[side].append(name)
        return tuple(tuple(sorted(group, key=lambda n: physical_label(
            n, (self.selected_hits or {}).get((side, n), 1)))) for side, group in enumerate(members))

    def split_counts(self):
        counts = list(self.extra_split_votes)
        for _, _, side in self.split_reads.values():
            counts[side] += 1
        return counts[0] & 0x7fff, counts[1] & 0x7fff

    def split_total(self):
        total = len(self.split_reads) + sum(self.extra_split_votes)
        return total if total < 32768 else sum(self.split_counts())

    def extend_anchors(self, first, second, starts):
        """Union outer ends in the direction of support, before any HI removal."""
        if self.outer_anchors is None:
            self.outer_anchors = starts
            return
        left, right = self.outer_anchors
        x, y = starts
        if not left or (x < left if first.direction == "downstream" else x > left):
            left = x
        if not right or (y < right if second.direction == "downstream" else y > right):
            right = y
        self.outer_anchors = left, right

    def select_hit(self, role, name, hit):
        if self.selected_hits is None:
            self.selected_hits = {}
        self.selected_hits[role, name] = hit

    def retain_tandem(self, role, name, alignment):
        if self.tandem_hits is None:
            self.tandem_hits = {}
        self.tandem_hits[role, name] = alignment

    def add(self, name: str, first: int, second: int, primary_side: int, *, spans=None) -> None:
        previous = self.split_reads.get(name)
        if previous is None or min(first, second) > min(previous[:2]):
            self.split_reads[name] = first, second, primary_side
            self.anchor_spans[name] = spans if spans is not None else (first, second)

    def has_split_fragments(self) -> bool:
        """A retained split fixes the breakpoint even when its support vote was filtered."""
        return bool(self.split_reads) or any(role < 2 for role, _ in self.filtered_fragments or ())

    def retain_filtered_fragment(self, role: int, name: str) -> None:
        if self.filtered_fragments is None:
            self.filtered_fragments = set()
        self.filtered_fragments.add((role, name))

    def mark_duplicate(self, role, name):
        # Keep the original disposition separate from the fusion's filter
        # and from read-name display. Only these members skip pileup.
        if self.duplicate_members is None:
            self.duplicate_members = set()
        self.duplicate_members.add((role, name))

    def record_duplicate_mates(self, names):
        for name in names:
            self.mark_duplicate(2, name)
            self.retain_filtered_fragment(2, name)

    def discard(self, reason: str, name: str, role: int, *, recovery=None) -> None:
        self.discarded_reads[reason] += 1
        self.retain_filtered_fragment(role, name)
        if reason == "duplicates":
            self.mark_duplicate(role, name)
        if role < 2:
            if self.split_rejections is None:
                self.split_rejections = []
            self.split_rejections.append((role, name, reason))
        if recovery is not None:
            if self.itd_recovery is None:
                self.itd_recovery = {}
            self.itd_recovery[role, name] = (reason, *recovery)
        if reason == "mismappers" and role < 2:
            if self.realigned_splits is None:
                self.realigned_splits = set()
            self.realigned_splits.add((role, name))

    def rejection_reason(self):
        """The first non-duplicate rejection owns an inactive seed in read-name order."""
        if self.multimapper_exhausted:
            return "multimappers"
        if self.split_rejections:
            reasons = {reason for _, _, reason in self.split_rejections}
            for late in ("mismappers", "multimappers"):
                if late in reasons:
                    return late
            first = min((reason == "duplicates", physical_label(name, (self.selected_hits or {}).get((side, name), 1)), reason)
                        for side, name, reason in self.split_rejections)
            if self.seed_filter is not None:
                name, reason = self.seed_filter
                first = min(first, (reason == "duplicates", name, reason))
            return first[2]
        if self.seed_filter is not None:
            return self.seed_filter[1]
        return self.discarded_reads.most_common(1)[0][0] if self.discarded_reads else "no_support"

    def subsample_splits(self, threshold=_ARRIBA_SUBSAMPLING_THRESHOLD):
        """Apply the separate active and physical list caps on each side of a junction."""
        if len(self.split_reads) + len(self.split_rejections or ()) <= threshold:
            return
        if self.split_rejections and not self.split_reads:
            # find_fusions assigns the seed filter even for an alignment
            # that no longer fits into the physical list.
            _, label, reason = min(
                (reason == "duplicates", physical_label(name, (self.selected_hits or {}).get((side, name), 1)), reason)
                for side, name, reason in self.split_rejections)
            self.seed_filter = label, reason
        rows = [(side, name, "") for name, (_, _, side) in self.split_reads.items()]
        rows.extend(self.split_rejections or ())
        active, physical, kept = [0, 0], [0, 0], []
        for side, name, reason in sorted(
            rows, key=lambda r: physical_label(r[1], (self.selected_hits or {}).get((r[0], r[1]), 1))
        ):
            early = reason not in ("", "multimappers", "mismappers")
            if active[side] < threshold and (not early or physical[side] < threshold):
                physical[side] += 1
                active[side] += not early
                if reason:
                    kept.append((side, name, reason))
                continue
            if reason:
                self.discarded_reads[reason] -= 1
                if not self.discarded_reads[reason]:
                    del self.discarded_reads[reason]
                if self.realigned_splits:
                    self.realigned_splits.discard((side, name))
                if self.late_realign_anchors:
                    self.late_realign_anchors.pop(name, None)
                if self.itd_recovery:
                    self.itd_recovery.pop((side, name), None)
            else:
                self.split_reads.pop(name, None)
                self.anchor_spans.pop(name, None)
                self.readthrough_splits.discard(name)
        self.split_rejections = kept
        members = {(side, name) for side, name, _ in kept}
        if self.filtered_fragments:
            self.filtered_fragments = members | {r for r in self.filtered_fragments if r[0] == 2}
        if self.duplicate_members:
            self.duplicate_members = {k for k in self.duplicate_members if k[0] == 2 or k in members}
        members.update((side, name) for name, (_, _, side) in self.split_reads.items())
        if self.tandem_hits:
            self.tandem_hits = {k: v for k, v in self.tandem_hits.items() if k in members}
        if self.readthrough_hits:
            self.readthrough_hits = {k: v for k, v in self.readthrough_hits.items() if k in members}
        if self.seed_spans:
            self.seed_spans = {k: v for k, v in self.seed_spans.items() if k in members}
        if self.selected_hits:
            self.selected_hits = {k: v for k, v in self.selected_hits.items() if k[0] == 2 or k in members}
        if self.strand_votes:
            self.strand_votes = {k: v for k, v in self.strand_votes.items() if k in members}

    def retain_late_realign_split(self, name, anchors, spans):
        if self.late_realign_anchors is None:
            self.late_realign_anchors = {}
        previous = self.late_realign_anchors.get(name)
        if previous is None or min(anchors[:2]) > min(previous[0][:2]):
            self.late_realign_anchors[name] = anchors, spans

    def before_split_realignment(self):
        """Reconstruct exact split support without changing the later filter result."""
        pending = self.late_realign_anchors
        if (not pending or self.adjacent_split_evidence or self.discordant_mates
                or self.split_reads.keys() & pending.keys()
                or self.discarded_reads["mismappers"] != len(pending)):
            return None
        restored = {(anchors[2], name) for name, (anchors, _) in pending.items()}
        if (restored != self.realigned_splits
                or not restored.issubset(self.filtered_fragments or ())):
            return None
        discarded = self.discarded_reads.copy()
        del discarded["mismappers"]
        return replace(self, split_reads=self.split_reads | {n: a for n, (a, _) in pending.items()},
                       anchor_spans=self.anchor_spans | {n: s for n, (_, s) in pending.items()},
                       discarded_reads=discarded, filtered_fragments=self.filtered_fragments - restored,
                       duplicate_members=(self.duplicate_members - restored if self.duplicate_members else None),
                       split_rejections=[r for r in self.split_rejections or () if r[2] != "mismappers"],
                       realigned_splits=None, late_realign_anchors=None)

    def restore_splits_below_minimum(self, minimum):
        pending = self.late_realign_anchors
        if (not pending or self.adjacent_split_evidence
                or len(self.split_reads.keys() | pending.keys()) >= minimum
                or self.discarded_reads != {"mismappers": len(pending)}):
            return
        for name, (anchors, spans) in pending.items():
            self.add(name, *anchors, spans=spans)
            self.filtered_fragments.remove((anchors[2], name))
            if self.duplicate_members:
                self.duplicate_members.discard((anchors[2], name))
            self.realigned_splits.remove((anchors[2], name))
        del self.discarded_reads["mismappers"]
        self.split_rejections = [r for r in self.split_rejections or () if r[2] != "mismappers"]
        self.exonic_support = True


class _FusionReference:
    """Cache nearby indexed reference lookups while scanning fusion evidence."""

    def __init__(self, fasta, bam_names=()):
        self._fasta = fasta
        # Assembly order defines the contig IDs. The BAM header supplies the
        # published spelling, including for chrM vs MT. load_assembly appends
        # records with the same normalized name in FASTA order.
        labels = {_annotation_contig(name): name for name in bam_names}
        parts = defaultdict(list)
        for name, length in zip(fasta.references, fasta.lengths, strict=True):
            parts[_annotation_contig(name)].append((name, length))
        self._parts = {labels.get(chrom, entries[-1][0]): entries for chrom, entries in parts.items()}
        self.references = tuple(self._parts)
        self.lengths = tuple(sum(length for _, length in rows) for rows in self._parts.values())
        self._lengths = dict(zip(self.references, self.lengths, strict=True))
        self._tile = lru_cache(maxsize=384)(self._read_tile)

    def get_reference_length(self, contig):
        return self._lengths[contig]

    def _sequence(self, contig, start, stop):
        parts = self._parts[contig]
        if len(parts) == 1:
            return self._fasta.fetch(parts[0][0], start, stop).upper()
        pieces = []
        offset = 0
        for name, length in parts:
            if stop <= offset:
                break
            if start < offset + length:
                pieces.append(self._fasta.fetch(name, max(0, start - offset), min(length, stop - offset)))
            offset += length
        return "".join(pieces).upper()

    def _read_tile(self, contig, start):
        return self._sequence(contig, start, start + _REFERENCE_TILE_SIZE)

    def fetch(self, contig, start, stop):
        base = start - start % _REFERENCE_TILE_SIZE
        if 0 <= start < stop <= base + _REFERENCE_TILE_SIZE and stop - start < 2048:
            return self._tile(contig, base)[start - base:stop - base]
        return self._sequence(contig, start, stop)


def _short_anchor_gap(operations):
    def flank_length(parts):
        return sum(size for size, operation in takewhile(lambda part: part[1] not in "NSH", parts)
                   if operation in "M=X")

    return max((size for index, (size, operation) in enumerate(operations[1:-1], 1)
                if operation == "N" and flank_length(reversed(operations[:index])) <= 15
                and flank_length(operations[index + 1:]) <= 15), default=0)


def _segment(chrom: str, start: int, reverse: bool, cigar: str, edits: int = 0) -> Segment | None:
    ops = [(int(length), operation) for length, operation in _CIGAR.findall(cigar)]
    aligned = sum(length for length, operation in ops if operation in "MI=X")
    reference = sum(length for length, operation in ops if operation in "MDN=X")
    if not aligned or not reference:
        return None
    strand_ops = reversed(ops) if reverse else iter(ops)
    clip = 0
    for length, operation in strand_ops:
        if operation not in "SH":
            break
        clip += length
    gap_bases = sum(length - 1 for length, operation in ops if operation in "ID")
    position = start
    blocks = []
    for size, operation in ops:
        if operation in "M=X":
            blocks.append((position, position + size))
        if operation in "MDN=X":
            position += size
    return Segment(chrom, start, start + reference, reverse, clip, clip + aligned,
                   max(0, edits - gap_bases), _short_anchor_gap(ops), tuple(blocks), tuple(ops))


def _disjoin_supplement(primary, other, length):
    """Trim only the supplementary match, retaining ten aligned bases at the junction."""
    length_clipped, op = primary.operations[-1 if primary.reverse else 0]
    return _trim_supplement(other, length - (length_clipped if op in "SH" else 0))


def _trim_supplement(other, primary_aligned):
    clip_index = 0 if other.reverse else -1
    extra_clip = other.operations[clip_index]
    if extra_clip[1] not in "SH":
        return None
    overlap = primary_aligned - extra_clip[0]
    if overlap <= 0:
        return other
    match_index = 1 if other.reverse else -2
    if len(other.operations) < 2:
        return None
    size, operation = other.operations[match_index]
    if operation != "M" or size < overlap + 10:
        return None
    ops = list(other.operations)
    ops[clip_index] = extra_clip[0] + overlap, extra_clip[1]
    ops[match_index] = size - overlap, operation
    start = other.start + overlap if other.reverse else other.start
    gap_edits = sum(size - 1 for size, op in ops if op in "ID")
    return _segment(other.chrom, start, other.reverse, "".join(f"{n}{op}" for n, op in ops),
                    other.edits + gap_edits)


def _split_pairs(read, primary: Segment, min_mapq: int, supplementary=None):
    if isinstance(supplementary, list) and supplementary and isinstance(supplementary[0], Segment) and read.is_paired:
        # WithinBAM: a supplementary record, not the SA string's copy of
        # the CIGAR, supplies the third segment. Never deduplicate records.
        if len(supplementary) != 1 or _hard_clipped(primary):
            return
        other = _disjoin_supplement(primary, supplementary[0], read.query_length)
        if other is not None:
            yield other, primary, 1
        return
    if not read.has_tag("SA"):
        return
    for value in filter(None, read.get_tag("SA").split(";")):
        chrom, position, strand, cigar, mapq, nm = value.split(",")
        if int(mapq) < min_mapq:
            continue
        other = _segment(chrom, int(position) - 1, strand == "-", cigar, int(nm))
        if other is None:
            continue
        if supplementary is not None and (other.chrom, other.start, other.end, other.reverse) not in supplementary:
            continue
        if supplementary is not None and read.is_paired:
            if len(supplementary) != 1 or primary.operations[0][1] == "H" or primary.operations[-1][1] == "H":
                continue
            other = _disjoin_supplement(primary, other, read.query_length)
            if other is None:
                continue
        left, right = sorted((primary, other), key=lambda part: (part.query_start, part.query_end))
        if left.query_start < right.query_start and left.query_end < right.query_end:
            yield left, right, 0 if left is primary else 1


@lru_cache(maxsize=1024)
def _entropy_windows(ranges):
    # Most unclipped mates share one length. Build the exact float32
    # thresholds and the read-only kernel inputs once per clip geometry.
    limits = tuple(int(c_float(c_float((stop - start) * c_float(.6).value).value / 3).value + .5)
                   for start, stop in ranges)
    windows = None
    if has_repeated_trimer is not None and all(limits):
        windows = np.array([(start, stop, limit) for (start, stop), limit in zip(ranges, limits, strict=True)],
                           dtype=np.int64)
    return limits, windows


def _low_entropy(sequence, segments, *, reverse=False):
    length = len(sequence)
    if length <= 3:
        return False
    if reverse:
        # The first occurrence wins when identical k-mers overlap, so scan in CIGAR order.
        sequence = sequence.translate(COMPLEMENT)[::-1]
    # Only soft clips shrink entropy windows. Hard clips on the supplement
    # do not remove bases from the sequence supplied by the primary record.
    def interval(segment):
        if not segment.operations:
            return ((length - segment.query_end, length - segment.query_start) if reverse
                    else (segment.query_start, segment.query_end))
        first, last = segment.operations[0], segment.operations[-1]
        start = first[0] if first[1] == "S" else 0
        stop = length - (last[0] if last[1] == "S" else 0)
        return (length - stop, length - start) if segment.reverse != reverse else (start, stop)

    ranges = ((0, length), *(interval(segment) for segment in segments))
    limits, windows = _entropy_windows(ranges)
    # All counters are compared after each accepted occurrence, even
    # when the current position falls outside a clipped interval.
    if not all(limits):
        return True
    # Arriba kmer_to_int assigns the same code to A and unknown bases.
    if has_repeated_trimer is not None and windows is not None:
        bases = sequence.encode("ascii", errors="replace").translate(_ENTROPY_BASE_CODES)
        return bool(has_repeated_trimer(bases, windows))
    sequence = re.sub("[^ACGT]", "A", sequence)
    occurrences = [Counter() for _ in ranges]
    next_position = {}
    for start in range(len(sequence) - 3):
        trimer = sequence[start:start + 3]
        if start < next_position.get(trimer, 0):
            continue
        next_position[trimer] = start + 3
        for (first, last), limit, counts in zip(ranges, limits, occurrences, strict=True):
            if first <= start + 1 and start < last:
                counts[trimer] += 1
                if counts[trimer] >= limit:
                    return True
    return False


def _ordered_starts(first, second):
    # Arriba sorts only by coordinate and carries the contigs along.
    return (second, first) if first[1] > second[1] else (first, second)


def _positional_duplicate_key(first, second):
    return _ordered_starts(first.unclipped_start(), second.unclipped_start())


class _DuplicateTemplates:
    """Resolve the first template in QNAME,HI lexical order before any read filter."""

    def __init__(self, external):
        self.external = external
        self.marked = set()
        self.supplementary_marked = set()
        self.arms = defaultdict(dict)
        self.owners = {}

    def observe(self, read):
        if self.external:
            if read.is_duplicate:
                marked = self.supplementary_marked if read.is_supplementary else self.marked
                marked.add(_mate_key(read)[:2])
            return
        if not read.is_supplementary and (read.is_proper_pair or not read.is_paired):
            return
        if not read.cigartuples or read.reference_end is None:
            return
        reverse = read.is_reverse
        op, size = read.cigartuples[-1 if reverse else 0]
        clip = size if op in (4, 5) else 0
        start = read.reference_end - 1 + clip if reverse else read.reference_start - clip
        key = _mate_key(read)
        self.arms[key[:2]][read.is_supplementary, read.is_read1] = read.reference_name, start

    def register(self, hit, first, second, tandem=False):
        geometry = _ordered_starts(first, second)
        label = "%s,%s" % hit + ("ITD" if tandem else "")
        self.owners[geometry] = min(label, self.owners.get(geometry, label))

    def prepare(self, mates, readthroughs, tandem_calls, incomplete_splits=(), origins=None):
        if self.external:
            return
        for key, mate in mates.items():
            arms = self.arms.get(key[:2])
            if arms and (True, not key[2]) in arms:
                arms[False, key[2]] = mate.unclipped_start()
            elif key[:2] in incomplete_splits:
                self.arms[key[:2]][False, key[2]] = mate.unclipped_start()
        for hit, arms in self.arms.items():
            supplements = [first for supplemental, first in arms if supplemental]
            if len(supplements) == 1:
                first = supplements[0]
                if (False, not first) in arms:
                    self.register(hit, arms[False, not first], arms[True, first])
            elif not supplements and (False, True) in arms and (False, False) in arms:
                # Discordant records enter in BAM order. SA-tagged proper
                # pairs enter with the last-seen mate first.
                first, second = arms.values()
                if hit in incomplete_splits:
                    first, second = second, first
                self.register(hit, first, second)
        self.arms.clear()
        for key, (pair, mate, _) in readthroughs.items():
            if pair:
                self.register(key[:2], mate.unclipped_start(), pair[1 - pair[2]].unclipped_start())
            elif not mate.reverse:
                other_key = key[0], key[1], not key[2]
                if other_key in readthroughs:
                    self.register(key[:2], mate.unclipped_start(), readthroughs[other_key][1].unclipped_start())
        for key, pair in tandem_calls.items():
            mate = origins.mate(key) if origins is not None else mates.get((key[0], key[1], not key[2]))
            if mate is not None:
                self.register(key[:2], mate.unclipped_start(), pair[1 - pair[2]].unclipped_start(), True)

    def is_duplicate(self, hit, first, second, tandem=False):
        geometry = _positional_duplicate_key(first, second)
        label = "%s,%s" % hit + ("ITD" if tandem else "")
        return self.owners.setdefault(geometry, label) != label


def _duplicate(owners, first, second, read_name, *, lexical_owners=None):
    key = _positional_duplicate_key(first, second)
    if lexical_owners is not None:
        lexical_owners[key] = min(lexical_owners.get(key, read_name), read_name)
    return owners.setdefault(key, read_name) != read_name


def _forward_bases(read, primary):
    bases = (read.get_forward_sequence() or "").upper()
    if not bases or not primary.operations:
        return bases
    left = primary.operations[0][0] if primary.operations[0][1] == "H" else 0
    right = primary.operations[-1][0] if primary.operations[-1][1] == "H" else 0
    if primary.reverse:
        left, right = right, left
    return "N" * left + bases + "N" * right


def _mismatch_counts(fasta, segment, sequence, point):
    bases = sequence.translate(COMPLEMENT)[::-1] if segment.reverse else sequence
    if not bases or segment.chrom not in fasta.references:
        return sum(stop - start for start, stop in segment.blocks), segment.edits
    reference_position = segment.start
    read_position = alignment_length = mismatches = 0
    last_operation = len(segment.operations) - 1
    for index, (size, operation) in enumerate(segment.operations):
        if operation in "SH":
            towards_breakpoint = index == (0 if point.direction == "upstream" else last_operation)
            mismatches += not towards_breakpoint
            read_position += size
        elif operation in "ID":
            mismatches += 1
            reference_position += size if operation == "D" else 0
            read_position += size if operation == "I" else 0
        elif operation == "N":
            reference_position += size
        elif operation in "M=X":
            expected = fasta.fetch(segment.chrom, reference_position, reference_position + size).upper()
            observed = bases[read_position:read_position + size]
            if len(observed) != size or len(expected) != size:
                return sum(stop - start for start, stop in segment.blocks), segment.edits
            informative = size - observed.count("N")
            alignment_length += informative
            if informative and observed != expected:
                mismatches += sum(a != "N" and a != b for a, b in zip(observed, expected, strict=True))
            reference_position += size
            read_position += size
    return alignment_length, mismatches


@lru_cache(maxsize=8192)
def _mismatch_distribution(length, edits):
    # The coefficient is accumulated in double. The input probability,
    # its complement and the returned mass are separate float operations.
    coefficient = 1.0
    for value in range(length - edits + 1, length + 1):
        coefficient *= value
    for value in range(1, edits + 1):
        coefficient /= value
    probability = c_float(.01).value
    match = c_float(1 - probability).value
    return coefficient, c_float(coefficient * probability ** edits * match ** (length - edits)).value


def _mismatch_outlier(length, edits, genome_size, pvalue_cutoff):
    if edits > length:
        return c_float(pvalue_cutoff).value > 0
    coefficient, mass = _mismatch_distribution(length, edits)
    if mass < c_float(pvalue_cutoff).value:
        return True
    if not edits or not genome_size:
        return False
    possibilities = 1 << (2 * (length - edits))
    if genome_size >= possibilities:
        return True
    # Avoid subtracting a tiny probability from 1 before exponentiation.
    return -expm1(coefficient * log1p(-genome_size / possibilities)) > .01


def _mismatch_filter(fasta, segment, sequence, point, *, genome_size, pvalue_cutoff, multimap):
    length, edits = _mismatch_counts(fasta, segment, sequence, point)
    return _mismatch_outlier(length, edits + 2 * multimap, genome_size, pvalue_cutoff)


def _split_mismatches(fasta, mate, split, supplement, bases, excluded, genome_size, cutoff, multi):
    # The physical mate and supplementary segment face the breakpoint. Testing
    # the split primary instead would treat its junction clip as an error.
    mate_segment, mate_bases = mate if mate else (None, None)
    if mate_segment is not None and mate_segment.chrom not in excluded and _mismatch_filter(
        fasta, mate_segment, mate_bases, mate_segment.edge(first=False), genome_size=genome_size,
        pvalue_cutoff=cutoff, multimap=multi and supplement.chrom not in excluded,
    ):
        return True
    return supplement.chrom not in excluded and _mismatch_filter(
        fasta, supplement, bases, supplement.edge(first=False), genome_size=genome_size,
        pvalue_cutoff=cutoff, multimap=multi and (mate_segment or split).chrom not in excluded,
    )


def _entropy_itd(split, supplement):
    if split.chrom != supplement.chrom or split.reverse != supplement.reverse:
        return False
    distance = (split.end - 1 - supplement.start if split.reverse else supplement.end - 1 - split.start)
    return 0 < distance <= 100


def _homopolymer(sequence: str, join: int) -> bool:
    lo, hi = max(0, join - 5), min(len(sequence), join + 5)
    return any(sequence[start] in "ACGT" and sequence[start:start + 6] == sequence[start] * 6
               for start in range(lo, hi - 5))


def _clipped_split_homopolymer(sequence: str, clip: int) -> bool:
    """Arriba tests the two six-base flanks separately, in read orientation."""
    return ((6 <= clip <= len(sequence) and sequence[clip - 6:clip] == sequence[clip - 1] * 6)
            or (clip + 6 <= len(sequence) and sequence[clip:clip + 6] == sequence[clip] * 6))


def _gene_bins(models):
    by_gene = defaultdict(list)
    loci = {}
    collisions = set()
    for tx in models.values():
        if tx.exons:
            identifier = tx.metadata.get("gene_id", tx.name)
            locus = tx.chrom, tx.strand
            if loci.setdefault(identifier, locus) != locus:
                collisions.add(identifier)
    bounds = {}
    for tx in models.values():
        if not tx.exons:
            continue
        gene = tx.metadata.get("gene_id", tx.name), tx.metadata.get("gene_name", tx.name)
        if gene[0] in collisions:
            # Keep the GTF ID and symbol intact for publication and domain lookup.
            gene += (f"{tx.chrom}:{tx.strand}",)
        by_gene[gene].append(tx)
        lo, hi = tx.bounds
        key = tx.chrom, gene
        old_lo, old_hi = bounds.get(key, (lo, hi))
        bounds[key] = min(lo, old_lo), max(hi, old_hi)
    bins = defaultdict(list)
    for (chrom, gene), (lo, hi) in bounds.items():
        for tile in range(lo // _BIN, (hi - 1) // _BIN + 1):
            bins[chrom, tile].append((lo, hi, gene))
    return bins, by_gene


def _genes(bins, chrom: str, position: int):
    return (gene for lo, hi, gene in bins.get((chrom, position // _BIN), ()) if lo <= position < hi)


def _fusion_genes(bins, point):
    annotated = tuple(_genes(bins, point.chrom, point.position))
    return annotated or ((f"intergenic:{point.chrom}:{point.position // 1000}", "intergenic"),)


class _ExonModels(list):
    __slots__ = ("boundaries", "extent", "splice_cache", "gene")


class _Annotation(defaultdict):
    """Share disjoint exon intervals across all genes, including overlapping genes."""

    def __init__(self, by_gene, bins, contigs=()):
        super().__init__(list)
        self.gene_index = _ReadthroughBoundaries(bins)
        self.names = {gene[1]: gene for gene, models in by_gene.items() if models}
        self.contig_order = dict.fromkeys(contigs)
        for chrom, _ in bins:
            self.contig_order.setdefault(chrom, None)
        self.contig_order = {chrom: i for i, chrom in enumerate(self.contig_order)}
        self.gene_order = {gene: i for i, gene in enumerate(by_gene)}
        self.interval_exons = {}
        edges = defaultdict(set)
        for models in by_gene.values():
            for tx in models:
                edges[tx.chrom].update(chain.from_iterable(tx.exons))
        self.boundaries = {}
        while edges:
            chrom, values = edges.popitem()
            self.boundaries[chrom] = array("q", (edge - 1 for edge in sorted(values)))
        splice_cache = {}
        for gene, models in by_gene.items():
            group = _ExonModels(models)
            group.gene = gene
            group.boundaries = self.boundaries
            group.extent = None
            group.splice_cache = splice_cache
            self[gene] = group


def _interval_exons(chrom, start, end, bins, by_gene):
    """Select common exons first, falling back to the union (annotation.t.hpp)."""
    indexed = isinstance(by_gene, _Annotation)
    edges = by_gene.boundaries.get(chrom, ()) if indexed else _exon_boundary_lookup(by_gene)(chrom)

    def covering(index, position):
        # Exon membership is constant between any two consecutive edges
        # of this reference. Cache the exact exon records, not just genes:
        # the intersection must refer to the same exon on both endpoints.
        if indexed:
            key = chrom, index
            found = by_gene.interval_exons.get(key)
            if found is not None:
                return found
        found = frozenset(
            (gene, tx.name, left, right)
            for gene in _genes(bins, chrom, position)
            for tx in by_gene[gene] if tx.chrom == chrom
            for left, right in tx.exons if left <= position < right
        )
        if indexed:
            if len(by_gene.interval_exons) >= 32768:
                by_gene.interval_exons.clear()
            by_gene.interval_exons[key] = found
        return found

    def endpoint_exons(position, step):
        # lower_bound returns the *last* base of the containing interval.
        index = bisect_left(edges, position)
        current = covering(index, position)
        neighbor = index + step
        if start != end and 0 <= neighbor < len(edges):
            distance = edges[index] - position if step > 0 else position - edges[neighbor]
            if distance <= 2:
                return current | covering(neighbor, edges[neighbor])
        return current

    first = endpoint_exons(start, 1)
    last = endpoint_exons(end, -1)
    return (first & last) or (first | last)


def _aligned_gene_annotation(segment, bins, by_gene, *, raw_discordant_splice=False, original_breakends=False,
                             splice_only=False):
    if segment is None:
        return set()
    start, end = sorted((segment.start, segment.end - 1))
    genes = {gene for gene, *_ in _interval_exons(segment.chrom, start, end, bins, by_gene)}
    if not genes or (len(genes) == 1 and not splice_only):
        return genes
    if len(segment.operations) <= 1:
        return set() if splice_only else genes

    # All alignment roles use the same reference cursor, before advancing
    # through an N. Only the first informative operation resolves ambiguity.
    position = start
    for index, (size, operation) in enumerate(segment.operations):
        if operation == "N":
            boundaries = ((position, "downstream"), (position + size, "upstream"))
        elif operation in "SH":
            boundaries = ((position, "upstream" if index == 0 else "downstream"),)
        else:
            boundaries = ()
        if boundaries:
            compatible = {gene for gene in genes if any(
                _alignment_splice_boundary(segment.chrom, boundary, direction, by_gene[gene])
                for boundary, direction in boundaries
            )}
            if compatible:
                return compatible
        if operation in "MDN=X":
            position += size
    return set() if splice_only else genes


def _alignment_splice_boundary(chrom, position, direction, models, *, terminal_only=False):
    if not isinstance(models, _ExonModels):
        return _scan_splice_boundary(chrom, position, direction, models, terminal_only)
    # Recurrent reads query both splice sites of the same exon. Keep
    # terminal-only results distinct and the cache local to this annotation.
    key = models.gene, chrom, position, direction, terminal_only
    result = models.splice_cache.get(key)
    if result is None:
        result = _scan_splice_boundary(chrom, position, direction, models, terminal_only)
        if len(models.splice_cache) >= 32768:
            models.splice_cache.clear()
        models.splice_cache[key] = result
    return result


def _scan_splice_boundary(chrom, position, direction, models, terminal_only):
    edges = getattr(models, "boundaries", {}).get(chrom)
    if edges is None:
        edges = sorted({edge - 1 for tx in models if tx.chrom == chrom for exon in tx.exons for edge in exon})
    where = bisect_left(edges, position)
    neighbors = edges[max(0, where - 1):where + 2]
    upstream = direction == "upstream"
    for tx in models:
        if tx.chrom != chrom:
            continue
        terminal = len(tx.exons) - 1 if upstream == tx.reverse else 0
        for index, (lo, hi) in enumerate(tx.exons):
            edge = lo if upstream else hi - 1
            if abs(edge - position) > 2 or not any(lo <= key < hi for key in neighbors):
                continue
            if index != terminal:
                if not terminal_only:
                    return True
            elif any(start <= edge < stop or len(tx.exons) == 1 and start < hi and stop > lo
                     for start, stop, _ in tx.cds):
                return True
    return False


def _strand_reverse(transcripts, chrom):
    strands = {tx.strand for tx in transcripts if tx.chrom == chrom and tx.strand in ("+", "-")}
    return next(iter(strands)) == "-" if len(strands) == 1 else None


def _alignment_strand(segment, bins, by_gene):
    genes = _aligned_gene_annotation(segment, bins, by_gene, splice_only=True)
    return _strand_reverse((tx for gene in genes for tx in by_gene[gene]), segment.chrom) if genes else None


def _infer_strand_pair(first, second, opposite):
    if first is None:
        return (None, None) if second is None else (second != opposite, second)
    if second is None:
        return first, first != opposite
    return (first, second) if (first != second) == opposite else (None, None)


def _split_strand(first, second, primary, mate, bins, by_gene):
    supplementary = second if first is primary else first
    primary_strand, _ = _infer_strand_pair(
        _alignment_strand(primary, bins, by_gene), _alignment_strand(mate, bins, by_gene),
        primary.reverse == mate.reverse,
    )
    primary_strand, supplementary_strand = _infer_strand_pair(
        primary_strand, _alignment_strand(supplementary, bins, by_gene), primary.reverse != supplementary.reverse,
    )
    return primary_strand if first is primary else supplementary_strand


def _extension_matches(fasta, sequence: str, aligned: Segment) -> bool:
    """Compare only the primary split clip with the adjacent reference."""
    if not sequence or aligned.chrom not in fasta.references:
        return False
    clip, operation = aligned.operations[-1 if aligned.reverse else 0]
    if operation not in "SH" or clip > len(sequence):
        return False
    if aligned.reverse:
        count = min(clip, max(0, fasta.get_reference_length(aligned.chrom) - aligned.end - 1))
        sample = sequence[:clip].translate(COMPLEMENT)[::-1][:count]
        start = aligned.end
    else:
        count = min(clip, aligned.start)
        sample = sequence[clip - count:clip]
        start = aligned.start - count
    expected = fasta.fetch(aligned.chrom, start, start + count).upper()
    matches = sum(a == b for a, b in zip(sample, expected))
    return len(expected) == count and matches >= floor(c_float(count * c_float(0.7).value).value)


def _mate_artifact(primary, mate, breakpoints) -> bool:
    if mate is None or mate.chrom != primary.chrom:
        return False
    mate_clipped = any(operation in "SH" for _, operation in mate.operations)
    own = next((point for point in breakpoints if point.chrom == primary.chrom
                and point.position in {primary.start, primary.end - 1}), None)
    return own is not None and not mate_clipped and mate.start + 3 <= own.position < mate.end - 3


def _inconsistently_clipped_split_mate(split, mate) -> bool:
    """Test the mapped endpoint of the mate on its strand."""
    return mate.start < split.start - 3 if mate.reverse else mate.end > split.end + 3


def _aligned_at(point, segment) -> bool:
    # filter_hairpin.cpp compares the breakpoint inclusively to start + length.
    return segment is not None and point.chrom == segment.chrom and any(
        start <= point.position <= stop for start, stop in segment.blocks
    )


def _overlaps_exon(segment, transcripts):
    return segment is not None and any(
        lo < stop and start < hi for tx in transcripts if tx.chrom == segment.chrom
        for lo, hi in tx.exons for start, stop in segment.blocks
    )


def _proximal_read_through(left, right, gene_a, gene_b, by_gene, distance: int = 10_000) -> bool:
    if (left.chrom != right.chrom or left.direction != "downstream" or right.direction != "upstream"
            or left.position >= right.position):
        return False
    a = [tx.bounds for tx in by_gene[gene_a] if tx.chrom == left.chrom]
    b = [tx.bounds for tx in by_gene[gene_b] if tx.chrom == right.chrom]
    regions = getattr(getattr(by_gene, "gene_index", None), "intergenic_bounds", {})
    if not a and gene_a in regions:
        a = [regions[gene_a]]
    if not b and gene_b in regions:
        b = [regions[gene_b]]
    return ((a and right.position < max(end for _, end in a) + distance)
            or (b and left.position >= min(start for start, _ in b) - distance)) or False


def _mate_key(read, *, counterpart=False):
    # read_chimeric_alignments collates on QNAME,HI. The end bit identifies
    # the arm within a pair. RNEXT/PNEXT are neither identity nor evidence.
    hit = read.get_tag("HI") if read.has_tag("HI") else 1
    return read.query_name, hit, not read.is_read1 if counterpart else read.is_read1


def _pair_geometry_filter(a, b, first, second, genes_a, genes_b, by_gene, disabled):
    """Read-level filters run once, before expansion into gene pairs."""
    if a.chrom != b.chrom:
        return None
    if b < a:
        a, b, first, second, genes_a, genes_b = b, a, second, first, genes_b, genes_a
    if "read_through" not in disabled and any(
        _proximal_read_through(a, b, x, y, by_gene) for x in genes_a for y in genes_b
    ):
        return "read_through"
    if ("small_insert_size" not in disabled and first.reverse != second.reverse
            and min(abs(first.start - second.start), abs(first.end - second.end)) <= 5):
        return "small_insert_size"
    if "long_gap" not in disabled and max(first.short_anchor_gap, second.short_anchor_gap) >= 700_000:
        return "long_gap"
    if ("same_gene" not in disabled and first.reverse != second.reverse
            and not set(genes_a).isdisjoint(genes_b)
            and (second.start < first.end if first.reverse else first.start < second.end)):
        return "same_gene"
    if "hairpin" not in disabled and (_aligned_at(a, second) or _aligned_at(b, first)):
        return "hairpin"
    return None


def _candidate_terminal_clip(read):
    ops = read.cigartuples
    return bool(ops and any(operation == 4 and length >= 12 for operation, length in (ops[0], ops[-1])))


def _hard_clipped(segment):
    return segment.operations[0][1] == "H" or segment.operations[-1][1] == "H"


def _correct_split_clip(read):
    if not read.is_paired:
        return True
    index = 0 if read.is_supplementary == read.is_reverse else -1
    return bool(read.cigartuples and read.cigartuples[index][0] in (4, 5))


def _tandem_split(read, primary, mate, fasta):
    """Recover a short tandem alignment from an otherwise unexplained soft clip."""
    ops = primary.operations
    left = ops[0][0] if ops[0][1] == "S" else 0
    right = ops[-1][0] if ops[-1][1] == "S" else 0
    if max(left, right) < 12 or not read.query_sequence:
        return None
    if (mate is not None and primary.start == mate.start and primary.reverse != mate.reverse
            and ((primary.reverse and left and mate.operations[-1] == (left, "S"))
                 or (not primary.reverse and right and mate.operations[0] == (right, "S")))):
        return None
    left_clip = left > right
    width = left if left_clip else right
    seq = read.query_sequence.upper()
    clip_start = 0 if left_clip else len(seq) - width
    clip_bases = seq[clip_start:clip_start + width]
    endpoint = primary.start if left_clip else primary.end
    extension = endpoint - width if left_clip else endpoint
    low, high = (extension + 9, extension + 100) if left_clip else (extension - 100, extension - 9)
    lower = min(extension, low)
    upper = max(extension, high) + width
    if (primary.chrom not in fasta.references or low <= 100 + width + 1
            or high + 100 + width + 1 >= fasta.get_reference_length(primary.chrom)):
        return None
    template = fasta.fetch(primary.chrom, lower, upper).upper()
    if len(template) < upper - lower:
        return None
    adjacent = template[extension - lower:extension - lower + width]
    if sum(a == b for a, b in zip(clip_bases, adjacent, strict=True)) * 10 >= 7 * width:
        return None
    order = range(width - 1, -1, -1) if left_clip else range(width)
    for offset in range(low, high + 1):
        matches, mismatches = [], 0
        for step, index in enumerate(order):
            if clip_bases[index] == template[offset - lower + index]:
                matches.append(index)
            elif step >= 6:
                mismatches += 1
                if mismatches > 1:
                    break
        if not matches or len(matches) < 15 and len(matches) + mismatches != width:
            continue
        begin, stop = min(matches), max(matches) + 1
        prefix, suffix = clip_start + begin, len(seq) - clip_start - stop
        cigar = (f"{prefix}S" if prefix else "") + f"{stop - begin}M" + (f"{suffix}S" if suffix else "")
        alternative = _segment(primary.chrom, offset + begin, primary.reverse, cigar, mismatches)
        if alternative is None:
            continue
        a, b = sorted((primary, alternative), key=lambda s: (s.query_start, s.query_end))
        if a.query_start < b.query_start and a.query_end < b.query_end:
            tandem_is_supplementary = not read.is_paired or left_clip != primary.reverse
            split_is_first = (a is primary) == tandem_is_supplementary
            return a, b, int(not split_is_first)
    return None


def _same_coding_exon(left, right, gene, bins, by_gene, *, protrusion=0):
    # The 7-base allowance applies only after the interval lookup. It
    # cannot bring back a different, unselected exon.
    exons = _interval_exons(left.chrom, left.position, right.position, bins, by_gene)
    return any(tx.chrom == left.chrom and tx.name == transcript and start <= lo < hi <= end
               and lo - protrusion <= left.position <= right.position < hi + protrusion
               for owner, transcript, start, end in exons if owner == gene
               for tx in by_gene[gene] for lo, hi, _ in tx.cds)


def _split_read_mates(source, min_mapq, mate_sequences=None, hit_masks=None, duplicate_templates=None,
                      unannotated=None, sa_ordinals=None, reused_sa=None, orphan_primaries=None):
    # STAR can omit MC. Recover the other mate's complete CIGAR, including
    # splices and clipping, without retaining ordinary alignments in memory.
    pending = set()
    supplementary = defaultdict(list)
    for read in source.fetch(until_eof=True, multiple_iterators=True):
        # The RNA BAM gate in read_chimeric_alignments.cpp does not reject
        # BAM_FQCFAIL. Keep membership consistent with fragment coverage.
        if read.is_unmapped or (read.is_paired and read.mate_is_unmapped):
            continue
        if read.is_secondary and not read.has_tag("HI"):
            continue
        tagged = read.has_tag("SA") and _correct_split_clip(read)
        discordant = read.is_paired and not read.is_proper_pair
        if (unannotated is not None and read.mapping_quality >= min_mapq and read.reference_end is not None
                and (read.is_supplementary or tagged or discordant)):
            unannotated.observe(read)
        if (hit_masks is not None and not read.is_supplementary and read.mapping_quality >= min_mapq
                and (tagged or discordant)):
            hit = _mate_key(read)[:2]
            # Discordant pairs require both ends. For a split the other end
            # can be a proper mate with no SA tag and is looked up separately.
            arm = 1 if read.is_read1 else 2
            if hit_masks[hit] & arm or (read.cigartuples and any(
                    read.cigartuples[i][0] == 5 for i in (0, -1))):
                hit_masks[hit] |= 8
            hit_masks[hit] |= arm | (4 if tagged else 0)
            if read.is_paired:
                hit_masks[hit] |= 16 if read.is_proper_pair else 32
        if read.is_supplementary:
            if read.reference_end is not None and _correct_split_clip(read):
                if duplicate_templates is not None:
                    duplicate_templates.observe(read)
                observed = _segment(read.reference_name, read.reference_start, read.is_reverse,
                                    read.cigarstring or "", read.get_tag("NM") if read.has_tag("NM") else 0)
                if observed is not None:
                    supplementary[_mate_key(read)[:3]].append(observed if read.is_paired else
                        (observed.chrom, observed.start, observed.end, observed.reverse))
        elif read.is_paired and read.mapping_quality >= min_mapq:
            if duplicate_templates is not None:
                duplicate_templates.observe(read)
            if read.is_proper_pair and (tagged or _candidate_terminal_clip(read)):
                pending.add(_mate_key(read, counterpart=True))
                if tagged:
                    pending.add(_mate_key(read))
    # The supplementary flag determines which end is the split read, even
    # if the other end carries the SA tag. Recover the actual two anchors
    # before marking multimappers or assigning duplicate ownership.
    for key, rows in supplementary.items():
        if rows and isinstance(rows[0], Segment):
            pending.add(key)
            pending.add((key[0], key[1], not key[2]))
    segments = {}
    if not pending:
        if hit_masks is not None:
            for hit, mask in hit_masks.items():
                if mask & (16 | 32) and mask & 3 != 3:
                    hit_masks[hit] |= 8
        return segments, supplementary
    def primary_records():
        # SA admission applies to a completed proper pair, not every
        # occurrence of those two arm keys. Keep only pending SA pairs.
        waiting = {}
        for ordinal, read in enumerate(source.fetch(until_eof=True, multiple_iterators=True)):
            if (not read.is_paired or read.is_unmapped or read.mate_is_unmapped
                    or read.mapping_quality < min_mapq or read.is_supplementary
                    or read.is_secondary and not read.has_tag("HI")):
                continue
            key = _mate_key(read)
            if key not in pending:
                continue
            hit = key[:2]
            if (read.is_proper_pair and hit_masks is not None
                    and hit_masks.get(hit, 0) & (16 | 32) == 32):
                # Discordant primaries enter the map independently. A
                # coexisting proper pair without SA stays out of this list.
                if reused_sa is not None:
                    reused_sa.add(hit)
                continue
            if (orphan_primaries is not None and read.is_proper_pair and hit_masks is not None
                    and hit not in hit_masks and (key in supplementary or (*hit, not key[2]) in supplementary)):
                # A late supplementary record can complete a previously
                # inserted read-through mate pair without either SA tag.
                orphan_primaries[ordinal] = read.query_length, (read.get_forward_sequence() or "").upper()
            if not (read.is_proper_pair and hit_masks is not None and hit_masks.get(hit, 0) & 16):
                yield read
                continue
            previous = waiting.pop(hit, None)
            if previous is None:
                waiting[hit] = ordinal, read
                continue
            earlier, other = previous
            if not any(r.has_tag("SA") and _correct_split_clip(r) for r in (read, other)):
                if reused_sa is not None:
                    reused_sa.add(hit)
                continue
            if sa_ordinals is not None:
                sa_ordinals[hit] = earlier, ordinal
            yield other
            yield read
        if reused_sa is not None:
            reused_sa.update(waiting)

    lengths = {}
    for read in primary_records():
        key = _mate_key(read)
        if key in pending:
            segment = _segment(read.reference_name, read.reference_start, read.is_reverse, read.cigarstring or "",
                               read.get_tag("NM") if read.has_tag("NM") else 0)
            if segment is not None:
                hit = key[:2]
                if hit_masks is not None and hit in hit_masks:
                    mask = hit_masks[hit]
                    if key in segments or _hard_clipped(segment) or (mask & 16 and not read.is_proper_pair
                                                                    or mask & 32 and read.is_proper_pair):
                        hit_masks[hit] |= 8
                    hit_masks[hit] |= 1 if read.is_read1 else 2
                    if (unannotated is not None and read.is_proper_pair
                            and not (read.has_tag("SA") and _correct_split_clip(read))):
                        unannotated.observe(read)
                segments[key] = segment
                if key in supplementary:
                    lengths[key] = read.query_length
                if mate_sequences is not None and read.query_sequence:
                    mate_sequences[key] = segment, _forward_bases(read, segment)
    if hit_masks is not None:
        for hit, mask in hit_masks.items():
            if mask & (16 | 32) and mask & 3 != 3:
                hit_masks[hit] |= 8
        for key, rows in supplementary.items():
            if not rows or not isinstance(rows[0], Segment):
                continue
            hit = key[:2]
            primary = segments.get(key)
            mate = segments.get((key[0], key[1], not key[2]))
            if (hit not in hit_masks or len(rows) != 1 or primary is None or mate is None
                    or mate.chrom != primary.chrom or mate.reverse == primary.reverse
                    or _disjoin_supplement(primary, rows[0], lengths[key]) is None):
                hit_masks[hit] = hit_masks.get(hit, 0) | 8
    return segments, supplementary


def _attach_readthrough_supplements(readthroughs, origins, supplements, orphan_primaries):
    """Restore a two-primary read-through followed by exactly one valid supplement."""
    restored = set()
    for key, rows in supplements.items():
        hit = key[:2]
        opposite = (*hit, not key[2])
        if len(rows) != 1 or opposite in supplements or not isinstance(rows[0], Segment):
            continue
        if key not in readthroughs or opposite not in readthroughs:
            continue
        primary_row, mate_row = readthroughs[key], readthroughs[opposite]
        if primary_row[0] or mate_row[0]:
            continue
        primary, mate = primary_row[1], mate_row[1]
        primary_info = orphan_primaries.get(origins.readthrough.get(key))
        mate_info = orphan_primaries.get(origins.readthrough.get(opposite))
        if primary_info is None or mate_info is None or primary.chrom != mate.chrom or primary.reverse == mate.reverse:
            continue
        # read_chimeric_alignments.cpp:459-475 assigns SPLIT_READ by
        # FREAD1, then trims the supplementary, leaving at least 10 matches.
        other = _disjoin_supplement(primary, rows[0], primary_info[0])
        if other is None:
            continue
        readthroughs[key] = ((other, primary, 1), mate, mate_info[1])
        del readthroughs[opposite]
        del origins.readthrough[opposite]
        restored.add(hit)
    return restored


def _chimeric_multihits(masks, supplements, readthroughs, tandem_calls):
    """Count distinct reconstructed chimeric hits, irrespective of ordinary mapped NH."""
    identities = set()
    for hit, mask in masks.items():
        if mask & 8:
            continue
        count = sum(len(supplements.get((*hit, first), ())) for first in (True, False))
        if count <= 1 and (mask & 4 or mask & 3 == 3):
            identities.add(hit)
    identities.update(key[:2] for key in readthroughs)
    counts = Counter(name for name, _ in identities)
    # read_chimeric_alignments uses an independent HI+ITD identity.
    counts.update(key[0] for key in tandem_calls)
    return {name for name, count in counts.items() if count > 1}


def _tandem_call(current, previous, fasta, min_mapq, interesting_contigs=()):
    # read_chimeric_alignments.cpp:704-707 tests the record completing the
    # pair first. A hit short-circuits the attempt on the earlier record.
    if previous is not None and (current.is_reverse == previous.is_reverse
                                 or current.reference_id != previous.reference_id):
        return None
    for read, other in ((current, previous), (previous, current)):
        if read is None or read.mapping_quality < min_mapq or not _candidate_terminal_clip(read):
            continue
        # assembly.cpp only loads selected contigs. The indexed FASTA may
        # contain other sequences that is_tandem_duplication cannot see.
        if interesting_contigs and not contig_matches(read.reference_name, interesting_contigs):
            continue
        primary = _segment(read.reference_name, read.reference_start, read.is_reverse, read.cigarstring or "",
                           read.get_tag("NM") if read.has_tag("NM") else 0)
        if primary is None:
            continue
        mate = None
        if read.is_paired:
            if other is None or other.mapping_quality < min_mapq:
                continue
            mate = _segment(other.reference_name, other.reference_start, other.is_reverse, other.cigarstring or "",
                            other.get_tag("NM") if other.has_tag("NM") else 0)
            if mate is None or _hard_clipped(primary) or _hard_clipped(mate):
                continue
        alignment = _tandem_split(read, primary, mate, fasta)
        if alignment is not None:
            return _mate_key(read), alignment
    return None


def _tandem_alignments(source, mates, fasta, min_mapq):
    # Compatibility entry point. Use actual collated records, even when
    # several physical pairs share one entry in the provided mate index.
    calls = {}
    _proper_readthroughs(source, None, min_mapq, tandem_fasta=fasta, tandem_calls=calls)
    return calls


class _ReadthroughBoundaries:
    """Index the runs of unchanged gene coverage on each chromosome."""

    def __init__(self, bins):
        self.unindexed = defaultdict(list)
        for (chrom, _), intervals in bins.items():
            self.unindexed[chrom].append(intervals)
        self.chromosomes = {}

    def _build(self, intervals):
        changes = defaultdict(set)
        for batch in intervals:
            for start, end, gene in batch:
                changes[start].add((True, gene, start, end - 1))
                changes[end].add((False, gene, start, end - 1))
        points = tuple(sorted(changes))
        active = {}
        spans = [(frozenset(), None, None)]
        for point in points:
            for begins, gene, start, end in sorted(changes[point]):
                if begins:
                    active[gene] = start, end
                else:
                    del active[gene]
            spans.append((frozenset(active),
                          min((start for start, _ in active.values()), default=None),
                          max((end for _, end in active.values()), default=None)))
        return points, spans

    def _index(self, chrom):
        if chrom not in self.chromosomes:
            intervals = self.unindexed.pop(chrom, None)
            if intervals is None:
                return None
            self.chromosomes[chrom] = self._build(intervals)
        return self.chromosomes[chrom]

    def annotation(self, chrom, start, end):
        """Inclusive endpoints with the one-neighbor tolerance in annotation.t.hpp."""
        index = self._index(chrom)
        if index is None:
            return frozenset()
        boundaries, spans = index
        if start > end:
            start, end = end, start
        left, right = bisect_right(boundaries, start), bisect_right(boundaries, end)
        first, last = spans[left][0], spans[right][0]
        if start == end:
            return first
        # The original index uses inclusive ends, one less than the next change.
        if left + 1 < len(boundaries) and boundaries[left] - 1 - start <= 2:
            first |= spans[left + 1][0]
        if right and end - (boundaries[right - 1] - 1) <= 2:
            last |= spans[right - 1][0]
        return (first & last) or (first | last)

    def find(self, chrom, forward_start, reverse_end):
        index = self._index(chrom)
        if index is None:
            return None
        boundaries, spans = index
        left = bisect_right(boundaries, forward_start)
        right = bisect_right(boundaries, reverse_end)
        if left == right:
            return None
        upstream, _, upstream_end = spans[left]
        downstream, downstream_start, _ = spans[right]
        if not (upstream or downstream) or not upstream.isdisjoint(downstream):
            return None
        if not upstream:
            return downstream_start - 1, downstream_start
        return upstream_end, downstream_start if downstream else upstream_end + 1


def _proper_readthrough_boundaries(chrom, forward_start, reverse_end, bins):
    if isinstance(bins, _ReadthroughBoundaries):
        return bins.find(chrom, forward_start, reverse_end)
    upstream = {gene: stop - 1 for lo, stop, gene in bins.get((chrom, forward_start // _BIN), ())
                if lo <= forward_start < stop}
    downstream = {gene: lo for lo, stop, gene in bins.get((chrom, reverse_end // _BIN), ())
                  if lo <= reverse_end < stop}
    if upstream.keys() & downstream.keys() or not (upstream or downstream):
        return None
    if not upstream:
        downstream_start = min(downstream.values())
        return downstream_start - 1, downstream_start
    upstream_end = max(upstream.values())
    return upstream_end, min(downstream.values(), default=upstream_end + 1)


def _proper_readthrough_intron(segment, left_end, right_start):
    if len(segment.operations) < 3:
        return None
    position = segment.start
    query = 0
    for index, (size, operation) in enumerate(segment.operations):
        if operation == "N" and (position <= left_end < position + size
                                 or position < right_start <= position + size):
            return index, position + size, query
        if operation in "MDN=X":
            position += size
        if operation in "MIS=X":
            query += size
    return None


def _readthrough_parts(segment, intron, length):
    index, next_start, alignment_prefix = intron
    parts = segment.operations[:index] + ((length - alignment_prefix, "S"),)
    before = _segment(segment.chrom, segment.start, segment.reverse,
                      "".join(f"{size}{op}" for size, op in parts if size))
    parts = ((alignment_prefix, "S"),) + segment.operations[index + 1:]
    after = _segment(segment.chrom, next_start, segment.reverse,
                     "".join(f"{size}{op}" for size, op in parts if size))
    return before, after


def _proper_readthrough_geometry(forward, reverse, forward_length, reverse_length, boundaries):
    if boundaries is None or forward.reverse or not reverse.reverse or forward.chrom != reverse.chrom:
        return None
    left_end, right_start = boundaries
    a = _proper_readthrough_intron(forward, left_end, right_start)
    b = _proper_readthrough_intron(reverse, left_end, right_start)
    if a is None and b is None:
        if reverse.start >= right_start and forward.end <= left_end:
            return (), None
        return None
    if a is not None and (b is None or a[2] < reverse_length - b[2]):
        lower, upper = _readthrough_parts(forward, a, forward_length)
        partner = _readthrough_parts(reverse, b, reverse_length)[1] if b is not None else reverse
        return (lower, upper, 1), partner
    lower, upper = _readthrough_parts(reverse, b, reverse_length)
    partner = _readthrough_parts(forward, a, forward_length)[0] if a is not None else forward
    return (upper, lower, 1), partner


@dataclass
class _PairOrigins:
    """Track the records that own sparse candidates across passes over one BAM."""
    readthrough: dict = field(default_factory=dict)
    tandem: dict = field(default_factory=dict)
    mate_entries: dict = field(default_factory=dict)

    def mate(self, key):
        entry = self.mate_entries.get(key)
        return entry[0] if entry is not None else None

    def select(self, key, ordinal, readthroughs, tandems):
        proper = readthroughs.get(key) if self.readthrough.get(key) == ordinal else None
        tandem = tandems.get(key) if self.tandem.get(key) == ordinal else None
        return proper, tandem


def _proper_readthroughs(source, bins, min_mapq, *, coverage_events=None, tandem_fasta=None, tandem_calls=None,
                         origins=None, interesting_contigs=()):
    gene_boundaries = _ReadthroughBoundaries(bins) if bins is not None else None
    pending = {}
    result = {}
    occupied = set()
    tandem_owners = {}
    if tandem_fasta is not None and tandem_calls is None:
        raise ValueError("Tandem detection requires an output mapping")
    for ordinal, current in enumerate(source.fetch(until_eof=True, multiple_iterators=True)):
        if (current.is_unmapped or current.is_paired and current.mate_is_unmapped
                or current.is_secondary and not current.has_tag("HI")):
            continue
        if not current.is_paired:
            if tandem_fasta is not None and not current.is_supplementary:
                call = _tandem_call(current, None, tandem_fasta, min_mapq, interesting_contigs)
                if call is not None:
                    tandem_calls[call[0]] = call[1]
                    if origins is not None:
                        origins.tandem[call[0]] = ordinal
            continue
        hit = _mate_key(current)[:2]
        if current.is_supplementary:
            if _correct_split_clip(current):
                occupied.add(hit)
            continue
        if not current.is_proper_pair:
            occupied.add(hit)
            continue
        saved = pending.pop(hit, None)
        if saved is None:
            pending[hit] = current, ordinal
            continue
        previous, earlier = saved
        tandem = (_tandem_call(current, previous, tandem_fasta, min_mapq, interesting_contigs)
                  if tandem_fasta is not None else None)
        if tandem is not None:
            # Both ends and the local alignment append to the same HI+"ITD"
            # list regardless of which end was clipped. Two such triples
            # fail paired-end validation (read_chimeric_alignments.cpp:450-485).
            # Keep the per-pair ITD decision for the SA / read-through branch.
            if hit in tandem_owners:
                key = tandem_owners[hit]
                tandem_calls.pop(key, None)
                if origins is not None:
                    origins.tandem.pop(key, None)
                    origins.mate_entries.pop(key, None)
            else:
                key = tandem_owners[hit] = tandem[0]
                tandem_calls[key] = tandem[1]
                if origins is not None:
                    is_current = key == _mate_key(current)
                    origins.tandem[key] = ordinal if is_current else earlier
                    other = previous if is_current else current
                    mate = _segment(other.reference_name, other.reference_start, other.is_reverse, other.cigarstring,
                                    other.get_tag("NM") if other.has_tag("NM") else 0)
                    if mate is not None:
                        origins.mate_entries[key] = mate, _forward_bases(other, mate)
        if gene_boundaries is None:
            continue
        read, reverse = (previous, current) if current.is_reverse else (current, previous)
        # Only an SA tag with an outer clip takes priority over read-through
        # extraction. Test real records, not the RNEXT/PNEXT or mate flags.
        if any(r.has_tag("SA") and _correct_split_clip(r) for r in (read, reverse)):
            occupied.add(hit)
            continue
        if tandem is not None:
            # The synthetic ITD has an independent identity. Suppress
            # read-through for this physical pair only, not its entire HI.
            continue
        if (read.is_reverse or not reverse.is_reverse or read.reference_id != reverse.reference_id
                or any(not r.query_length or r.reference_end is None for r in (read, reverse))):
            continue
        boundary = _proper_readthrough_boundaries(read.reference_name, read.reference_start,
                                                  reverse.reference_end, gene_boundaries)
        if boundary is None:
            continue
        key = _mate_key(read)
        a = _segment(read.reference_name, read.reference_start, False, read.cigarstring,
                     read.get_tag("NM") if read.has_tag("NM") else 0)
        b = _segment(reverse.reference_name, reverse.reference_start, True, reverse.cigarstring,
                     reverse.get_tag("NM") if reverse.has_tag("NM") else 0)
        if a is None or b is None:
            continue
        geometry = _proper_readthrough_geometry(a, b, read.query_length, reverse.query_length, boundary)
        if geometry is None:
            continue
        pair, partner = geometry
        # extract_read_through_alignment returns true for a split only
        # when insertion succeeded, but always for a contained mate pair.
        # Coverage consumes that return value before malformed alignments
        # are removed. Identify the pair by the second record's BAM ordinal.
        if coverage_events is not None and (not pair or hit not in occupied):
            coverage_events.add((*hit, ordinal))
        if hit in occupied:
            continue
        occupied.add(hit)
        if read.mapping_quality < min_mapq or reverse.mapping_quality < min_mapq:
            continue
        if not pair:
            if _hard_clipped(a) or _hard_clipped(b):
                continue
            result.setdefault(key, ((), a, None))
            result.setdefault(_mate_key(reverse), ((), b, None))
            if origins is not None:
                origins.readthrough.setdefault(key, ordinal if read is current else earlier)
                origins.readthrough.setdefault(_mate_key(reverse), ordinal if reverse is current else earlier)
        elif pair[0] is not None and pair[1] is not None and partner is not None:
            if _hard_clipped(pair[pair[2]]) or _hard_clipped(partner):
                continue
            split, mate = (reverse, read) if pair[0].reverse else (read, reverse)
            result.setdefault(_mate_key(split), (pair, partner, _forward_bases(mate, partner)))
            if origins is not None:
                origins.readthrough.setdefault(_mate_key(split), ordinal if split is current else earlier)
    return result


def _readthroughs_from_bam(bam, bins, min_mapq, tandem_reference, interesting_contigs=()):
    with (AlignmentFile(str(bam), "rb") as source,
          (FastaFile(str(tandem_reference)) if tandem_reference is not None else nullcontext()) as raw):
        coverage_events = set()
        calls, origins = {}, _PairOrigins()
        fasta = _FusionReference(raw, source.references) if raw is not None else None
        result = _proper_readthroughs(source, bins, min_mapq, coverage_events=coverage_events,
                                      tandem_fasta=fasta, tandem_calls=calls, origins=origins,
                                      interesting_contigs=interesting_contigs)
        return result, coverage_events, calls, origins


def _genomic_sides(key, contig_order):
    first, second, a, b = key
    left, right = ((contig_order.get(point.chrom, len(contig_order)), point.chrom, point.position)
                   for point in (first, second))
    return (second, first, b, a) if left > right else key


def _multimapper_rank(key, score, support, by_gene, gene_order, contig_order):
    """Arriba filter_multimappers.cpp: compare the two coding flags before coordinates."""
    first, second, a, b = _genomic_sides(key, contig_order)
    return (-score, -support, not any(tx.cds for tx in by_gene.get(a, ())),
            not any(tx.cds for tx in by_gene.get(b, ())),
            contig_order.get(first.chrom, len(contig_order)), contig_order.get(second.chrom, len(contig_order)),
            first.position, second.position, first.direction == "upstream", second.direction == "upstream",
            gene_order.get(a, len(gene_order)), gene_order.get(b, len(gene_order)), key)


def _resolve_intergenic_copies(segment, genes, mate_genes, index, by_gene):
    """Resolve overlapping dummy annotations at the outer alignment base (arriba.cpp)."""
    if len(genes) != 1:
        return genes
    first = next(iter(genes))
    copies = index.intergenic_duplicates.get(first)
    if not copies:
        return genes
    outer = segment.end - 1 if segment.reverse else segment.start
    for gene in reversed(copies):
        lo, hi = index.intergenic_bounds[gene]
        if lo <= outer < hi:
            return (gene,)
    # Arriba initializes the fallback to MATE1's first annotation, before
    # swapping arms into reference order. It may lie on another chromosome.
    order = getattr(by_gene, "gene_order", {})
    return (min(mate_genes, key=lambda g: (order.get(g, len(order)), g)),)


def _collate_multimapping_pair(arms, hit_id, is_first, segment, sequence, genes, rejection,
                               clusters, reference, is_spliced, *, by_gene, disabled, duplicate_templates,
                               unique_pairs=None, pair_order="read1", gene_index=None):
    """Keep both ends of one HI together, even if the two ends arrive out of order."""
    other = arms.pop((*hit_id, not is_first), None)
    own = segment, sequence, genes, rejection
    if other is None:
        arms[(*hit_id, is_first)] = own
        return
    own_first = (not segment.reverse if pair_order == "forward" else
                 is_first if pair_order == "read1" else pair_order == "last")
    a, b = (own, other) if own_first else (other, own)
    if gene_index is not None and gene_index.intergenic_duplicates:
        a = (*a[:2], _resolve_intergenic_copies(a[0], a[2], a[2], gene_index, by_gene), a[3])
        b = (*b[:2], _resolve_intergenic_copies(b[0], b[2], a[2], gene_index, by_gene), b[3])
    name, hi = hit_id
    score = alignment_score(reference, is_spliced, a[:3], b[:3]) if unique_pairs is None else 0
    hit = AlignmentHit(score, pair=(a, b))
    left, right = a[0].edge(first=False), b[0].edge(first=False)
    rejected = {a[3], b[3]}
    if (duplicate_templates is not None and not duplicate_templates.external
            and duplicate_templates.is_duplicate(hit_id, a[0], b[0])):
        rejected.add("duplicates")
    rejected.add(_pair_geometry_filter(left, right, a[0], b[0], a[2], b[2], by_gene, disabled))
    reason = next((r for r in ("duplicates", "uninteresting_contigs", "read_through", "small_insert_size",
                               "long_gap", "same_gene", "hairpin", "mismatches", "low_entropy")
                   if r in rejected), None)
    if reason:
        hit.pair = ((*a[:3], reason), b)
    for gene_a in a[2]:
        for gene_b in b[2]:
            key = ((right, left, gene_b, gene_a) if (right.chrom, right.position) < (left.chrom, left.position)
                   else (left, right, gene_a, gene_b))
            hit.assignments[key] = None if reason else True
    if unique_pairs is not None:
        unique_pairs.append((name, hi, hit))
    else:
        clusters[name][str(hi)] = hit


def _resolve_multimappers(clusters, candidates, discordant, rejected, by_gene, references, mate_distance,
                          clipped_ends, selected_mate_hits):
    """Compare physical hits against a frozen support tally, before adding any winner."""
    if not clusters:
        return
    contig_order = {chrom: i for i, chrom in enumerate(references)}
    gene_order = {gene: i for i, gene in enumerate(by_gene)}
    support = Counter()
    competing = {key for hits in clusters.values() if len(hits) > 1
                 for hit in hits.values() for key in hit.assignments}
    if competing:
        # Count eligible discordant mates at the actual breakends, not just at
        # the primary positions recorded on the two SAM records.
        groups = {key[2:] for key in competing}
        pairs = defaultdict(list)
        for (name, first), entries in discordant.items():
            if first:
                for a, gene_a, _, _ in entries:
                    for b, gene_b, _, _ in discordant.get((name, False), ()):
                        genes = (gene_b, gene_a) if b < a else (gene_a, gene_b)
                        if genes in groups:
                            pairs[genes].append((min(a, b), max(a, b), name, False, False))
        index = _index_discordant_mates(pairs)
        for key in competing:
            evidence = candidates.get(key)
            exact = bool(evidence and evidence.has_split_fragments())
            recruited = {name for name, _, _ in _matching_discordant_mates(
                index, key[0], key[1], key[2:], mate_distance, by_gene=by_gene, exact=exact)}
            support[key] = (len(evidence.split_reads) if evidence else 0) + min(
                len(recruited), _ARRIBA_SUBSAMPLING_THRESHOLD)

    def rank(key, votes):
        return _multimapper_rank(key, 0, votes, by_gene, gene_order, contig_order)

    for name, hi, hit, winner in ranked_hits(clusters, support, rank):
        if hit.pair is not None:
            if winner and any(hit.assignments.values()):
                if selected_mate_hits is not None:
                    selected_mate_hits[name] = hi
                for first, (segment, sequence, genes, _) in zip((True, False), hit.pair, strict=True):
                    end = segment.edge(first=False)
                    discordant[name, first].extend((end, gene, segment, sequence) for gene in genes)
                    if clipped_ends is not None and _discordant_breakpoint_clipping(segment) >= 3:
                        clipped_ends[name].append((end.chrom, end.position))
            else:
                reason = hit.pair[0][3] or hit.pair[1][3] or "multimappers"
                for key in hit.assignments:
                    if key in candidates:
                        candidates[key].discard(reason, name, 2)
                    else:
                        rejected[key].discard(reason, name, 2)
            continue
        for key, member in hit.assignments.items():
            evidence = candidates[key]
            if winner and hit.side is not None:
                evidence.select_hit(hit.side, name, hi)
                if hit.tandem is not None:
                    evidence.retain_tandem(hit.side, name, hit.tandem)
            if member is None:
                continue
            anchors, spans, exonic, realigned = member
            if not winner:
                evidence.discard("multimappers", name, anchors[2])
            elif realigned:
                evidence.discard("mismappers", name, anchors[2])
                evidence.retain_late_realign_split(name, anchors, spans)
            else:
                evidence.add(name, *anchors, spans=spans)
                evidence.exonic_support |= exonic


def _rank_published_fusions(rows, by_gene, contig_order):
    """Rank gene pairs by their best event, before rearranging ends into donor order."""
    if len(rows) < 2:
        return rows
    gene_order = getattr(by_gene, "gene_order", None) or {gene: i for i, gene in enumerate(by_gene)}
    groups = defaultdict(list)
    for row in rows:
        first, second, a, b = _genomic_sides((row["first"], row["second"], *row["genes"]), contig_order)
        rank = (("high", "medium", "low").index(row["confidence"]), -sum(row["split"]) - row["discordant"],
                c_float(row["expected"]).value, gene_order.get(a, len(gene_order)),
                gene_order.get(b, len(gene_order)), first.position, second.position)
        groups[a, b].append((rank, row))
    for entries in groups.values():
        entries.sort(key=lambda entry: entry[0])
    return [row for entries in sorted(groups.values(), key=lambda group: group[0][0]) for _, row in entries]


def _fragment_gap_limit(observations, by_gene, fallback, boundaries):
    if len(observations) < 10000:
        return fallback
    order = {gene: i for i, gene in enumerate(by_gene)}
    gaps = []
    for _, chrom, end, start, genes, left_length, right_length in sorted(observations.values(),
                                                                        key=lambda row: row[0])[:100001]:
        distance = abs(end - start)
        if genes:
            gene = min(genes, key=lambda gene: order.get(gene, len(order)))
            distance = _mate_intragenic_spliced_distance(
                Breakpoint(chrom, end, "downstream"), Breakpoint(chrom, start, "upstream"),
                by_gene.get(gene, ()), boundaries(chrom))
        gaps.append(signed_gap(distance, end, start, left_length, right_length))
    return estimate_gap_limit(gaps, fallback)


def _observe_fragment(observations, name, mate, primary, supplementary, genes, positional):
    if mate is None or mate.chrom != primary.chrom or mate.reverse == primary.reverse:
        return
    key = _positional_duplicate_key(mate, supplementary) if positional else name
    if key in observations and observations[key][0] <= name:
        return
    forward, reverse = (primary, mate) if mate.reverse else (mate, primary)
    lengths = tuple(sum(size for size, op in segment.operations if op in "MIS=X")
                    for segment in (forward, reverse))
    observations[key] = name, forward.chrom, forward.end - 1, reverse.start, genes, *lengths


class _IntergenicRegions:
    """Collect unannotated breakends during the existing mate scan, before filtering."""

    def __init__(self, index):
        self.index = index
        self.pending = []
        self.split_lengths = {}

    def observe(self, read):
        if read.is_paired:
            # Paired supplementary breakpoints come from the trimmed segment.
            # Keep the primary geometry and trim length, not the sequence.
            if read.is_supplementary:
                return
            if _correct_split_clip(read):
                clip = read.cigartuples[-1 if read.is_reverse else 0][1]
                self.split_lengths[_mate_key(read)] = read.reference_name, read.is_reverse, read.query_length - clip
        chrom, start, end = read.reference_name, read.reference_start, read.reference_end - 1
        if not self.index.annotation(chrom, start, end):
            self.pending.append((_mate_key(read), read.is_supplementary, chrom, start, end, read.is_reverse))

    def finish(self, masks, supplements, malformed, mates, readthroughs, tandems, origins=None):
        points = defaultdict(list)

        def annotated(segment):
            return segment is not None and self.index.annotation(segment.chrom, segment.start, segment.end - 1)

        def opposite(key):
            return mates.get((key[0], key[1], not key[2]))

        def add(segment, split=False):
            if not annotated(segment):
                point = segment.edge(first=split)
                points[point.chrom].append(point.position)

        valid_splits = set()
        for key, (chrom, reverse, length) in self.split_lengths.items():
            arm = key[:3]
            if key[:2] in malformed or arm not in supplements or len(supplements[arm]) != 1:
                continue
            mate = opposite(key)
            if mate is None or mate.chrom != chrom or mate.reverse == reverse or _hard_clipped(mate):
                continue
            segment = supplements[arm][0]
            if isinstance(segment, Segment):
                adjusted = _trim_supplement(segment, length)
                if adjusted is not None:
                    valid_splits.add(arm)
                    add(adjusted)
        self.split_lengths.clear()
        for key, supplemental, chrom, start, end, reverse in self.pending:
            hit = key[:2]
            if hit in malformed:
                continue
            if supplemental:
                if key[:3] not in supplements:
                    continue
                split = False
            elif key[:3] in supplements:
                if isinstance(supplements[key[:3]][0], Segment) and key[:3] not in valid_splits:
                    continue
                if annotated(opposite(key)):
                    continue
                split = True
            elif (key[0], key[1], not key[2]) in supplements or masks.get(hit, 0) & 3 != 3:
                continue
            else:
                split = False
            points[chrom].append(start if split != reverse else end)
        self.pending.clear()
        for pair, mate, _ in readthroughs.values():
            if pair:
                if not annotated(mate):
                    add(pair[pair[2]], True)
                add(pair[1 - pair[2]])
            else:
                add(mate)
        for key, pair in tandems.items():
            if not annotated(origins.mate(key) if origins is not None else opposite(key)):
                add(pair[pair[2]], True)
            add(pair[1 - pair[2]])

        # The gene index stores start-1 and inclusive end. A new region
        # starts at the first known boundary, even within the 10 kb radius.
        regions, bounds, duplicates = {}, {}, {}
        starts = defaultdict(list)
        for chrom, coordinates in points.items():
            index = self.index._index(chrom)
            changes = index[0] if index is not None else ()
            previous = boundary = None
            for position in sorted(coordinates):
                if previous is None or position - previous > 10000 or position >= boundary:
                    gene = (f"intergenic:{chrom}:at:{position}", "intergenic")
                    # A repeated observation at the last intergenic base
                    # creates another singleton in the original gene index.
                    # Retain its ID, even when both observations later merge.
                    if position == previous:
                        copies = duplicates.setdefault(gene, [gene])
                        gene = (f"{gene[0]}:{len(copies)}", "intergenic")
                        copies.append(gene)
                    starts[chrom].append((position, gene))
                    slot = bisect_right(changes, position)
                    boundary = changes[slot] - 1 if slot < len(changes) else float("inf")
                regions.setdefault((chrom, position), gene)
                bounds[gene] = starts[chrom][-1][0], position + 1
                previous = position
        self.index.intergenic = regions
        self.index.intergenic_duplicates = duplicates
        self.index.intergenic_bounds = bounds
        self.index.intergenic_starts = starts


def _interval_genes(segment, point, bins, gene_index):
    # This pass runs only after exon-based disambiguation. A hit in
    # the gene body must not retroactively turn on an exonic flag.
    annotated = gene_index.annotation(segment.chrom, segment.start, segment.end - 1)
    if annotated:
        return tuple(sorted(annotated))
    dummy = getattr(gene_index, "intergenic", {}).get((point.chrom, point.position))
    if dummy is None:
        starts = getattr(gene_index, "intergenic_starts", {}).get(point.chrom, ())
        slot = bisect_left(starts, (point.position + 1,)) - 1
        if slot >= 0:
            candidate = starts[slot][1]
            if point.position < gene_index.intergenic_bounds[candidate][1]:
                dummy = candidate
    return (dummy,) if dummy is not None else _fusion_genes(bins, point)


def _rt_split_genes(primary, supplementary, mate, split_fallback, supplement_fallback,
                    exon_genes, gene_index):
    """Count MATE1 and SUPPLEMENTARY after the two annotation passes."""
    split_set = exon_genes(primary)
    mate_set = exon_genes(mate) if mate is not None else set()
    supplement_set = exon_genes(supplementary)
    common = split_set & mate_set or split_set | mate_set
    if not split_set or len(common) < len(split_set):
        split_set = common
    if not mate_set or len(common) < len(mate_set):
        mate_set = common

    def full_span(segment):
        return (gene_index.annotation(segment.chrom, segment.start, segment.end - 1)
                if segment is not None else set())

    split_set = split_set or full_span(primary)
    mate_set = mate_set or full_span(mate)
    common = split_set & mate_set or split_set | mate_set
    if not mate_set or len(common) < len(mate_set):
        mate_set = common
    return mate_set or split_fallback, supplement_set or full_span(supplementary) or supplement_fallback


def _collect(bam: Path, reference: Path, bins, by_gene, min_mapq: int,
             interesting_contigs: tuple[str, ...], viral_filters, disabled, mismatch_pvalue, external_duplicate_marking,
             mate_distance, *, strandedness="auto", fragment_observations=None, clipped_ends=None, mate_exonic_evidence=None, chimeric_gene_reads=None, readthrough_names=None, readthrough_hits=None,
             duplicate_mate_rows=None, parallel_scan=False, in_vitro_mates=None, in_vitro_mismatches=None,
             selection_mismatches=None, selection_seed_geometry=None, lexical_owners=None,
             gene_selection_mates=None, gene_selection_splits=None, original_split_reads=None,
             minimum_mate_rows=None, mate_strands=None, mate_seed_exons=None, spliced_multihits=None,
             selected_mate_hits=None, duplication_census=None, late_queries=None, mate_anchors=None, hit_groups=None,
             readthrough_events=None, protein_mate_pairs=None):
    from .fusion_strandedness import assign_strands, detect_strandedness, observe

    if strandedness not in {"auto", "yes", "reverse", "no"}:
        raise ValueError("Unsupported Arriba strandedness")
    library_votes = {}
    library_genes = by_gene.gene_index if isinstance(by_gene, _Annotation) else _ReadthroughBoundaries(bins)
    strand_overrides = []
    candidates = defaultdict(Evidence)
    discordant = defaultdict(list)
    entropy_filtered_mates = defaultdict(list)
    mismatch_filtered_ends = defaultdict(list)
    extra_rt_ends = defaultdict(list)
    gene_selection_arms = {}
    @lru_cache(maxsize=8192)
    def original_split_genes(segment):
        return _aligned_gene_annotation(segment, bins, by_gene, original_breakends=True)

    uninteresting_filtered_mates = defaultdict(list)
    excluded_mate_starts = {}
    rejected_chimeric_pairs = defaultdict(Evidence)
    multimapped = defaultdict(dict)
    multi_pairs = {}

    def is_spliced(chrom, position, direction, genes):
        return any(_alignment_splice_boundary(chrom, position, direction, by_gene.get(gene, ()))
                   for gene in genes)

    mapped = 0
    expression = Counter()
    duplicate_owners = {}
    positional_duplicates = "duplicates" not in disabled and not external_duplicate_marking
    duplicate_templates = None if "duplicates" in disabled else _DuplicateTemplates(external_duplicate_marking)
    filter_entropy = "low_entropy" not in disabled
    with AlignmentFile(str(bam), "rb") as source, FastaFile(str(reference)) as raw_fasta:
        fasta = _FusionReference(raw_fasta, source.references)
        realigner = FusionRealigner(fasta, by_gene, mate_distance) if "mismappers" not in disabled else None
        mate_sequences = {} if (realigner is not None or filter_entropy
                                or "mismatches" not in disabled or "multimappers" not in disabled) else None
        # Read-through and tandem detection share one collation stream.
        # The filter switch controls late recovery, not ITD recognition.
        pool = (ProcessPoolExecutor(max_workers=1, mp_context=get_context("spawn")) if parallel_scan else nullcontext())
        with pool as scan:
            readthrough = (scan.submit(_readthroughs_from_bam, bam, bins, min_mapq, reference, interesting_contigs)
                           if scan is not None else None)
            hit_masks = defaultdict(int)
            sa_ordinals, reused_sa, orphan_primaries = {}, set(), {}
            unannotated = _IntergenicRegions(library_genes)
            split_read_mates, supplements = _split_read_mates(source, min_mapq, mate_sequences, hit_masks,
                                                            duplicate_templates, unannotated, sa_ordinals, reused_sa,
                                                            orphan_primaries)
            sa_ordinals = {hit: sa_ordinals[hit] for hit in reused_sa if hit in sa_ordinals}
            supplemental_counts = Counter()
            for key, rows in supplements.items():
                supplemental_counts[key[:2]] += len(rows)
            split_hits = set(supplemental_counts)
            malformed = {hit for hit, count in supplemental_counts.items() if count != 1}
            malformed.update(hit for hit, mask in hit_masks.items() if mask & 8)
            # A properly clipped SA-tagged pair with no supplementary
            # record has two primary records in the original mates_t.
            incomplete_splits = {hit for hit, mask in hit_masks.items()
                                 if mask & 4 and hit not in split_hits and hit not in malformed
                                 and hit_groups is not None}
            del supplemental_counts
            if readthrough is None:
                coverage_events = set()
                itd_calls, origins = {}, _PairOrigins()
                proper_readthrough = _proper_readthroughs(
                    source, bins, min_mapq, coverage_events=coverage_events,
                    tandem_fasta=fasta, tandem_calls=itd_calls, origins=origins,
                    interesting_contigs=interesting_contigs)
            else:
                proper_readthrough, coverage_events, itd_calls, origins = readthrough.result()
        if readthrough_events is not None:
            readthrough_events.update(coverage_events)
        del coverage_events
        if orphan_primaries:
            restored = _attach_readthrough_supplements(proper_readthrough, origins, supplements, orphan_primaries)
            for hit in restored:
                # The extracted split now owns the three physical records,
                # including the sole supplementary. Do not register it twice.
                supplements.pop((*hit, True), None)
                supplements.pop((*hit, False), None)
                hit_masks.pop(hit, None)
                split_hits.discard(hit)
                malformed.discard(hit)
                if duplicate_templates is not None:
                    duplicate_templates.arms.pop(hit, None)
        del orphan_primaries
        # An earlier successful read-through insertion plus subsequent
        # primary chimeric records exceeds the two/three-record limit.
        # Coverage above consumed the insertion result before this gate.
        collisions = {key[:2] for key in proper_readthrough if hit_masks.get(key[:2], 0) & (16 | 32)}
        for hit in collisions:
            hit_masks[hit] |= 8
        malformed.update(collisions)
        incomplete_splits.difference_update(collisions)
        if split_hits or collisions:
            proper_readthrough = {key: value for key, value in proper_readthrough.items()
                                  if key[:2] not in split_hits and key[:2] not in collisions}
        unannotated.finish(hit_masks, supplements, malformed, split_read_mates, proper_readthrough, itd_calls, origins)
        if isinstance(by_gene, _Annotation):
            # arriba.cpp:230-255,323-325 appends all dummy regions before
            # numbering genes, including those with no surviving support.
            for chrom in sorted(library_genes.intergenic_starts,
                                key=lambda name: (by_gene.contig_order.get(name, len(by_gene.contig_order)), name)):
                for _, gene in library_genes.intergenic_starts[chrom]:
                    by_gene.gene_order.setdefault(gene, len(by_gene.gene_order))
        multi_names = _chimeric_multihits(hit_masks, supplements, proper_readthrough, itd_calls)
        proper_incomplete = {hit for hit in incomplete_splits if hit_masks[hit] & 16}
        if duplicate_templates is not None:
            for hit in malformed:
                duplicate_templates.arms.pop(hit, None)
            duplicate_templates.prepare(split_read_mates, proper_readthrough, itd_calls, proper_incomplete, origins)
            duplicate_owners.update({geometry: label.rsplit(",", 1)[0]
                                     for geometry, label in duplicate_templates.owners.items()})
            if lexical_owners is not None:
                lexical_owners.update(duplicate_owners)
        discordant_split_hits = {hit for hit in reused_sa if hit in split_hits and hit_masks.get(hit, 0) & 32}
        del hit_masks
        readthrough_templates = {key[0] for key in proper_readthrough}
        protein_pair_names = ({key[0] for key, entry in proper_readthrough.items() if not entry[0]}
                              | {hit[0] for hit in proper_incomplete}) if protein_mate_pairs is not None else set()
        proper_counts = Counter()
        if readthrough_names is not None:
            readthrough_names.update(readthrough_templates)
        if readthrough_hits is not None:
            readthrough_hits.update(key[:2] for key in proper_readthrough)
        genome_size = sum(length for chrom, length in zip(fasta.references, fasta.lengths, strict=True)
                          if not interesting_contigs or contig_matches(chrom, interesting_contigs))
        viral = viral_filters[0]
        count_contig = tuple(not interesting_contigs or contig_matches(chrom, interesting_contigs)
                             for chrom in source.references)
        for ordinal, read in enumerate(source.fetch(until_eof=True)):
            if read.is_unmapped or read.is_paired and read.mate_is_unmapped or read.is_supplementary:
                continue
            # Arriba counts alignments before applying candidate-specific filters.
            # A secondary alignment has its own hit only when the STAR HI tag is present.
            if count_contig[read.reference_id] and (not read.is_secondary or read.has_tag("HI")):
                mapped += 1
            if read.is_secondary and not read.has_tag("HI"):
                continue
            proper_index = None
            if read.is_proper_pair and read.query_name in protein_pair_names:
                hit = _mate_key(read)[:2]
                proper_index = proper_counts[hit]
                proper_counts[hit] += 1
            if read.mapping_quality < min_mapq:
                continue
            if (read.is_proper_pair and not read.has_tag("SA")
                    and (not incomplete_splits or _mate_key(read)[:2] not in incomplete_splits)
                    and (not split_hits or _mate_key(read)[:2] not in split_hits)
                    and (not readthrough_templates or read.query_name not in readthrough_templates)):
                cigar = read.cigartuples
                if cigar and (cigar[0][0] in (0, 7, 8) and cigar[0][1] > 0 if len(cigar) == 1 else
                              all(operation in (0, 1, 2, 3, 7, 8) and length > 0 for operation, length in cigar)
                              and any(operation in (0, 7, 8) for operation, _ in cigar)):
                    # An unclipped proper pair without split evidence contributes
                    # its reference midpoint to expression, including across introns.
                    if not (external_duplicate_marking and "duplicates" not in disabled and read.is_duplicate):
                        midpoint = (read.reference_start + read.reference_end - 1) // 2
                        expression.update(_genes(bins, read.reference_name, midpoint))
                    continue
            primary = _segment(read.reference_name, read.reference_start, read.is_reverse, read.cigarstring or "",
                               read.get_tag("NM") if read.has_tag("NM") else 0)
            if primary is None:
                continue
            marked_duplicate = (duplicate_templates is not None and external_duplicate_marking
                                and (read.is_duplicate or _mate_key(read)[:2] in duplicate_templates.marked))
            multi_alignment = read.query_name in multi_names
            multimap = multi_alignment and (hit_groups is not None or "multimappers" not in disabled)
            identity = _mate_key(read)[:2]
            # SA admits the proper pair, but FSUPPLEMENTARY + FREAD1 assigns
            # its split arm. A discordant pair enters independently of SA.
            selected_primary = ((identity not in sa_ordinals or ordinal in sa_ordinals[identity])
                                and (not read.is_proper_pair or identity not in discordant_split_hits))
            chimeric = (selected_primary and identity not in malformed and identity not in incomplete_splits
                        and (_mate_key(read) in supplements if read.is_paired and identity in split_hits
                             else read.has_tag("SA") and _correct_split_clip(read)))
            key = _mate_key(read)
            proper, tandem = origins.select(key, ordinal, proper_readthrough, itd_calls)
            if chimeric or not read.is_proper_pair:
                proper = None
            discordant_pair = identity not in malformed and (selected_primary and identity in proper_incomplete
                               or read.is_paired and not read.is_proper_pair and not read.mate_is_unmapped
                               or proper is not None and not proper[0])
            if discordant_pair and proper_index is not None and proper_index % 2:
                # The BAM replay is grouped by QNAME, then HI. Number only
                # proper primary records in both passes. Extracted mate pairs
                # put the forward end first, SA without a supplement the last
                # record first (read_chimeric_alignments.cpp:182-183,724-726).
                current_first = proper is None or not read.is_reverse
                protein_mate_pairs[identity] = (ProperMatePair(proper_index, proper_index - 1) if current_first
                                                else ProperMatePair(proper_index - 1, proper_index))
            if not marked_duplicate and not chimeric:
                expression.update(_genes(bins, primary.chrom, (primary.start + primary.end - 1) // 2))
            physical_primary = primary
            mate_segment = None
            if tandem is not None:
                mate_segment = origins.mate(key)
            elif chimeric and read.is_paired and not read.mate_is_unmapped:
                mate_segment = split_read_mates.get(_mate_key(read, counterpart=True))
            extracted_split = proper is not None and proper[0] and tandem is None
            if extracted_split:
                extracted_pair, mate_segment, mate_bases = proper
                primary = extracted_pair[extracted_pair[2]]
            read_sequence = _forward_bases(read, primary) if chimeric or discordant_pair or tandem or extracted_split else ""
            mate_entry = None
            if tandem is not None:
                mate_entry = origins.mate_entries.get(key)
            elif chimeric and mate_sequences:
                mate_entry = mate_sequences.get(_mate_key(read, counterpart=True))
            if extracted_split:
                mate_entry = mate_segment, mate_bases
            mate_entropy = False
            if filter_entropy and mate_entry is not None:
                mate_alignment, mate_bases = mate_entry
                mate_entropy = _low_entropy(mate_bases, (mate_alignment,), reverse=mate_alignment.reverse)
            observed = supplements.get(_mate_key(read)[:3], ()) if chimeric and supplements else None
            malformed_split = observed and read.is_paired and (
                mate_segment is None or mate_segment.chrom != primary.chrom
                or mate_segment.reverse == primary.reverse
                or _hard_clipped(mate_segment)
            )
            pairs = ((extracted_pair,) if extracted_split else
                     _split_pairs(read, primary, min_mapq, observed) if chimeric and not malformed_split else ())
            tandem_pair = tandem
            if tandem_pair is not None:
                # A clipped proper pair may simultaneously have an SA hit
                # and a distinct local tandem hypothesis under the same HI.
                pairs = chain(pairs, (tandem_pair,))
            if (chimeric and read.is_proper_pair and mate_segment is not None
                    and primary.operations[-1 if primary.reverse else 0][1] in "SH"
                    and not marked_duplicate and not multimap):
                has_supplement = observed or supplements.get(_mate_key(read, counterpart=True)[:3])
                if not has_supplement:
                    _record_filtered_chimeric_pair(primary, mate_segment, bins, by_gene, disabled, rejected_chimeric_pairs)
            for pair in pairs:
                tandem = pair if pair is tandem_pair else None
                segment1, segment2, primary_side = pair
                primary = pair[primary_side]
                first, second = segment1.edge(first=False), segment2.edge(first=True)
                lengths = segment1.query_end - segment1.query_start, segment2.query_end - segment2.query_start
                # fusions.cpp compares only contig and position. Equal
                # coordinates keep SPLIT_READ first, including hairpins.
                reverse_order = ((first.chrom, first.position, primary_side) >
                                 (second.chrom, second.position, 1 - primary_side))
                left, right = (second, first) if reverse_order else (first, second)
                if spliced_multihits is not None and (multi_alignment or tandem):
                    # Arriba marks multiple complete chimeric hits of a name,
                    # including an independently discovered tandem alignment.
                    spliced_multihits[read.query_name][_mate_key(read)[1], tandem is not None] = 3
                supplementary = segment2 if primary_side == 0 else segment1
                if strandedness == "auto":
                    observe(library_votes, "%s,%s" % _mate_key(read)[:2], primary, supplementary,
                            mate_segment, read.is_read1, library_genes.annotation,
                            lambda gene, chrom: _strand_reverse(by_gene[gene], chrom),
                            lambda point, gene: _arriba_splice_boundary(point, by_gene[gene]))
                duplicate = (marked_duplicate or (not tandem and duplicate_templates is not None
                             and identity in duplicate_templates.supplementary_marked)) or (
                             positional_duplicates and duplicate_templates.is_duplicate(
                    _mate_key(read)[:2], mate_segment or primary, supplementary, bool(tandem)))
                if duplication_census is not None:
                    duplication_census.record(duplicate)
                # Soft-clipped chimeric reads have an explicit primary boundary.
                # In forward read orientation the clipped flank comes first.
                split = segment1 if primary_side == 0 else segment2
                clip, op = split.operations[-1 if split.reverse else 0]
                breakpoint_low_complexity = _clipped_split_homopolymer(read_sequence, clip if op in "SH" else 0)
                entropy = (filter_entropy and not duplicate and (mate_entropy or
                           _low_entropy(read_sequence, (segment1, segment2), reverse=primary.reverse)))
                gap = max(segment1.short_anchor_gap, segment2.short_anchor_gap,
                          mate_segment.short_anchor_gap if mate_segment is not None else 0)
                deletion = (supplementary.start - (split.end - 1) if split.reverse
                            else split.start - (supplementary.end - 1))
                long_gap = (gap >= 700_000 or gap > 0 and split.chrom == supplementary.chrom
                            and split.reverse == supplementary.reverse and 700_000 <= deletion <= 1_500_000)
                mismatches = ("mismatches" not in disabled and not duplicate and _split_mismatches(
                    fasta, mate_entry, split, supplementary, read_sequence, viral,
                    genome_size, mismatch_pvalue, multi_alignment,
                ))
                override_entropy = entropy and _entropy_itd(split, supplementary)
                ordinary_split = (chimeric and tandem is None and mate_segment is not None
                                  and mate_segment.chrom == split.chrom and mate_segment.reverse != split.reverse)
                if extracted_split or ordinary_split or tandem and mate_segment is not None:
                    inconsistent_mate = _inconsistently_clipped_split_mate(split, mate_segment)
                else:
                    inconsistent_mate = _mate_artifact(primary, mate_segment, (left, right))
                overlapping_arms = _aligned_at(first, segment2) or _aligned_at(second, segment1)
                overlapping_mate = _aligned_at(second if primary_side == 0 else first, mate_segment)
                hairpin = overlapping_arms or overlapping_mate
                collinear = (first.chrom == second.chrom and split.reverse == supplementary.reverse
                             and (split.end - 1 <= supplementary.start if split.reverse
                                  else split.start >= supplementary.end - 1))
                mismapper = ("mismappers" not in disabled and not duplicate and not entropy and not mismatches
                             and _extension_matches(fasta, read_sequence, split))
                contig_reason = contig_filter_reason(left.chrom, right.chrom, viral_filters, disabled)
                spans = segment1.end - segment1.start - 1, segment2.end - segment2.start - 1
                anchors = (*reversed(lengths), 1 - primary_side) if reverse_order else (*lengths, primary_side)
                if reverse_order:
                    spans = spans[::-1]
                if mate_segment is not None:
                    # The split side is anchored at MATE1's outer aligned base.
                    # The supplementary side uses its own alignment extremity.
                    mate_anchor = mate_segment.end - 1 if mate_segment.reverse else mate_segment.start
                    mate_span = abs(mate_anchor - split.edge(first=True).position)
                    spans = (spans[0], mate_span) if anchors[2] else (mate_span, spans[1])
                original_left, original_right = (segment2, segment1) if reverse_order else (segment1, segment2)
                left_bases = read_sequence[original_left.query_start:original_left.query_end]
                right_bases = read_sequence[original_right.query_start:original_right.query_end]
                realign_left, realign_right = original_left, original_right
                # Remap the supplemental split segment and the separately sequenced mate.
                if realigner is not None and mate_entry is not None:
                    mate_alignment, mate_bases = mate_entry
                    if mate_alignment.reverse:
                        mate_bases = mate_bases.translate(COMPLEMENT)[::-1]
                    mate_clip, operation = mate_alignment.operations[-1 if split.reverse else 0]
                    if operation in "SH":
                        mate_bases = mate_bases[:-mate_clip] if split.reverse else mate_bases[mate_clip:]
                    clipped = read_sequence[:clip] if op in "SH" else ""
                    if original_left is split:
                        realign_left, left_bases = mate_alignment, mate_bases
                        right_bases = clipped
                    else:
                        realign_right, right_bases = mate_alignment, mate_bases
                        left_bases = clipped
                left_exons = original_split_genes(original_left)
                right_exons = original_split_genes(original_right)
                mate_exons = original_split_genes(mate_segment)
                # A split harvested from a proper pair still votes at the
                # breakpoint, including its retained filtered fragments.
                track_strand = ((chimeric or extracted_split or tandem is not None)
                                and (not multi_alignment or hit_groups is not None) and mate_segment is not None)
                # annotate_alignments fixes each segment's exon membership before
                # resolving its gene identity against the opposite mate. A mate
                # can supply a gene without making the split segment exonic.
                split_exons = int(bool(left_exons)) | (int(bool(right_exons)) << 1)
                if track_strand:
                    strand_vote = _split_strand(original_left, original_right, primary, mate_segment, bins, by_gene)
                primary_exons = left_exons if original_left is primary else right_exons
                shared = (primary_exons & mate_exons) or (primary_exons | mate_exons)
                if shared and (not primary_exons or len(shared) < len(primary_exons)):
                    if original_left is primary:
                        left_exons = shared
                    else:
                        right_exons = shared
                hit_label = "%s,%s" % _mate_key(read)[:2] + ("ITD" if tandem else "")
                if hit_groups is not None:
                    mate_size = len(mate_entry[1]) if mate_entry else len(read_sequence)
                    hit_groups.read_lengths[hit_label] = (mate_size + len(read_sequence)) // 2
                if (fragment_observations is not None and not (duplicate or contig_reason)
                        and (not interesting_contigs or all(
                            contig_matches(point.chrom, interesting_contigs) for point in (left, right)))):
                    # Observe before read-through, complexity, mismatch and hairpin filtering.
                    forward_exons = primary_exons if primary.reverse is False else mate_exons
                    _observe_fragment(fragment_observations, hit_label, mate_segment, primary,
                                      supplementary, shared or forward_exons, positional_duplicates)
                left_genes = (sorted(left_exons) if left_exons else
                              _interval_genes(original_left, left, bins, library_genes))
                right_genes = (sorted(right_exons) if right_exons else
                               _interval_genes(original_right, right, bins, library_genes))
                # Both ends may be intronic. Resolve the split against the
                # opposite mate again, this time using full gene intervals.
                if not primary_exons and not mate_exons and mate_segment is not None:
                    body = library_genes.annotation(primary.chrom, primary.start, primary.end - 1)
                    other = library_genes.annotation(mate_segment.chrom, mate_segment.start, mate_segment.end - 1)
                    combined = (body & other) or (body | other)
                    if combined and (not body or len(combined) < len(body)):
                        if original_left is primary:
                            left_genes = sorted(combined)
                        else:
                            right_genes = sorted(combined)
                if library_genes.intergenic_duplicates:
                    if original_left is primary:
                        left_genes = _resolve_intergenic_copies(primary, left_genes, left_genes, library_genes, by_gene)
                        right_genes = _resolve_intergenic_copies(original_right, right_genes, left_genes, library_genes, by_gene)
                    else:
                        right_genes = _resolve_intergenic_copies(primary, right_genes, right_genes, library_genes, by_gene)
                        left_genes = _resolve_intergenic_copies(original_left, left_genes, right_genes, library_genes, by_gene)
                proximal_split = ("read_through" not in disabled and collinear and any(
                    _proximal_read_through(left, right, a, b, by_gene) for a in left_genes for b in right_genes
                ))
                # The alignment filter is attached to the physical fragment,
                # so alternative gene annotations must see the same decision.
                realigned_fragment = None

                def explains_split():
                    nonlocal realigned_fragment
                    if realigned_fragment is None:
                        if realigner is None:
                            return False
                        mate_length = len(mate_entry[1]) if mate_entry is not None else len(read_sequence)
                        lengths = ((mate_length, len(read_sequence)) if original_left is split
                                   else (len(read_sequence), mate_length))
                        if late_queries is not None:
                            late_queries.split(
                                read.query_name, _mate_key(read)[1], bool(tandem), mismapper,
                                (left_bases, realign_left, right_genes, right.chrom, lengths[0]),
                                (right_bases, realign_right, left_genes, left.chrom, lengths[1]),
                            )
                            realigned_fragment = False
                            return False
                        realigned_fragment = mismapper or any(
                            realigner.matches(left_bases, realign_left, target, right.chrom, read_length=lengths[0])
                            for target in right_genes
                        ) or any(
                            realigner.matches(right_bases, realign_right, target, left.chrom, read_length=lengths[1])
                            for target in left_genes
                        )
                    return realigned_fragment

                if multimap:
                    split_genes, supp_genes = ((left_genes, right_genes) if split is original_left
                                               else (right_genes, left_genes))
                    annotated_mate = None
                    if mate_entry is not None:
                        mate_genes = (mate_exons & set(split_genes)) or mate_exons or split_genes
                        annotated_mate = (*mate_entry, mate_genes)
                    score = alignment_score(fasta, is_spliced, annotated_mate,
                                            (split, read_sequence, split_genes), (supplementary, supp_genes))
                    # HI is a physical alignment identity. Every annotation of
                    # the same alignment shares its disposition, even on ties.
                    hit_id = str(_mate_key(read)[1]) + ("ITD" if tandem else "")
                    scored_hit = multimapped[read.query_name].setdefault(hit_id, AlignmentHit(score))
                    scored_hit.side = anchors[2]
                    if tandem:
                        scored_hit.tandem = split, supplementary, read_sequence, read.is_read1, mate_entry
                if (gene_selection_splits is not None and left.chrom == right.chrom and left.direction != right.direction
                        and not (tandem or marked_duplicate or multimap or entropy or long_gap or mismatches or contig_reason)
                        and not (inconsistent_mate and "inconsistently_clipped" not in disabled)
                        and not (hairpin and "hairpin" not in disabled)):
                    # These are the original alignment exons after the
                    # mate intersection, before fallback to gene intervals.
                    geometry = _positional_duplicate_key(mate_segment or primary, supplementary)
                    for a in left_exons or left_genes:
                        for b in right_exons or right_genes:
                            if a != b and original_split_reads is not None:
                                original_split_reads[left, right, a, b].append((read.query_name, geometry))
                            if a != b and (a not in left_genes or b not in right_genes):
                                gene_selection_splits[left, right, a, b][read.query_name] = anchors[2], geometry
                if chimeric_gene_reads is not None:
                    # The mate opposite the split may have a different annotation.
                    split, supplement = (segment1, segment2) if primary_side == 0 else (segment2, segment1)
                    arms = (left_genes, right_genes) if split is original_left else (right_genes, left_genes)
                    expression_genes = _rt_split_genes(split, supplement, mate_segment, *arms,
                                                       original_split_genes, library_genes)
                    hit = _mate_key(read)[:2]
                    for side, genes in enumerate(expression_genes):
                        for gene in genes:
                            chimeric_gene_reads[gene].add((hit, bool(tandem), side))
                for gene_a in left_genes:
                    for gene_b in right_genes:
                        key = left, right, gene_a, gene_b
                        # The coding-region predicate is a prerequisite for ITD
                        # recovery, not for counting the split in the first place.
                        evidence = candidates[key]
                        label = hit_label
                        if evidence.seed_name is None or label < evidence.seed_name:
                            evidence.seed_name = label
                        evidence.strand_exonic |= split_exons
                        if evidence.seed_spans is None:
                            evidence.seed_spans = {}
                        member_name = label + "\0" if multimap and hit_groups is not None else read.query_name
                        if extracted_split or (chimeric and not tandem and identity in reused_sa
                                               and mate_entry is not None):
                            # Keep exact records when extraction clips both
                            # ends or another proper pair reuses this SA hit's
                            # HI and would overwrite the mate during pileup.
                            if evidence.readthrough_hits is None:
                                evidence.readthrough_hits = {}
                            evidence.readthrough_hits[anchors[2], member_name] = (
                                split, supplementary, read_sequence, mate_segment, mate_entry[1])
                        if mate_segment is None:
                            evidence.seed_spans[anchors[2], member_name] = spans
                        else:
                            signed = list(spans)
                            point = (left, right)[anchors[2]]
                            signed[anchors[2]] = ((point.position - mate_anchor)
                                                  if point.direction == "downstream" else
                                                  (mate_anchor - point.position))
                            evidence.seed_spans[anchors[2], member_name] = tuple(signed)
                        if not multimap and read.has_tag("HI") and read.get_tag("HI") != 1:
                            evidence.select_hit(anchors[2], read.query_name, read.get_tag("HI"))
                        recovery = (anchors, spans) if _short_itd(*key) else None
                        if multimap:
                            scored_hit.assignments.setdefault(key, None)
                        elif tandem:
                            evidence.retain_tandem(anchors[2], read.query_name,
                                                   (split, supplementary, read_sequence, read.is_read1, mate_entry))
                        if track_strand:
                            if evidence.strand_votes is None:
                                evidence.strand_votes = {}
                            evidence.strand_votes[anchors[2], member_name] = strand_vote
                            if strandedness != "no":
                                strand_overrides.append((evidence, (anchors[2], member_name),
                                                         original_left.reverse != (not read.is_read1)))
                        if duplicate:
                            evidence.discard("duplicates", member_name, anchors[2])
                        elif override_entropy:
                            # Nonduplicate ITD alignments are checked again even when
                            # an earlier read filter rejected them (filter_low_entropy.cpp).
                            evidence.discard("low_entropy", member_name, anchors[2])
                        elif interesting_contigs and any(
                            not contig_matches(point.chrom, interesting_contigs) for point in (left, right)
                        ):
                            evidence.discard("uninteresting_contigs", member_name, anchors[2])
                        elif contig_reason:
                            evidence.discard(contig_reason, member_name, anchors[2])
                        elif proximal_split:
                            evidence.discard("read_through", member_name, anchors[2])
                        elif inconsistent_mate and "inconsistently_clipped" not in disabled:
                            evidence.discard("inconsistently_clipped", member_name, anchors[2], recovery=recovery)
                        elif ("homopolymer" not in disabled and breakpoint_low_complexity
                              and not is_spliced(split.chrom, split.edge(first=True).position,
                                                 split.edge(first=True).direction,
                                                 left_genes if split is original_left else right_genes)):
                            evidence.discard("homopolymer", member_name, anchors[2])
                        elif "long_gap" not in disabled and long_gap:
                            evidence.discard("long_gap", member_name, anchors[2])
                        elif ("same_gene" not in disabled and collinear
                              and not set(left_genes).isdisjoint(right_genes)):
                            evidence.discard("same_gene", member_name, anchors[2])
                        elif "hairpin" not in disabled and hairpin:
                            evidence.discard("hairpin", member_name, anchors[2], recovery=recovery)
                        elif mismatches:
                            evidence.discard("mismatches", member_name, anchors[2], recovery=recovery)
                        elif entropy:
                            evidence.discard("low_entropy", member_name, anchors[2])
                        elif multimap:
                            # Realignment is a later filter. It must not allow a
                            # worse HI to win the original multimapper decision.
                            exonic = bool(left_exons or right_exons or mate_exons)
                            scored_hit.assignments[key] = anchors, spans, exonic, explains_split()
                            if extracted_split:
                                evidence.readthrough_splits.add(member_name)
                        elif explains_split():
                            evidence.discard("mismappers", read.query_name, anchors[2])
                            if (chimeric or extracted_split) and not (tandem or multi_alignment):
                                evidence.retain_late_realign_split(read.query_name, anchors, spans)
                                if original_split_reads is not None and left.chrom != right.chrom:
                                    # Arriba records the active split before its late sequence realignment,
                                    # including for candidates whose arms are on different contigs.
                                    geometry = _positional_duplicate_key(mate_segment or primary, supplementary)
                                    original_split_reads[key].append((read.query_name, geometry))
                            if extracted_split and not multi_alignment:
                                if evidence.strand_votes is None:
                                    evidence.strand_votes = {}
                                evidence.strand_votes[anchors[2], read.query_name] = _split_strand(
                                    original_left, original_right, primary, mate_segment, bins, by_gene,
                                )
                        else:
                            evidence.add(read.query_name, *anchors, spans=spans)
                            if extracted_split:
                                evidence.readthrough_splits.add(read.query_name)
                            if "intronic" not in disabled and not evidence.exonic_support:
                                evidence.exonic_support = (
                                    _overlaps_exon(original_left, by_gene[gene_a]) or
                                    _overlaps_exon(original_right, by_gene[gene_b]) or
                                    _overlaps_exon(mate_segment, (*by_gene[gene_a], *by_gene[gene_b]))
                                )
            if discordant_pair:
                # A synthetic ITD is a separate alignment, even when the
                # original primary pair also enters the discordant list.
                primary = physical_primary
            if spliced_multihits is not None and multi_alignment and discordant_pair and not chimeric and not tandem:
                hits = spliced_multihits[read.query_name]
                hit = _mate_key(read)[1], False
                hits[hit] = hits.get(hit, 0) | (1 if read.is_read1 else 2)
            if chimeric_gene_reads is not None and discordant_pair and _mate_key(read)[:2] not in split_hits:
                # The expression census precedes duplicate and multimapper filters.
                end = primary.edge(first=False)
                hit = _mate_key(read)[:2]
                assigned = (original_split_genes(primary) or
                            library_genes.annotation(primary.chrom, primary.start, primary.end - 1) or
                            _interval_genes(primary, end, bins, library_genes))
                for gene in assigned:
                    chimeric_gene_reads[gene].add((hit, False, int(read.is_read2)))
            if not discordant_pair or _mate_key(read)[:2] in split_hits or _hard_clipped(primary):
                # MATE1 and SPLIT_READ already belong to the three-segment hit.
                continue
            if not multimap and selected_mate_hits is not None and read.has_tag("HI") and read.get_tag("HI") != 1:
                selected_mate_hits[read.query_name] = read.get_tag("HI")
            if duplication_census is not None and hit_groups is None:
                duplication_census.observe_pair(_mate_key(read)[:2], read.is_read1,
                                                primary.unclipped_start(), marked_duplicate)
            if multimap or hit_groups is not None:
                end = primary.edge(first=False)
                if mate_strands is not None and (not multi_alignment or hit_groups is not None):
                    member = ("%s,%s\0" % _mate_key(read)[:2]) if multimap else read.query_name
                    _remember_mate_strand(mate_strands, read, end, primary, bins, by_gene, name=member)
                genes = original_split_genes(primary) or _interval_genes(primary, end, bins, library_genes)
                reason = None
                if marked_duplicate:
                    reason = "duplicates"
                elif interesting_contigs and not contig_matches(end.chrom, interesting_contigs):
                    reason = "uninteresting_contigs"
                elif "long_gap" not in disabled and primary.short_anchor_gap >= 700_000:
                    reason = "long_gap"
                elif "mismatches" not in disabled and primary.chrom not in viral and _mismatch_filter(
                    fasta, primary, read_sequence, end, genome_size=genome_size, pvalue_cutoff=mismatch_pvalue,
                    multimap=multi_alignment and read.next_reference_name not in viral,
                ):
                    reason = "mismatches"
                elif filter_entropy and _low_entropy(read_sequence, (primary,), reverse=primary.reverse):
                    reason = "low_entropy"
                _collate_multimapping_pair(multi_pairs, _mate_key(read)[:2], read.is_read1, primary,
                                            read_sequence, genes, reason, multimapped, fasta, is_spliced,
                                            by_gene=by_gene, disabled=disabled, duplicate_templates=duplicate_templates,
                                            unique_pairs=None if multimap else hit_groups.unique_pairs,
                                            gene_index=library_genes,
                                            pair_order=("forward" if proper is not None else
                                                        "last" if read.is_proper_pair else "arrival"))
                continue
            if not marked_duplicate:
                # Use both primary mate records to retain their full CIGARs.
                end = primary.edge(first=False)
                if clipped_ends is not None and _discordant_breakpoint_clipping(primary) >= 3:
                    clipped_ends[read.query_name].append((end.chrom, end.position))
                if (mate_strands is not None and not chimeric and not multi_alignment
                        and end.chrom == read.next_reference_name and primary.reverse != read.mate_is_reverse):
                    # A mismatch may exclude this mate from support while its
                    # alignment still supplies the original seed's exon annotation.
                    _remember_mate_strand(mate_strands, read, end, primary, bins, by_gene)
                genes = None
                end_uninteresting = interesting_contigs and not contig_matches(end.chrom, interesting_contigs)
                if (interesting_contigs and not chimeric and not multi_alignment
                        and (end_uninteresting or not contig_matches(read.next_reference_name, interesting_contigs))):
                    genes = _aligned_gene_annotation(primary, bins, by_gene) or _interval_genes(primary, end, bins, library_genes)
                    mate_alignment = read.next_reference_name, read.next_reference_start
                    key = read.query_name, read.is_read1
                    uninteresting_filtered_mates[key].extend((end, gene, primary.start, mate_alignment) for gene in genes)
                    if positional_duplicates:
                        excluded_mate_starts[key] = primary.unclipped_start()
                    if mate_strands is not None and key not in mate_strands:
                        _remember_mate_strand(mate_strands, read, end, primary, bins, by_gene)
                if end_uninteresting:
                    continue
                low_entropy = filter_entropy and _low_entropy(read_sequence, (primary,), reverse=primary.reverse)
                long_gap = "long_gap" not in disabled and primary.short_anchor_gap >= 700_000
                mismatch = (not long_gap and "mismatches" not in disabled and primary.chrom not in viral
                            and _mismatch_filter(
                                fasta, primary, read_sequence, end, genome_size=genome_size,
                                pvalue_cutoff=mismatch_pvalue, multimap=multi_alignment
                                and read.next_reference_name not in viral))
                if long_gap or low_entropy and not mismatch:
                    if (low_entropy and not long_gap and not chimeric and not multi_alignment
                            and (read.query_name, read.is_read1) not in uninteresting_filtered_mates):
                        if genes is None:
                            genes = _aligned_gene_annotation(primary, bins, by_gene) or _interval_genes(primary, end, bins, library_genes)
                        mate_alignment = read.next_reference_name, read.next_reference_start
                        if mate_strands is not None and (read.query_name, read.is_read1) not in mate_strands:
                            _remember_mate_strand(mate_strands, read, end, primary, bins, by_gene)
                        entropy_filtered_mates[read.query_name, read.is_read1].extend(
                            (end, gene, primary.start, mate_alignment) for gene in genes
                        )
                    continue
                if mismatch:
                    if ((in_vitro_mismatches is not None or selection_mismatches is not None)
                            and not chimeric and end.chrom == read.next_reference_name):
                        mismatch_genes = original_split_genes(primary)
                        for gene in mismatch_genes:
                            mismatch_filtered_ends[read.query_name, read.is_read1].append((end, gene, primary))
                        if gene_selection_mates is not None:
                            gene_selection_arms[read.query_name, read.is_read1] = (end, primary, mismatch_genes, True)
                    continue
                if genes is None:
                    exonic_genes = original_split_genes(primary)
                    genes = sorted(exonic_genes) if exonic_genes else _interval_genes(primary, end, bins, library_genes)
                key = read.query_name, read.is_read1
                discordant[key].extend((end, gene, primary, read_sequence) for gene in genes)
                if (mate_strands is not None and not multi_alignment
                        and (end.chrom != read.next_reference_name or read.is_reverse == read.mate_is_reverse)):
                    _remember_mate_strand(mate_strands, read, end, primary, bins, by_gene)
                if gene_selection_mates is not None and not chimeric and end.chrom == read.next_reference_name:
                    gene_selection_arms[key] = end, primary, genes, False
                if (in_vitro_mates is not None and end.chrom == read.next_reference_name
                        and not chimeric and any(operation == "N" for _, operation in primary.operations)):
                    # The pre-realignment rejected table can retain alternative exon
                    # assignments without adding support to the active fusion calls.
                    raw_genes = _aligned_gene_annotation(primary, bins, by_gene, raw_discordant_splice=True)
                    extra_rt_ends[key].extend((end, gene, primary, read_sequence) for gene in sorted(raw_genes.difference(genes)))
        if hit_groups is not None:
            hit_groups.stage(multimapped, candidates, fasta.references)
            if duplication_census is not None:
                for _, _, hit in hit_groups.pairs():
                    duplication_census.record(hit.pair[0][3] == "duplicates")
        elif multimapped:
            gap = (_fragment_gap_limit(fragment_observations, by_gene, mate_distance, _exon_boundary_lookup(by_gene))
                   if fragment_observations else mate_distance)
            _resolve_multimappers(multimapped, candidates, discordant, rejected_chimeric_pairs, by_gene,
                                  fasta.references, gap, clipped_ends, selected_mate_hits)
        for (left, right, _, _), evidence in candidates.items():
            evidence.subsample_splits()
            for spans in (evidence.seed_spans or {}).values():
                evidence.extend_anchors(left, right, tuple(
                    point.position - span if point.direction == "downstream" else point.position + span
                    for point, span in zip((left, right), spans, strict=True)))
        split_orientations = (set() if duplicate_mate_rows is None else {
            (gene_a, gene_b, *_breakpoint_orientation(first, second))
            for (first, second, gene_a, gene_b), evidence in candidates.items()
            if evidence.split_reads or selection_mismatches is not None and evidence.realigned_splits
        })
        rt_expression = None
        if in_vitro_mates is not None and chimeric_gene_reads:
            counts = {gene: len(names) for gene, names in chimeric_gene_reads.items()}
            rt_expression = counts, expression_cutoff(counts)
        if mismatch_filtered_ends:
            _record_mate_mismatches(mismatch_filtered_ends, discordant, rt_expression, duplicate_owners,
                                    in_vitro_mismatches, split_orientations, selection_mismatches, lexical_owners)
        fragments = _discordant_fragments(discordant, by_gene, disabled, viral_filters,
                                          duplicate_owners if positional_duplicates else None, realigner,
                                          mate_exonic_evidence=mate_exonic_evidence,
                                          duplicate_mate_rows=duplicate_mate_rows, split_orientations=split_orientations,
                                          readthrough_names=readthrough_names,
                                          rejected=rejected_chimeric_pairs, in_vitro_mates=in_vitro_mates,
                                          rt_expression=rt_expression, extra_rt_ends=extra_rt_ends,
                                          late_queries=late_queries, selected_mate_hits=selected_mate_hits,
                                          mate_anchors=mate_anchors,
                                          selection_seed_geometry=selection_seed_geometry, lexical_owners=lexical_owners)
        filtered_seeds = {}
        duplicate_seed_members = {}
        if gene_selection_mates is not None:
            # Resolve the original split seeds after observing both the split and
            # discordant duplicate owners. The shadow seeds never enter candidates.
            for key, observations in gene_selection_splits.items():
                first, second, *genes = key
                if any(lexical_owners.get(geometry, name) == name for name, (_, geometry) in observations.items()):
                    split_orientations.add((*genes, *_breakpoint_orientation(first, second)))
            _collect_reannotated_selection_mates(gene_selection_arms, bins, by_gene, disabled, split_orientations,
                                                lexical_owners, gene_selection_mates, filtered_seeds,
                                                duplicate_seed_members=duplicate_seed_members,
                                                minimum_mate_rows=minimum_mate_rows, mate_strands=mate_strands,
                                                mate_seed_exons=mate_seed_exons)
        excluded_duplicates = _excluded_positional_duplicates(excluded_mate_starts)
        _retain_filtered_mate_rejections(uninteresting_filtered_mates, {}, candidates, fragments,
                                         rejected_chimeric_pairs, viral_filters, disabled, "uninteresting_contigs",
                                         duplicates=excluded_duplicates, mate_strands=mate_strands,
                                         mate_seed_exons=mate_seed_exons)
        _retain_filtered_mate_rejections(entropy_filtered_mates, discordant, candidates, fragments,
                                         rejected_chimeric_pairs, viral_filters, disabled, "low_entropy",
                                         mate_strands=mate_strands, mate_seed_exons=mate_seed_exons)
        for key, reason in filtered_seeds.items():
            if key not in candidates and key not in rejected_chimeric_pairs:
                rejected_chimeric_pairs[key].discarded_reads[reason] = 1
                if reason == "duplicates" and key in duplicate_seed_members:
                    rejected_chimeric_pairs[key].mark_duplicate(2, duplicate_seed_members[key])
                rejected_chimeric_pairs[key].filtered_mate_pair = True
    if strandedness == "auto":
        strandedness = detect_strandedness(library_votes)
    assign_strands(strandedness, strand_overrides, mate_strands or {})
    return candidates, fragments, mapped, expression, rejected_chimeric_pairs


def _remember_mate_strand(observations, read, end, segment, bins, by_gene, *, name=None):
    key = name if name is not None else read.query_name, read.is_read1
    reading = (end, segment.reverse, _alignment_strand(segment, bins, by_gene),
               bool(_aligned_gene_annotation(segment, bins, by_gene)))
    if observations.setdefault(key, reading) != reading:
        observations[key] = None


def _collect_reannotated_selection_mates(arms, bins, by_gene, disabled, split_orientations, lexical_owners, groups,
                                        filtered_seeds, *, minimum_mate_rows=None, mate_strands=None,
                                        mate_seed_exons=None, duplicate_seed_members=None):
    """Keep original gene assignments for the separate pre-blacklist rejection path."""
    @lru_cache(maxsize=8192)
    def original_genes(segment):
        return _aligned_gene_annotation(segment, bins, by_gene, original_breakends=True)

    for (name, first_arm), entry in arms.items():
        if not first_arm or (name, False) not in arms:
            continue
        first, first_segment, first_native, first_mismatch = entry
        second, second_segment, second_native, second_mismatch = arms[name, False]
        if first.chrom != second.chrom:
            continue
        if second < first:
            first, second = second, first
            first_segment, second_segment = second_segment, first_segment
            first_native, second_native = second_native, first_native
        first_exons = original_genes(first_segment)
        second_exons = original_genes(second_segment)
        first_genes = first_exons or first_native
        second_genes = second_exons or second_native
        if not first_genes or not second_genes:
            continue
        geometry = _positional_duplicate_key(first_segment, second_segment)
        if lexical_owners.get(geometry, name) != name:
            reason = "duplicates"
        elif _pair_geometry_filter(first, second, first_segment, second_segment,
                                   first_genes, second_genes, by_gene, disabled):
            continue
        else:
            reason = "mismatches" if first_mismatch or second_mismatch else "."
        facing_mates = (mate_seed_exons is not None and first.direction != second.direction
                        and mate_strands.get((name, True)) is not None
                        and mate_strands.get((name, False)) is not None)
        for a in first_genes:
            for b in second_genes:
                if a != b:
                    changed = a not in first_native or b not in second_native
                    groups[a, b].append((first, second, name, reason, changed))
                    if facing_mates:
                        key = first, second, a, b
                        exonic = int(bool(first_exons)) | (int(bool(second_exons)) << 1)
                        mate_seed_exons[key] = mate_seed_exons.get(key, 0) | exonic
    for genes in list(groups):
        rows = groups[genes]
        # find_fusions creates the exact seed even if every fragment there was
        # filtered. Only an active seed is allowed to collect nearby mates.
        seed_status = {}
        for first, second, name, reason, _ in rows:
            key = first, second, *genes
            if key not in seed_status or seed_status[key] == "duplicates" or reason == ".":
                seed_status[key] = reason
                if reason == "duplicates" and duplicate_seed_members is not None:
                    duplicate_seed_members[key] = name
        filtered_seeds.update((key, reason) for key, reason in seed_status.items() if reason != ".")
        changed_orientations = {_breakpoint_orientation(first, second)
                                for first, second, _, reason, changed in rows if changed and reason == "."}
        retained = [row for row in rows if (
            row[0].direction == row[1].direction
            or _breakpoint_orientation(*row[:2]) in changed_orientations
            or (*genes, *_breakpoint_orientation(*row[:2])) in split_orientations
        )]
        if minimum_mate_rows is not None:
            retained_orientations = {_breakpoint_orientation(*row[:2]) for row in retained}
            # A low-support exact mate seed also has an original read list
            # when its orientation never competes in select_best.
            dropped_duplicates = {_breakpoint_orientation(*row[:2]) for row in rows if row[3] == "duplicates"
                                  and _breakpoint_orientation(*row[:2]) not in retained_orientations}
            if dropped_duplicates:
                minimum_mate_rows[genes] = [row for row in rows if _breakpoint_orientation(*row[:2]) in dropped_duplicates]
        if retained:
            groups[genes] = retained
        else:
            del groups[genes]


def _retained_reannotated_mates(reads, threshold=_ARRIBA_SUBSAMPLING_THRESHOLD, *, hit_numbers=None):
    if len(reads) <= threshold:
        return reads.items()
    # Uniquely mapped reads use the original ordered map key QNAME,1.
    retained = []
    active = 0
    for name in sorted(reads, key=lambda name: physical_label(name, (hit_numbers or {}).get(name, 1))):
        reason = reads[name]
        if reason != "." and len(retained) >= threshold:
            continue
        if active >= threshold:
            break
        retained.append((name, reason))
        active += reason == "."
    return retained


def _reannotated_selection_evidence(indexed, first, second, genes, distance, by_gene, *, exact=False):
    reads = {name: reason for name, reason, _ in _matching_discordant_mates(
        indexed, first, second, genes, distance, by_gene=by_gene, exact=exact,
    )}
    retained = _retained_reannotated_mates(reads)
    filtered = [(name, reason) for name, reason in retained if reason != "."]
    return Evidence(discordant_mates={name for name, reason in retained if reason == "."},
                    discarded_reads=Counter(reason for _, reason in filtered),
                    filtered_fragments={(2, name) for name, _ in filtered} or None,
                    duplicate_members={(2, name) for name, reason in filtered if reason == "duplicates"} or None,
                    exonic_support=True,
                    filtered_mate_strand_members=frozenset(name for name, reason in filtered if reason != "hairpin"))


def _excluded_positional_duplicates(starts):
    owners = {}
    duplicates = set()
    for (name, read1), endpoint in sorted(starts.items()):
        mate = starts.get((name, False)) if read1 else None
        if mate is not None:
            geometry = tuple(sorted((endpoint, mate)))
            if owners.setdefault(geometry, name) != name:
                duplicates.add(name)
    return duplicates


def _retain_filtered_mate_rejections(filtered, discordant, candidates, fragments, rejected, viral_filters, disabled,
                                     reason, *, duplicates=(), mate_strands=None, mate_seed_exons=None):
    """Report filtered mate seeds without adding active evidence."""
    reports = {}
    for (name, read1), ends in filtered.items():
        counterpart = name, not read1
        mates = [(point, gene, segment.start) for point, gene, segment, _ in discordant.get(counterpart, ())]
        if read1:
            mates.extend((point, gene, start) for point, gene, start, _ in filtered.get(counterpart, ()))
        for point, gene, _, mate_alignment in ends:
            for partner, partner_gene, start in mates:
                if (partner.chrom, start) != mate_alignment:
                    continue
                if (reason == "low_entropy"
                        and contig_filter_reason(point.chrom, partner.chrom, viral_filters, disabled) is not None):
                    continue
                if point < partner:
                    key = point, partner, gene, partner_gene
                else:
                    key = partner, point, partner_gene, gene
                first, second, gene_a, gene_b = key
                if key not in candidates and key not in rejected and not any(
                    not mismapper and (a, b) == (first, second)
                    for a, b, _, mismapper, _ in fragments.get((gene_a, gene_b), ())
                ):
                    # Arriba copies exon flags at seed creation, even for
                    # filtered pairs that never enter mate recruitment.
                    if mate_strands and mate_seed_exons is not None:
                        left = mate_strands.get((name, read1 if point < partner else not read1))
                        right = mate_strands.get((name, not read1 if point < partner else read1))
                        if left and right and (left[0], right[0]) == (first, second):
                            mask = int(left[3]) | (int(right[3]) << 1)
                            mate_seed_exons[key] = mate_seed_exons.get(key, 0) | mask
                    if name not in duplicates:
                        reports[key] = reason, name
                    else:
                        reports.setdefault(key, ("duplicates", name))
    for key, (filter_reason, name) in reports.items():
        evidence = rejected[key]
        evidence.discarded_reads[filter_reason] = 1
        if filter_reason == "duplicates":
            evidence.mark_duplicate(2, name)
        evidence.excluded_mate_contigs = reason == "uninteresting_contigs"
        evidence.filtered_mate_pair = True


def _record_filtered_chimeric_pair(primary, mate, bins, by_gene, disabled, rejected_chimeric_pairs):
    """Record pair-level filters when a clipped SA primary has no supplementary record."""
    if primary.chrom != mate.chrom or primary.reverse == mate.reverse:
        return
    first, second = (mate, primary) if primary.reverse else (primary, mate)
    left, right = first.edge(first=False), second.edge(first=False)
    index = by_gene.gene_index if isinstance(by_gene, _Annotation) else _ReadthroughBoundaries(bins)
    left_genes = _aligned_gene_annotation(first, bins, by_gene) or set(_interval_genes(first, left, bins, index))
    right_genes = _aligned_gene_annotation(second, bins, by_gene) or set(_interval_genes(second, right, bins, index))
    for gene_a in sorted(left_genes):
        for gene_b in sorted(right_genes):
            shared_intergenic = gene_a == gene_b and gene_a[0].startswith("intergenic:")
            if ("read_through" not in disabled and left.position < right.position
                    and (shared_intergenic or _proximal_read_through(left, right, gene_a, gene_b, by_gene))):
                reason = "read_through"
            elif ("small_insert_size" not in disabled
                  and min(abs(first.start - second.start), abs(first.end - second.end)) <= 5):
                reason = "small_insert_size"
            elif ("same_gene" not in disabled and first.start < second.end
                  and (shared_intergenic or any(by_gene[g] for g in left_genes & right_genes))):
                reason = "same_gene"
            else:
                continue
            key = (left, right, gene_a, gene_b) if left <= right else (right, left, gene_b, gene_a)
            rejected_chimeric_pairs[key].discarded_reads[reason] += 1


def _discordant_fragments(discordant, by_gene, disabled, viral_filters, duplicate_owners, realigner, *,
                          late_queries=None, selected_mate_hits=None, mate_anchors=None,
                          mate_exonic_evidence=None, duplicate_mate_rows=None, split_orientations=(),
                          readthrough_names=None, rejected=None, in_vitro_mates=None, rt_expression=None,
                          extra_rt_ends=None, selection_seed_geometry=None, lexical_owners=None):
    fragments = defaultdict(list)
    extra_rt_ends = extra_rt_ends or {}
    for (name, first), ends in discordant.items():
        if not first:
            continue
        mate_ends = discordant.get((name, False), ())
        extra_left = extra_rt_ends.get((name, True), ())
        extra_right = extra_rt_ends.get((name, False), ())
        first_arms = (*ends, *extra_left) if extra_left else ends
        second_arms = (*mate_ends, *extra_right) if extra_right else mate_ends
        pair_reason = None
        if ends and mate_ends:
            if mate_anchors is not None:
                mate_anchors[name] = tuple(
                    segment.end - 1 if segment.reverse else segment.start
                    for _, _, segment, _ in sorted((ends[0], mate_ends[0]), key=lambda x: x[0])
                )
            pair_reason = _pair_geometry_filter(
                ends[0][0], mate_ends[0][0], ends[0][2], mate_ends[0][2],
                {arm[1] for arm in ends}, {arm[1] for arm in mate_ends}, by_gene, disabled,
            )
        for first_arm in first_arms:
            a, gene_a, first_mate, seq_a = first_arm
            for second_arm in second_arms:
                b, gene_b, second_mate, seq_b = second_arm
                rt_only = first_arm in extra_left or second_arm in extra_right
                duplicate = (not rt_only and duplicate_owners is not None
                             and _duplicate(duplicate_owners, first_mate, second_mate, name,
                                            lexical_owners=lexical_owners))
                # Reverse-transcription artifacts can join genes on different chromosomes.
                rt_candidate = (rt_expression is not None and gene_a != gene_b
                                and (by_gene[gene_a] or by_gene[gene_b])
                                and rt_expression[0].get(gene_a, 0) + rt_expression[0].get(gene_b, 0) > rt_expression[1])
                if rt_only and not rt_candidate:
                    continue
                if duplicate:
                    report_mate_duplicates = a.chrom != b.chrom and "min_support" not in disabled
                    if duplicate_mate_rows is not None and (split_orientations or report_mate_duplicates):
                        if b < a:
                            first_point, second_point, first_gene, second_gene = b, a, gene_b, gene_a
                        else:
                            first_point, second_point, first_gene, second_gene = a, b, gene_a, gene_b
                        orientation = _breakpoint_orientation(first_point, second_point)
                        if report_mate_duplicates or (first_gene, second_gene, *orientation) in split_orientations:
                            duplicate_mate_rows[first_gene, second_gene].append(
                                (first_point, second_point, name, False, False)
                            )
                    if not rt_candidate:
                        continue
                if contig_filter_reason(a.chrom, b.chrom, viral_filters, disabled) is not None:
                    continue
                if b < a:
                    a_point, b_point, a_gene, b_gene = b, a, gene_b, gene_a
                else:
                    a_point, b_point, a_gene, b_gene = a, b, gene_a, gene_b
                if pair_reason:
                    if (not rt_only and rejected is not None and readthrough_names is not None and name in readthrough_names
                            and pair_reason == "read_through" and not duplicate
                            and any(gene[0].startswith("intergenic:") for gene in (a_gene, b_gene))):
                        rejected[a_point, b_point, a_gene, b_gene].discarded_reads["read_through"] += 1
                    continue
                if rt_candidate:
                    geometry = _positional_duplicate_key(first_mate, second_mate)
                    current = (duplicate_owners.get(geometry, name) if duplicate_owners is not None else name)
                    a_clip = _discordant_breakpoint_clipping(first_mate)
                    b_clip = _discordant_breakpoint_clipping(second_mate)
                    clips = (b_clip, a_clip) if b < a else (a_clip, b_clip)
                    exonic_arms = (_overlaps_exon(first_mate, by_gene[gene_a]),
                                   _overlaps_exon(second_mate, by_gene[gene_b]))
                    if b < a:
                        exonic_arms = exonic_arms[::-1]
                    exonic = int(exonic_arms[0]) | (int(exonic_arms[1]) << 1)
                    ordered_arms = (second_arms, first_arms) if b < a else (first_arms, second_arms)
                    # The original evaluates proximity once for the physical fragment,
                    # using all assigned genes before it expands the gene-pair keys.
                    proximal = "read_through" not in disabled and any(
                        _proximal_read_through(a_point, b_point, alt_a, alt_b, by_gene)
                        for left, alt_a, _, _ in ordered_arms[0] if left == a_point
                        for right, alt_b, _, _ in ordered_arms[1] if right == b_point
                    )
                    in_vitro_mates[a_gene, b_gene].append((a_point, b_point, name, geometry, current, clips, proximal, exonic))
                if duplicate or rt_only:
                    continue
                if late_queries is not None:
                    late_queries.mate(
                        name, (selected_mate_hits or {}).get(name, 1),
                        (seq_a, first_mate, tuple(arm[1] for arm in mate_ends), b.chrom),
                        (seq_b, second_mate, tuple(arm[1] for arm in ends), a.chrom),
                    )
                mismapper = late_queries is None and realigner is not None and (
                    any(realigner.matches_mate(seq_a, first_mate, target, b.chrom) for _, target, _, _ in mate_ends)
                    or any(realigner.matches_mate(seq_b, second_mate, target, a.chrom) for _, target, _, _ in ends)
                )
                if mismapper and selection_seed_geometry is not None and a.chrom == b.chrom:
                    selection_seed_geometry[a_point, b_point, name] = _positional_duplicate_key(first_mate, second_mate)
                collect_exonic = mate_exonic_evidence is not None and a.chrom == b.chrom and (
                    gene_a == gene_b or _breakpoint_in_partner_gene(a, b, gene_a, gene_b, by_gene)
                )
                exonic1 = exonic2 = False
                if not mismapper and (collect_exonic or "intronic" not in disabled):
                    exonic1 = _overlaps_exon(first_mate, by_gene[gene_a])
                    if collect_exonic or not exonic1:
                        exonic2 = _overlaps_exon(second_mate, by_gene[gene_b])
                    if collect_exonic and (exonic1 or exonic2):
                        if b < a:
                            exonic1, exonic2 = exonic2, exonic1
                        # Arriba accumulates the two alignment annotations separately at each exact event.
                        flags = exonic1 | (exonic2 << 1)
                        key = a_point, b_point, a_gene, b_gene
                        mate_exonic_evidence[key] = mate_exonic_evidence.get(key, 0) | flags
                exonic = "intronic" not in disabled and (exonic1 or exonic2)
                fragments[a_gene, b_gene].append((a_point, b_point, name, mismapper, exonic))
    return fragments


def _discordant_breakpoint_clipping(segment):
    if not segment.operations:
        return 0
    length, operation = segment.operations[0 if segment.reverse else -1]
    return length if operation in "SH" else 0


def _record_mate_mismatches(filtered, discordant, expression, duplicate_owners, mismatches,
                            split_orientations, selection_mismatches, lexical_owners):
    counts, threshold = expression if expression is not None else ({}, float("inf"))
    for (name, read1), ends in filtered.items():
        counterpart = name, not read1
        mates = [(point, gene, segment) for point, gene, segment, _ in discordant.get(counterpart, ())]
        if read1:
            mates.extend(filtered.get(counterpart, ()))
        for left, gene_a, left_segment in ends:
            for right, gene_b, right_segment in mates:
                if gene_a == gene_b or left.chrom != right.chrom:
                    continue
                first, second, a, b = (right, left, gene_b, gene_a) if right < left else (left, right, gene_a, gene_b)
                if lexical_owners is not None:
                    geometry = _positional_duplicate_key(left_segment, right_segment)
                    lexical_owners[geometry] = min(lexical_owners.get(geometry, name), name)
                if selection_mismatches is not None and (a, b, *_breakpoint_orientation(first, second)) in split_orientations:
                    selection_mismatches[a, b].append((first, second, name, False, True))
                if counts.get(gene_a, 0) + counts.get(gene_b, 0) > threshold:
                    geometry = _positional_duplicate_key(left_segment, right_segment)
                    mismatches[a, b].append((first, second, name, geometry, duplicate_owners.get(geometry, name)))


def _in_vitro_mate_rejections(raw_mates, candidates, rejected, by_gene, counts, distance, minimum, mismatches,
                              *, mate_ballots=None, surviving=None, flanks=None, dummy_reads=None,
                              provisional_min_support=(), hit_numbers=None):
    """Classify exact mate seeds with an exonic arm before sequence realignment."""
    points = defaultdict(set)
    if flanks is not None:
        for groups in (raw_mates, mismatches):
            for genes, rows in groups.items():
                for row in rows:
                    for point, gene in zip(row[:2], genes, strict=True):
                        if gene[0].startswith("intergenic:"):
                            points[point.chrom].add(point.position)
        if points:
            for first, second, a, b in candidates:
                for point, gene in ((first, a), (second, b)):
                    if point.chrom in points and gene[0].startswith("intergenic:"):
                        points[point.chrom].add(point.position)
    intergenic = _cluster_intergenic_positions(points, flanks or {})

    def family(first, second, genes):
        return tuple(_region_key(point, gene, intergenic)
                     for point, gene in zip((first, second), genes, strict=True))

    owners = {}
    reports = {}
    for rows in raw_mates.values():
        for _, _, name, geometry, owner, _, _, _ in rows:
            owners[geometry] = min(owners.get(geometry, name), name, owner)
    for rows in mismatches.values():
        for _, _, name, geometry, owner in rows:
            owners[geometry] = min(owners.get(geometry, name), name, owner)
    # Duplicate ownership is assigned before the mismatch filter, including fragments
    # that will subsequently fail its sequence check.
    raw_mismatches = defaultdict(list)
    for genes, rows in mismatches.items():
        for first, second, name, geometry, _ in rows:
            raw_mismatches[family(first, second, genes)].append((first, second, name, name != owners[geometry], True))
    mismatch_index = _index_discordant_mates(raw_mismatches)

    grouped = defaultdict(list)
    for genes, rows in raw_mates.items():
        for row in rows:
            grouped[family(*row[:2], genes)].append((genes, row))
    for recruitment_genes, rows in grouped.items():
        clip_at = {}
        exonic_by_seed = defaultdict(int)
        mates = []
        seeds = set()
        provisional_pairs = {genes for genes, _ in rows}
        for genes, (first, second, name, geometry, _, clips, proximal, exonic) in rows:
            duplicate = name != owners[geometry]
            mates.append((first, second, name, duplicate, proximal))
            clip_at[name] = first, second, clips
            exonic_by_seed[first, second] |= exonic
            if not duplicate and not proximal:
                seeds.add((first, second, *genes))
        indexed = _index_discordant_mates({recruitment_genes: mates})
        representative = rows[0][0]
        # Arriba treats genes missing from the chimeric expression tally as zero.
        expression = sum(counts.get(gene, 0) for gene in representative)
        if dummy_reads is not None and len(provisional_pairs) > 1:
            for i, gene in enumerate(representative):
                if gene[0].startswith("intergenic:"):
                    members = set().union(*(dummy_reads.get(pair[i], ()) for pair in provisional_pairs))
                    expression += len(members) - counts.get(gene, 0)
        for first, second, a, b in sorted(seeds):
            genes = a, b
            key = first, second, *genes
            candidate = candidates.get(key)
            exonic = exonic_by_seed[first, second]
            # One exonic and one intronic or intergenic breakend give 1.5
            # potential RT breakpoints in Arriba, enough for this early rule.
            if not exonic or _breakpoint_in_partner_gene(first, second, *genes, by_gene):
                continue
            provisional = key in provisional_min_support and len(provisional_pairs) > 1
            skip_report = (key in rejected and not provisional or candidate is not None
                           and (candidate.split_reads or candidate.discordant_mates or candidate.discarded_reads))
            ballot_available = first.chrom != second.chrom or first.direction != second.direction
            track_ballot = (mate_ballots is not None and ballot_available
                            and (candidate is None or not candidate.split_reads))
            compare_early_filter = (candidate is not None and key not in rejected and ballot_available
                                    and not (candidate.split_reads or candidate.discarded_reads))
            if skip_report and not (track_ballot or compare_early_filter):
                continue
            supported, duplicates, proximal_names = set(), set(), set()
            for name, duplicate, proximal in _matching_discordant_mates(
                indexed, first, second, genes, distance, by_gene=by_gene, lookup_genes=recruitment_genes,
            ):
                (duplicates if duplicate else proximal_names if proximal else supported).add(name)
            if len(supported) < minimum:
                continue
            duplicates.difference_update(supported)
            proximal_names.difference_update(supported, duplicates)
            mismatch_names = set()
            for name, duplicate, _ in _matching_discordant_mates(
                mismatch_index, first, second, genes, distance, by_gene=by_gene, lookup_genes=recruitment_genes,
            ):
                if name not in supported and name not in proximal_names:
                    (duplicates if duplicate else mismatch_names).add(name)
            mismatch_names.difference_update(duplicates)
            dispositions = dict.fromkeys(duplicates, "duplicates")
            dispositions.update(dict.fromkeys(mismatch_names, "mismatches"))
            dispositions.update(dict.fromkeys(proximal_names, "read_through"))
            dispositions.update(dict.fromkeys(supported, "."))
            retained = _retained_reannotated_mates(dispositions, hit_numbers=hit_numbers)
            if track_ballot and (duplicates or mismatch_names or proximal_names):
                mate_ballots[key] = (frozenset(name for name, reason in retained if reason == "."),
                                     {name: reason for name, reason in retained if reason != "."})
            if skip_report and not compare_early_filter:
                continue
            # Arriba visits names in map order. Filtered mates only occupy slots in
            # the first -U entries, while active mates fill the separate support cap.
            members = {name for name, _ in retained}
            duplicates.intersection_update(members)
            mismatch_names.intersection_update(members)
            proximal_names.intersection_update(members)
            supported.intersection_update(members)
            left = sum(clip_at[name][0] == first and clip_at[name][2][0] >= 3 for name in supported)
            right = sum(clip_at[name][1] == second and clip_at[name][2][1] >= 3 for name in supported)
            clipped = min(left, right)
            escapes_filter = clipped > 2 + 0.0001 * expression or (clipped > 2 and 2 * clipped > len(supported))
            destination = surviving if escapes_filter else reports
            if destination is None:
                continue
            # Strand voting uses the retained mate list, including filtered
            # reads, even when only the active names contribute to support.
            evidence = Evidence(discordant_mates=supported, exonic_support=True, strand_exonic=exonic,
                                filtered_mate_strand_members=frozenset(duplicates | mismatch_names | proximal_names))
            if duplicates:
                evidence.discarded_reads["duplicates"] = len(duplicates)
                evidence.record_duplicate_mates(duplicates)
            if mismatch_names:
                evidence.discarded_reads["mismatches"] = len(mismatch_names)
            if proximal_names:
                evidence.discarded_reads["read_through"] = len(proximal_names)
            for name in mismatch_names | proximal_names:
                evidence.retain_filtered_fragment(2, name)
            destination[key] = evidence
    return reports


def _short_itd(first, second, gene_a, gene_b):
    return (gene_a == gene_b and first.chrom == second.chrom
            and first.direction == "upstream" and second.direction == "downstream"
            and 0 <= second.position - first.position < 100)


def _transfer_adjacent_splits(combined, evidence, position, *, include_filtered=False):
    # Nearby junctions add to the support count. Only the
    # representative's reads build a non-ITD transcript.
    if include_filtered:
        combined.itd_lists = tuple(a + b for a, b in zip(combined.split_lists(), evidence.split_lists()))
    # A non-ITD at the length boundary may already have added a neighbor's
    # count without copying its list. Keep that vote even if HI resolution
    # later removes the one physical entry for the same alignment.
    extra = [a + b for a, b in zip(combined.extra_split_votes, evidence.extra_split_votes)]
    for name in evidence.split_reads.keys() & combined.split_reads.keys():
        extra[evidence.split_reads[name][2]] += 1
    combined.extra_split_votes = tuple(extra)
    merged_names = evidence.split_reads.keys() - combined.split_reads.keys()
    if combined.merged_split_names is None:
        combined.merged_split_names = merged_names
    else:
        combined.merged_split_names.update(merged_names)
    if combined.adjacent_split_evidence is None:
        combined.adjacent_split_evidence = []
    combined.adjacent_split_evidence.append((position, evidence))
    for name, (left, right, side) in evidence.split_reads.items():
        combined.add(name, left, right, side, spans=evidence.anchor_spans.get(name))
    if not include_filtered:
        # Ordinary neighbors add counts only. Their filtered lists, anchors
        # and exonic/strand observations retain the original breakpoint owner.
        combined.count_only_splits = (combined.count_only_splits or set()) | merged_names
        for name in merged_names:
            combined.anchor_spans.pop(name, None)
        return
    combined.exonic_support |= evidence.exonic_support
    if evidence.count_only_splits:
        combined.count_only_splits = (combined.count_only_splits or set()) | (
            merged_names & evidence.count_only_splits)
    if combined.count_only_splits:
        combined.count_only_splits.difference_update(evidence.split_reads.keys() - (evidence.count_only_splits or set()))
    combined.readthrough_splits.update(evidence.readthrough_splits)
    if evidence.overlapping_tandem_reads:
        if combined.overlapping_tandem_reads is None:
            combined.overlapping_tandem_reads = set()
        combined.overlapping_tandem_reads.update(evidence.overlapping_tandem_reads)
    if evidence.split_rejections:
        combined.split_rejections = (combined.split_rejections or []) + evidence.split_rejections
        combined.discarded_reads.update(reason for _, _, reason in evidence.split_rejections)
    if evidence.itd_recovery:
        combined.itd_recovery = (combined.itd_recovery or {}) | evidence.itd_recovery
    if evidence.realigned_splits:
        if combined.realigned_splits is None:
            combined.realigned_splits = set()
        combined.realigned_splits.update(evidence.realigned_splits)
    combined.filtered_fragments = (combined.filtered_fragments or set()) | {
        member for member in evidence.filtered_fragments or () if member[0] < 2}
    for role, name in evidence.duplicate_members or ():
        if role < 2:
            combined.mark_duplicate(role, name)
    for (side, name), hi in (evidence.selected_hits or {}).items():
        if side < 2:
            combined.select_hit(side, name, hi)
    for (side, name), alignment in (evidence.tandem_hits or {}).items():
        combined.retain_tandem(side, name, alignment)
    if evidence.readthrough_hits:
        combined.readthrough_hits = (combined.readthrough_hits or {}) | evidence.readthrough_hits


def _merge_adjacent(candidates, distance: int = 5, *, rejected=None, mate_support=None, contig_order=None):
    """Choose the neighborhood by the current seed, including across the ITD size cutoff."""
    grouped = defaultdict(list)
    for key, evidence in candidates.items():
        first, second, donor, acceptor = key
        grouped[first.chrom, second.chrom, first.direction, second.direction, donor, acceptor].append(
            (key, evidence)
        )

    def physical(evidence):
        if evidence.itd_lists is not None:
            return sum(map(len, evidence.itd_lists))
        return (len(evidence.split_reads) - len(evidence.count_only_splits or ())
                + len(evidence.split_rejections or ()))

    def priority(key, evidence):
        active = evidence.split_total()
        mates = mate_support(key) if mate_support and active else len(evidence.discordant_mates)
        return active + mates, physical(evidence)

    for group in grouped.values():
        if len(group) == 1:
            yield from group
            continue
        indexed = {(key[0].position, key[1].position): (key, ev) for key, ev in group
                   if ev.split_reads or _short_itd(*key) and ev.has_split_fragments()}
        merged = set()
        # Split keys are stored in lexical chromosome order. For translocations
        # with opposite coordinate shifts, visit ties on the assembly's first arm.
        left, right = group[0][0][:2]
        flip = (contig_order is not None and left.chrom != right.chrom
                and left.direction == right.direction
                and contig_order.get(left.chrom, len(contig_order)) > contig_order.get(right.chrom, len(contig_order)))
        ordered = sorted(indexed.items(), key=(lambda item: item[0][::-1]) if flip else None)
        for (first, second), (seed, evidence) in ordered:
            tandem = _short_itd(*seed)
            shift = -1 if seed[0].direction == seed[1].direction else 1
            neighbors = []
            for x in range(first - distance, first + distance + 1):
                ys = (range(second - distance, second + distance + 1) if tandem
                      else (second + shift * (x - first),))
                for y in ys:
                    item = indexed.get((x, y))
                    if item is None or item[0] == seed:
                        continue
                    if item[1].split_reads or tandem and physical(item[1]):
                        neighbors.append(item)
            if not neighbors:
                continue
            support = priority(seed, evidence)
            if any(priority(*item) > support for item in neighbors):
                continue
            # The reference visits earlier points in reverse coordinate
            # order and later points in forward order, copying whole lists.
            before = sum((item[0][0].position, item[0][1].position) < (first, second) for item in neighbors)
            neighbors[:before] = reversed(neighbors[:before])
            for key, adjacent in neighbors:
                merged.add(key)
                if rejected is not None:
                    rejected[key] = adjacent
                _transfer_adjacent_splits(evidence, adjacent, key[0].position, include_filtered=tandem)
        yield from ((key, evidence) for key, evidence in group if key not in merged)


def _stage_discordant_seeds(groups, candidates, mates, by_gene, mate_seed_exons, mate_anchors,
                            clipped_ends, late_queries, *, bins):
    """Create one seed for every observed coordinate pair before recruiting nearby mates."""
    for token, hi, hit in groups.pairs():
        a, b = hit.pair
        left, right = a[0].edge(first=False), b[0].edge(first=False)
        reason = a[3] or b[3]
        actual = groups.hits[token][0] if token in groups.hits else token
        label = f"{actual},{hi}"
        if clipped_ends is not None:
            for arm, point in ((a[0], left), (b[0], right)):
                if _discordant_breakpoint_clipping(arm) >= 3:
                    clipped_ends[token].append((point.chrom, point.position))
        x, y = (b, a) if (right.chrom, right.position) < (left.chrom, left.position) else (a, b)
        mate_anchors[token] = tuple(arm.end - 1 if arm.reverse else arm.start for arm in (x[0], y[0]))
        if not reason and late_queries is not None:
            late_queries.mate(actual, hi, (a[1], a[0], tuple(b[2]), right.chrom),
                              (b[1], b[0], tuple(a[2]), left.chrom))
        # Arriba marks each alignment before expanding gene assignments.
        # An exon crossed only in the interior does not annotate an endpoint.
        exonic = int(bool(_aligned_gene_annotation(x[0], bins, by_gene))) | (
            int(bool(_aligned_gene_annotation(y[0], bins, by_gene))) << 1)
        for key in hit.assignments:
            first, second, gene_a, gene_b = key
            evidence = candidates.setdefault(key, Evidence())
            evidence.extend_anchors(first, second, mate_anchors[token])
            if evidence.seed_name is None or label < evidence.seed_name:
                evidence.seed_name = label
            evidence.strand_exonic |= exonic
            if mate_seed_exons is not None:
                mate_seed_exons[key] = mate_seed_exons.get(key, 0) | exonic
            if reason:
                prior = evidence.seed_filter
                if prior is None or (reason == "duplicates", label) < (prior[1] == "duplicates", prior[0]):
                    evidence.seed_filter = label, reason
                groups.rejected_mates[gene_a, gene_b].append((first, second, token, reason, exonic))
            else:
                mates[gene_a, gene_b].append((first, second, token, False, bool(exonic)))
    groups.unique_pairs.clear()


def _freeze_strand_ballots(points, evidence, mate_strands, filtered_mates=()):
    """Freeze strand evidence at find_fusions, before merging and HI removal."""
    splits = evidence.strand_votes or {}
    evidence.seed_has_split = evidence.has_split_fragments()
    evidence.seed_active_split = bool(evidence.split_reads)
    if len(splits) != len(evidence.split_reads) + len(evidence.split_rejections or ()):
        return
    mates = ()
    if evidence.discordant_mates or filtered_mates:
        observed = _observed_mate_strands(points, evidence, mate_strands, seed_exonic=evidence.strand_exonic,
                                          filtered_members=filtered_mates)
        if observed is None:
            return
        mates = observed[0]
    # Count only explicit predictions. An observed tie differs from
    # incomplete evidence and must not fall back to post-merge members.
    evidence.seed_strand_counts = (
        sum(v is False for v in chain(splits.values(), mates)),
        sum(v is True for v in chain(splits.values(), mates)),
    )


def _assemble_fusion_seeds(groups, candidates, mates, by_gene, distance, disabled, selected_hits,
                           mate_anchors, clipped_ends, mate_strands=None):
    """Recruit physical lists, merge adjacent coordinates, then resolve all HI ties."""
    active = _index_discordant_mates(mates)
    filtered = _index_discordant_mates(groups.rejected_mates)
    seeds = {(first, second, *genes) for genes, rows in mates.items() for first, second, *_ in rows}
    for key, evidence in candidates.items():
        evidence.assembled = True
        if not evidence.split_reads and key not in seeds:
            evidence.premerge_filter = evidence.rejection_reason()
            _freeze_strand_ballots(key[:2], evidence, mate_strands)
            continue
        first, second, *genes = key
        def matching(index):
            return _matching_discordant_mates(index, first, second, tuple(genes), distance, by_gene=by_gene,
                                              exact=evidence.has_split_fragments())
        approved = {name: exonic for name, _, exonic in matching(active)}
        labels = {name: reason for name, reason, _ in matching(filtered)}
        labels.update(dict.fromkeys(approved, "."))
        filtered_mates = []
        for name, reason in _retained_reannotated_mates(labels, hit_numbers=selected_hits):
            if name in mate_anchors:
                evidence.extend_anchors(first, second, mate_anchors[name])
            if name in selected_hits:
                evidence.select_hit(2, name, selected_hits[name])
            if reason == ".":
                evidence.discordant_mates.add(name)
                evidence.exonic_support |= bool(approved[name])
            else:
                evidence.discard(reason, name, 2)
                if reason != "hairpin":
                    filtered_mates.append(name)
        _freeze_strand_ballots(key[:2], evidence, mate_strands, filtered_mates)

    merged = {}
    if "merge_adjacent" not in disabled:
        # Merging mutates the representative counts and records losing
        # candidates without dropping their physical lists from HI ranking.
        for _ in _merge_adjacent(candidates, rejected=merged, contig_order=getattr(by_gene, "contig_order", None)):
            pass
    # Freeze the three physical list sizes before HI resolution. A shared
    # read can gain a filter while a rejected fusion keeps its old vote.
    # Adding the current votes and filter labels would count it twice.
    for evidence in candidates.values():
        if evidence.itd_lists is not None:
            evidence.physical_support = (sum(map(len, evidence.itd_lists)) + len(evidence.discordant_mates)
                                         + sum(role == 2 for role, _ in evidence.filtered_fragments or ()))
            continue
        evidence.physical_support = (len(evidence.split_reads) - len(evidence.count_only_splits or ())
                                     + len(evidence.discordant_mates)
                                     + len(evidence.filtered_fragments or ()))
    if not groups.hits:
        return merged
    gene_order = getattr(by_gene, "gene_order", None) or {gene: i for i, gene in enumerate(by_gene)}
    contig_order = getattr(by_gene, "contig_order", None) or {chrom: i for i, chrom in enumerate(groups.references)}
    def rank(key, support):
        return _multimapper_rank(key, 0, support, by_gene, gene_order, contig_order)
    winners = groups.resolve(candidates, merged, rank, filter_hits="multimappers" not in disabled)
    for token, (name, hi, hit) in groups.hits.items():
        if hit.pair is None:
            continue
        restored = groups.names[token]
        selected_hits[restored] = hi
        if mate_strands is not None:
            for end in (True, False):
                if (token, end) in mate_strands:
                    mate_strands[restored, end] = mate_strands.pop((token, end))
        if token in mate_anchors:
            mate_anchors[restored] = mate_anchors[token]
        if clipped_ends is not None and token in clipped_ends:
            clipped_ends[restored].extend(clipped_ends[token])
        mate_anchors.pop(token, None)
        if clipped_ends is not None:
            clipped_ends.pop(token, None)
    for genes, rows in mates.items():
        mates[genes] = [(a, b, groups.names.get(n, n), status, exonic)
                        for a, b, n, status, exonic in rows if n not in groups.hits or n in winners]
    return merged


def _mate_only_candidates(candidates, mates, distance: int, minimum: int):
    """Cluster discordant fragments that cannot be assigned to a split-read event."""
    anchors = defaultdict(list)
    for first, second, gene_a, gene_b in candidates:
        anchors[gene_a, gene_b, first.chrom, second.chrom, first.direction, second.direction].append(
            (first.position, second.position)
        )
    for (gene_a, gene_b), fragments in mates.items():
        groups = defaultdict(list)
        for first, second, name, _, _ in fragments:
            key = gene_a, gene_b, first.chrom, second.chrom, first.direction, second.direction
            if not any(abs(first.position - a) <= distance and abs(second.position - b) <= distance
                       for a, b in anchors[key]):
                groups[key].append((first, second, name))
        for group in groups.values():
            clusters = []
            for first, second, name in sorted(group):
                match = next((evidence for a, b, evidence in reversed(clusters)
                              if abs(first.position - a.position) <= distance
                              and abs(second.position - b.position) <= distance), None)
                if match is None:
                    match = set()
                    clusters.append((first, second, match))
                match.add(name)
            for first, second, supporting in clusters:
                if len(supporting) < minimum:
                    continue
                candidate = first, second, gene_a, gene_b
                candidates.setdefault(candidate, Evidence())


def _breakpoint_in_partner_gene(first, second, gene_a, gene_b, by_gene):
    # common.hpp::breakpoint_overlaps_both_genes compares positions
    # numerically, without a same-contig gate.
    # Intergenic annotations have the same inclusive genomic overlap
    # semantics as real gene records, even though they have no transcripts.
    dummy_bounds = getattr(getattr(by_gene, "gene_index", None), "intergenic_bounds", {})
    for point, other, partner in [(first, second, gene_b), (second, first, gene_a)]:
        bounds = _gene_extent(other, by_gene[partner]) or dummy_bounds.get(partner)
        if bounds and bounds[0] <= point.position < bounds[1]:
            return True
    return False


def _mate_intragenic_spliced_distance(first, second, transcripts, exon_boundaries):
    """Measure the distance after skipping complete introns within the candidate."""
    left, right = first.position, second.position
    if left > right:
        left, right = right, left
    first_boundary = bisect_left(exon_boundaries, left)
    if first_boundary == len(exon_boundaries) or exon_boundaries[first_boundary] >= right:
        return right - left
    cursor = exon_boundaries[first_boundary]
    distance = cursor - left
    # Iterate the disjoint intervals in genomic order. A skip may land in
    # an overlapping exon, but an index boundary is never revisited.
    introns = list(dict.fromkeys(
        (start, end - 1, next_start)
        for tx in transcripts if tx.chrom == first.chrom
        for (start, end), (next_start, _) in pairwise(reversed(tx.exons) if tx.reverse else tx.exons)
        if end > cursor and next_start <= right
    ))
    index = first_boundary
    while index < len(exon_boundaries) and exon_boundaries[index] < right:
        chosen = None
        next_index = len(exon_boundaries)
        for start, end, next_start in introns:
            slot = bisect_left(exon_boundaries, max(cursor, start), index)
            if slot == len(exon_boundaries) or exon_boundaries[slot] > end or exon_boundaries[slot] >= right:
                continue
            if slot > next_index:
                continue
            lo = max(cursor, start)
            span = min(right, end) - lo
            skip = next_start - lo + 1
            ratio = span / skip if skip else float("inf" if span else "nan")
            if slot < next_index or ratio < chosen[0]:
                next_index, chosen = slot, (ratio, next_start, span + 1)
        if chosen is None:
            break
        _, cursor, consumed = chosen
        distance += consumed
        index = bisect_left(exon_boundaries, cursor, next_index + 1)
    return distance + right - cursor


def _intragenic_exonic_interval(first, second, transcripts, boundaries, fraction):
    distance = second.position - first.position
    exonic = _mate_intragenic_spliced_distance(first, second, transcripts, boundaries(first.chrom))
    # Arriba stores the configured cutoff as a float and divides the lengths in double precision.
    return exonic == distance or exonic / distance < c_float(fraction).value


def _exon_boundary_lookup(by_gene):
    if isinstance(by_gene, _Annotation):
        return lambda chrom: by_gene.boundaries.get(chrom, ())

    @lru_cache(maxsize=None)
    def exon_boundaries(chrom):
        return sorted({edge - 1 for transcripts in by_gene.values() for tx in transcripts if tx.chrom == chrom
                       for exon in tx.exons for edge in exon})
    return exon_boundaries


def _intragenic_mate_rejections(candidates, rejected, mate_exonic_evidence, by_gene, exonic_fraction, boundaries=None):
    if boundaries is None:
        boundaries = _exon_boundary_lookup(by_gene)
    reports = {}
    for key, flags in mate_exonic_evidence.items():
        if flags != 3 or key in candidates or key in rejected:
            continue
        first, second, gene_a, _ = key
        # Without split reads, Arriba considers neither breakpoint splice-supported.
        if _intragenic_exonic_interval(first, second, by_gene[gene_a], boundaries, exonic_fraction):
            reports[key] = Evidence()
    return reports


def _low_support_mate_rejections(candidates, rejected, indexed_mates, by_gene, disabled, minimum, distance):
    if "min_support" in disabled or minimum <= 1:
        return {}
    reports = {}
    for (gene_a, gene_b, *_), rows in indexed_mates.items():
        genes = gene_a, gene_b
        seeds = {(first, second) for first, second, _, mismapper, _ in rows if not mismapper}
        for first, second in seeds:
            key = first, second, *genes
            if key in candidates or key in rejected:
                continue
            if ("non_coding_neighbors" not in disabled and first.chrom == second.chrom
                    and first.direction == "downstream" and second.direction == "upstream"
                    and second.position - first.position < 400_000
                    and not any(tx.cds for gene in genes for tx in by_gene[gene])):
                continue
            names = set()
            for name, mismapper, _ in _matching_discordant_mates(
                indexed_mates, first, second, genes, distance, by_gene=by_gene
            ):
                if not mismapper:
                    names.add(name)
                    if len(names) >= minimum:
                        break
            if 0 < len(names) < minimum:
                reports[key] = Evidence(discordant_mates=names)
    return reports


def _mate_selection_expression_allows(first, second, genes, bins, counts, threshold):
    if threshold is None:
        return True
    combined = sum(max(counts.get(gene, 0),
                       max((counts.get(overlap, 0) for overlap in _genes(bins, point.chrom, point.position)),
                           default=0))
                   for point, gene in zip((first, second), genes, strict=True))
    return combined <= threshold


def _match_selection_seed(key, index, active):
    """Never recruit mates to a seed absent from a reannotated orientation."""
    first, second, gene_a, gene_b = key
    group = gene_a, gene_b, first.chrom, first.direction, second.chrom, second.direction
    # Unindexed groups, notably translocations, lack the second annotation pass.
    return group not in index or key in active


def _mate_selection_alternatives(candidates, mates, rejected, *, early_seeds=None):
    before_realign = early_seeds is not None
    # The clustered mate candidates are sufficient for calling. Exact mate seeds that cannot
    # outrank a split event are also needed to report the discarded breakpoints.
    split_orientations = {
        ((gene_a, gene_b), _breakpoint_orientation(first, second))
        for (first, second, gene_a, gene_b), evidence in candidates.items()
        if evidence.split_reads or before_realign and evidence.realigned_splits
    }
    return {
        (first, second, *genes): Evidence()
        for genes, group in mates.items()
        for first, second, name, mismapper, _ in group
        if bool(mismapper) == before_realign and (genes, _breakpoint_orientation(first, second)) in split_orientations
        and (not before_realign or (first, second, name) in early_seeds)
        and (first, second, *genes) not in candidates and (first, second, *genes) not in rejected
    }


def _first_mate_position(row):
    return row[0].position


def _index_discordant_mates(mates):
    indexed = defaultdict(list)
    for genes, group in mates.items():
        for row in group:
            first, second = row[:2]
            key = (*genes, first.chrom, first.direction, second.chrom, second.direction)
            indexed[key].append(row)
    for rows in indexed.values():
        rows.sort(key=_first_mate_position)
    return indexed


def _matching_discordant_mates(indexed, first, second, genes, distance, *, by_gene=None, exact=False, lookup_genes=None):
    key = (*(lookup_genes if lookup_genes is not None else genes), first.chrom, first.direction, second.chrom, second.direction)
    rows = indexed.get(key, ())
    if by_gene is None:
        low = bisect_left(rows, first.position - distance, key=_first_mate_position)
        high = bisect_right(rows, first.position + distance, key=_first_mate_position)
        for index in range(low, high):
            _, mate, name, mismapper, exonic = rows[index]
            if abs(mate.position - second.position) <= distance:
                yield name, mismapper, exonic
        return
    if not rows:
        return
    dummy_bounds = getattr(getattr(by_gene, "gene_index", None), "intergenic_bounds", {})
    left_bounds = _gene_extent(first, by_gene[genes[0]]) or dummy_bounds.get(genes[0])
    right_bounds = _gene_extent(second, by_gene[genes[1]]) or dummy_bounds.get(genes[1])
    def inside(position, bounds, padding=0):
        return bool(bounds and bounds[0]-padding <= position < bounds[1]+padding)
    intragenic = (genes[0] == genes[1] or
                  inside(first.position, right_bounds, 10_000) and inside(second.position, left_bounds, 10_000))
    overlap = 2 if exact else distance
    first_low, first_high = first.position - distance, first.position + distance
    second_low, second_high = second.position - distance, second.position + distance
    first_downstream = first.direction == "downstream"
    second_downstream = second.direction == "downstream"
    lo = bisect_left(rows, first.position - overlap, key=_first_mate_position) if not first_downstream else 0
    hi = bisect_right(rows, first.position + overlap, key=_first_mate_position) if first_downstream else len(rows)
    if intragenic:
        lo = bisect_left(rows, first_low, lo=lo, hi=hi, key=_first_mate_position)
        hi = bisect_right(rows, first_high, lo=lo, hi=hi, key=_first_mate_position)
    second_limit = second.position + overlap if second_downstream else second.position - overlap
    for index in range(lo, hi):
        left, right, name, mismapper, exonic = rows[index]
        if (right.position > second_limit if second_downstream else right.position < second_limit):
            continue
        if (first_low <= left.position <= first_high and second_low <= right.position <= second_high
                or not intragenic and not inside(left.position, right_bounds) and not inside(right.position, left_bounds)):
            yield name, mismapper, exonic


def _site(point, transcripts) -> str:
    if not transcripts:
        return "intergenic"
    exonic = False
    for tx in transcripts:
        if tx.chrom != point.chrom:
            continue
        for i, (lo, hi) in enumerate(tx.exons):
            if lo <= point.position < hi:
                exonic = True
                if point.direction == "upstream" and point.position == lo:
                    if i != (len(tx.exons) - 1 if tx.reverse else 0):
                        return "splice-site"
                if point.direction == "downstream" and point.position == hi - 1:
                    if i != (0 if tx.reverse else len(tx.exons) - 1):
                        return "splice-site"
    return "exonic" if exonic else "intronic"


def _reported_isoform_sites(sites, splice_flags, *, second_is_donor):
    """Resolve splice status in seed order before putting the donor first."""
    annotated = tuple("splice-site" if spliced else "exonic" if site == "splice-site" else site
                      for site, spliced in zip(sites, splice_flags, strict=True))
    return annotated[::-1] if second_is_donor else annotated


def _reported_site(point, site, transcripts):
    """Resolve the annotated site only after the event's exon flags are known."""
    models = [tx for tx in transcripts if tx.chrom == point.chrom and tx.exons]
    pos = point.position
    if not models or not min(tx.bounds[0] for tx in models) <= pos < max(tx.bounds[1] for tx in models):
        return "intergenic"
    if site == "intronic":
        return "intron"
    votes = Counter()
    coding = overlaps = False
    for tx in models:
        for start, stop in tx.exons:
            if not start <= pos < stop:
                continue
            overlaps = True
            local = next(((lo, hi) for lo, hi, _ in tx.cds if lo < stop and hi > start), None)
            if local is not None:
                if local[0] <= pos < local[1]:
                    coding = True
                    break
                before = pos < local[0]
            elif tx.cds:
                # If coding exons occur on both sides, the next one in
                # genomic order takes precedence (output_fusions.cpp:670).
                before = any(lo >= stop for lo, _, _ in tx.cds)
            else:
                continue
            votes["5'UTR" if before != tx.reverse else "3'UTR"] += 1
        if coding:
            break
    if not overlaps:
        return "intron"
    if coding:
        annotation = "CDS"
    elif not votes:
        annotation = "exon"
    elif votes["5'UTR"] == votes["3'UTR"]:
        annotation = "UTR"
    else:
        annotation = votes.most_common(1)[0][0]
    return annotation + ("/splice-site" if site == "splice-site" else "")


def _reported_fusion_type(first, second, genes, sites, by_gene):
    """Apply the published event suffixes to coordinate-ordered breakpoints."""
    model_a, model_b = (by_gene[gene] for gene in genes)
    strand_a = model_a[0].strand if model_a else None
    strand_b = model_b[0].strand if model_b else None
    known_strands = strand_a is not None and strand_b is not None
    same_strand = strand_a == strand_b
    same_direction = first.direction == second.direction
    if first.chrom != second.chrom:
        if not known_strands or same_strand != same_direction:
            return "translocation"
        tail_a = (first.direction == "upstream") == (strand_a == "+")
        tail_b = (second.direction == "upstream") == (strand_b == "+")
        return "translocation/3'-3'" if tail_a and tail_b else "translocation/5'-5'"
    if same_direction:
        if not known_strands or not same_strand:
            return "inversion"
        return "inversion/5'-5'" if first.direction == "upstream" and strand_a == "-" else "inversion/3'-3'"
    distance = second.position - first.position
    if first.direction == "downstream":
        label = "deletion/read-through" if distance < 400_000 else "deletion"
        if known_strands and not same_strand:
            label += "/5'-5'" if strand_a == "+" else "/3'-3'"
        return label
    if known_strands and not same_strand:
        return "duplication/5'-5'" if strand_a == "-" else "duplication/3'-3'"
    if genes[0] == genes[1]:
        if sites == ("splice-site", "splice-site"):
            return "duplication/non-canonical_splicing"
        if _short_itd(first, second, *genes):
            return "duplication/ITD"
    return "duplication"


def _reported_filters(row, cleared=()):
    """Report discarded fragment counts alongside the event-level decision."""
    evidence = row["evidence"]
    if evidence.filtered_mate_pair:
        return row["reason"]
    filters = evidence.discarded_reads.copy()
    duplicate_mates = row["raw_support"] - row["support"] - sum(filters.values())
    if duplicate_mates > 0:
        filters["duplicates"] += duplicate_mates
    # Clear shared labels after inferring unlisted duplicate mates so an
    # ITD rescue cannot manufacture a duplicate label on another fusion.
    if cleared:
        for _, name, reason in evidence.split_rejections or ():
            if (name, reason) in cleared and filters[reason]:
                filters[reason] -= 1
                if not filters[reason]:
                    del filters[reason]
    if row["reason"] != ".":
        filters.setdefault(row["reason"], 0)
    return ",".join(f"{reason}({count})" if count else reason
                    for reason, count in sorted(filters.items())) or "."


def _ordered_fragment_names(row, contig_order, include_adjacent):
    evidence = row["evidence"]
    merged = evidence.merged_split_names or ()
    first, second = row["first"], row["second"]
    left_order, right_order = ((contig_order.get(point.chrom, len(contig_order)), point.chrom, point.position)
                               for point in (first, second))
    adjacent = ()
    if include_adjacent:
        # For a tandem duplication, adjacent alignments follow the main
        # breakpoint, walking backwards and then forwards from it.
        adjacent = sorted(evidence.adjacent_split_evidence or (),
                          key=lambda item: (item[0] > first.position, abs(item[0] - first.position)))
    def read_order(source, role, names):
        return sorted(names, key=lambda name: physical_label(
            name, (source.selected_hits or {}).get((role, name), 1)))

    names = []
    for role in ((1, 0) if left_order > right_order else (0, 1)):
        if include_adjacent and evidence.itd_lists is not None:
            names.extend(evidence.itd_lists[role])
            continue
        primary = {name for name, (_, _, side) in evidence.split_reads.items()
                   if side == role and name not in merged}
        primary.update(name for side, name in evidence.filtered_fragments or () if side == role)
        group = read_order(evidence, role, primary)
        for _, neighbor in adjacent:
            fragments = {name for name, (_, _, side) in neighbor.split_reads.items() if side == role}
            fragments.update(name for side, name in neighbor.filtered_fragments or () if side == role)
            group.extend(read_order(neighbor, role, fragments))
        names.extend(dict.fromkeys(group))
    mates = evidence.discordant_mates.difference(evidence.split_reads)
    mates.update(name for side, name in evidence.filtered_fragments or () if side == 2)
    names.extend(read_order(evidence, 2, mates))
    return tuple(names)


def _published_read_identifiers(row, contig_order, include_adjacent):
    return ",".join(map(original_qname, _ordered_fragment_names(row, contig_order, include_adjacent))) or "."


def _same_direction_mate_order(first, second, a, b):
    direct = abs(first.position - a[0].position) + abs(second.position - b[0].position)
    exchanged = abs(first.position - b[0].position) + abs(second.position - a[0].position)
    if direct != exchanged:
        return (a, b) if direct < exchanged else (b, a)
    return None


def _observed_mate_strands(points, evidence, mate_strands, *, seed_exonic=None, filtered_members=()):
    """Assign mates by chromosome, breakpoint direction and proximity for co-oriented ends."""
    first, second = points
    if not mate_strands or not (evidence.discordant_mates or filtered_members):
        return None
    boundaries = tuple((point.chrom, point.direction) for point in points)
    votes = []
    exact_seed = seed_exonic is not None
    exonic = seed_exonic or 0
    for name in evidence.discordant_mates.union(filtered_members):
        read1, read2 = mate_strands.get((name, True)), mate_strands.get((name, False))
        if read1 is None or read2 is None:
            return None
        read1_boundary = read1[0].chrom, read1[0].direction
        a, b = (read1, read2) if read1_boundary == boundaries[0] else (read2, read1)
        if ((a[0].chrom, a[0].direction) != boundaries[0] or
                (b[0].chrom, b[0].direction) != boundaries[1]):
            return None
        if boundaries[0] == boundaries[1]:
            ordered = _same_direction_mate_order(first, second, a, b)
            if ordered is None:
                votes.append(None)
                continue
            a, b = ordered
        vote, _ = _infer_strand_pair(a[2], b[2], a[1] == b[1])
        votes.append(vote)
        if (a[0], b[0]) == points:
            exact_seed = True
            if seed_exonic is None:
                exonic |= int(a[3]) | (int(b[3]) << 1)
    return (votes, exonic) if exact_seed or any(vote is not None for vote in votes) else None


def _published_strand_labels(row, by_gene, contig_order, swapped, mate_strands=None, audit=None, *,
                             mate_seed_exons=None, mate_ballots=None):
    points = row["first"], row["second"]
    gene_strands = tuple(_strand_reverse(by_gene[gene], point.chrom)
                         for point, gene in zip(points, row["genes"], strict=True))
    # A repeated dummy can inherit MATE1's annotation across contigs. The
    # reported gene strand belongs to that annotation, not the alignment.
    if row["genes"][0] == row["genes"][1] and points[0].chrom != points[1].chrom:
        assigned = next((v for v in gene_strands if v is not None), None)
        gene_strands = assigned, assigned
    predicted = (None, None)
    evidence = row["evidence"]
    split_votes = evidence.strand_votes
    support = None
    status = "incomplete"
    filtered = evidence.filtered_fragments or ()
    ordinary_adjacent = evidence.adjacent_split_evidence and not _short_itd(*points, *row["genes"])
    filtered_count = sum(evidence.discarded_reads.values())
    merged_names = ()
    transferred = 0
    if ordinary_adjacent:
        # Arriba predicts strands before ordinary adjacent fusions transfer counts.
        # Only the representative's retained lists supplied its strand ballots.
        merged_names = evidence.merged_split_names or ()
        transferred = len(merged_names)
    if evidence.seed_strand_counts is not None:
        support = (), evidence.strand_exonic
    elif (split_votes and not (row["discordant"] or evidence.discordant_mates)
            and filtered_count == len(filtered)
            and all(item in split_votes for item in filtered)
            and all((role, name) in split_votes for name, (_, _, role) in evidence.split_reads.items() if name not in merged_names)):
        support = split_votes.values(), evidence.strand_exonic
    elif (split_votes and evidence.split_reads and evidence.filtered_mate_strand_members is not None
          and not evidence.adjacent_split_evidence
          and all(role < 2 and (role, name) in split_votes for role, name in filtered)
          and row["discordant"] == len(evidence.discordant_mates)
          and all((role, name) in split_votes for name, (_, _, role) in evidence.split_reads.items())):
        mate_votes = _observed_mate_strands(points, evidence, mate_strands, seed_exonic=evidence.strand_exonic,
                                            filtered_members=evidence.filtered_mate_strand_members)
        if mate_votes is not None:
            support = (*split_votes.values(), *mate_votes[0]), evidence.strand_exonic
    elif (split_votes and evidence.split_reads and (row["discordant"] or any(role == 2 for role, _ in filtered))
          and (ordinary_adjacent or not evidence.adjacent_split_evidence)
          and evidence.filtered_mate_strand_members is None
          and not evidence.discarded_reads.get("hairpin")):
        # Some mixed fusions carry a complete filtered-member list directly,
        # including discarded mates. Use it only when every ballot is accounted for.
        active_splits = {(role, name) for name, (_, _, role) in evidence.split_reads.items() if name not in merged_names}
        split_ballots = active_splits | {member for member in filtered if member[0] < 2}
        filtered_mates = {name for role, name in filtered if role == 2}
        if (row["discordant"] == len(evidence.discordant_mates)
                and row.get("raw_support") == len(active_splits) + len(filtered) + row["discordant"] + transferred
                and split_ballots == split_votes.keys()):
            mate_votes = _observed_mate_strands(points, evidence, mate_strands, seed_exonic=evidence.strand_exonic,
                                                filtered_members=filtered_mates)
            if mate_votes is not None:
                support = (*split_votes.values(), *mate_votes[0]), evidence.strand_exonic
    elif (not (evidence.split_reads or filtered or evidence.adjacent_split_evidence)
            and row["discordant"] == len(evidence.discordant_mates)):
        key = *points, *row["genes"]
        seed_exonic = (mate_seed_exons or {}).get(key)
        ballot = (mate_ballots or {}).get(key)
        if evidence.filtered_mate_pair and not evidence.discordant_mates and seed_exonic is not None:
            # The original retains a filtered exact seed and its exon flags,
            # but does not collect votes from nearby mates for that seed.
            support = (), seed_exonic
        elif ballot is not None and ballot[0] == evidence.discordant_mates:
            support = _observed_mate_strands(points, evidence, mate_strands, seed_exonic=seed_exonic,
                                             filtered_members=ballot[1])
        elif not evidence.discarded_reads:
            support = _observed_mate_strands(points, evidence, mate_strands, seed_exonic=seed_exonic)
        elif evidence.filtered_mate_strand_members is not None:
            # The later rejection reason does not change the original ballot.
            # Require both ends of every retained mate before assigning a strand.
            support = _observed_mate_strands(points, evidence, mate_strands, seed_exonic=seed_exonic,
                                             filtered_members=evidence.filtered_mate_strand_members)
    if support is not None:
        votes, exonic = support
        if split_votes and mate_seed_exons:
            exonic |= mate_seed_exons.get((*points, *row["genes"]), 0)
        direction_flip = points[0].direction == points[1].direction
        if evidence.seed_strand_counts is not None:
            forward, reverse = evidence.seed_strand_counts
        else:
            reverse = sum(vote is True for vote in votes)
            forward = sum(vote is False for vote in votes)
        if reverse != forward:
            predicted = reverse > forward, (reverse > forward) != direction_flip
            status = "read_vote"
        else:
            status = "ambiguous"
            order = sorted(range(2), key=lambda i: (contig_order.get(points[i].chrom, len(contig_order)),
                                                    points[i].chrom, points[i].position))
            for side in order:
                if (exonic & (1 << side) and gene_strands[side] is not None
                        and gene_strands[side] == (points[side].direction == "upstream")):
                    first = gene_strands[side] != (side == 1 and direction_flip)
                    predicted = first, first != direction_flip
                    status = "promoter"
                    break
    if audit is not None:
        audit["strand_evidence"] = status
        audit["observed_exonic_mask"] = None if support is None else exonic
        audit["observed_gene_strands"] = gene_strands
        audit["observed_fusion_strands"] = predicted if status == "read_vote" else (None, None)

    def sign(value):
        return "." if value is None else "-" if value else "+"

    labels = tuple(f"{sign(gene)}/{sign(fusion)}" for gene, fusion in zip(gene_strands, predicted, strict=True))
    return labels[::-1] if swapped else labels


def _transcript_start(gene_strands, predicted, upstream, exonic, spliced, dummy, *, has_split, read_through):
    """Choose the 5' arm in Arriba's coordinate order, or leave the start ambiguous."""
    donors = tuple(strand is not None and strand == direction
                   for strand, direction in zip(gene_strands, upstream, strict=True))
    for side in (0, 1):
        agrees = predicted[side] is not None and predicted[side] == gene_strands[side]
        if spliced[side] or (agrees and not dummy[side]):
            return side if donors[side] else 1 - side
    if predicted[0] is not None:
        first_is_donor = predicted[0] == upstream[0]
        second_is_donor = predicted[1] == upstream[1]
        if first_is_donor != second_is_donor:
            return 0 if first_is_donor else 1
        return None
    if exonic[0] != exonic[1]:
        side = 0 if exonic[0] else 1
        if donors[side]:
            return side
        return 0 if not has_split and read_through else None
    if exonic[0]:
        for side in (0, 1):
            if donors[side] and not dummy[side]:
                return side
    return None


def _observed_transcript_order(row, by_gene, contig_order, audit, strand_labels):
    """Resolve the published arm order from tracked fragment votes and raw exon flags."""
    exon_mask = audit["observed_exonic_mask"]
    if exon_mask is None:
        return None
    points = row["first"], row["second"]
    if any(point.chrom not in contig_order for point in points):
        return None
    genes = row["genes"]
    gene_strands = audit["observed_gene_strands"]
    predicted = audit["observed_fusion_strands"]
    order = sorted((0, 1), key=lambda side: (contig_order[points[side].chrom], points[side].position))
    exonic = tuple(bool(exon_mask & (1 << side)) for side in order)
    upstream = tuple(points[side].direction == "upstream" for side in order)
    dummy = tuple(genes[side][0].startswith("intergenic:") for side in order)
    # find_fusions consults the surviving count for read-through ordering
    # and the complete supporting lists for splice status, both before HI removal.
    evidence = row.get("evidence")
    active = getattr(evidence, "seed_active_split", None)
    physical = getattr(evidence, "seed_has_split", None)
    has_split = any(row["split"]) if active is None else active
    has_fragment = row["has_split_fragment"] if physical is None else physical
    spliced = tuple(
        has_fragment and exon and predicted[side] is not None
        and predicted[side] == gene_strands[side] and _arriba_splice_boundary(points[side], by_gene[genes[side]])
        for side, exon in zip(order, exonic, strict=True)
    )
    first, second = (points[side] for side in order)
    read_through = (first.chrom == second.chrom and second.position - first.position < 400_000
                    and upstream == (False, True))
    start = _transcript_start(tuple(gene_strands[side] for side in order),
                              tuple(predicted[side] for side in order), upstream, exonic, spliced, dummy,
                              has_split=has_split, read_through=read_through)
    audit["transcript_start_ambiguous"] = start is None
    second_is_donor = order[0 if start is None else start] == 1
    if predicted[0] is None and start is not None:
        # Arriba initializes dummy genes on the forward strand (arriba.cpp
        # 234-241). Only the gene portion of their output label is unknown.
        # Once a start is resolved, predict_transcript_start uses that
        # internal strand even when the initiating arm is intergenic.
        strand = False if dummy[start] else gene_strands[order[start]]
        if strand is not None:
            upstream_match = upstream[0] == upstream[1]
            predicted = tuple(strand != (side != order[start] and upstream_match) for side in (0, 1))
    labels = tuple(label[:2] + ("." if strand is None else "-" if strand else "+")
                   for label, strand in zip(strand_labels, predicted, strict=True))
    return second_is_donor, labels


def _terminal_coding_splice(point, models):
    return _alignment_splice_boundary(point.chrom, point.position, point.direction, models, terminal_only=True)


def _confidence_splice(point, site, models):
    return _arriba_splice_boundary(point, models)


def _blacklist_locus_scope(breakpoints, mate_gap):
    # The regex uses decimal tiles. Round outward from the bins already used by
    # the point index, since a later lookup may query another position in a bin.
    digits, max_tiles = 4, 128
    tile_width = 10**digits
    tiles_by_chrom = defaultdict(set)
    gap = max(0, mate_gap)
    index_width = max(1024, gap)
    for point in breakpoints:
        lo = point.position - (gap if point.direction != "downstream" else 0)
        hi = point.position + (gap if point.direction == "downstream" else 0)
        first = max(0, lo // index_width * index_width + 1) // tile_width
        last = ((hi // index_width + 1) * index_width) // tile_width
        if last - first >= max_tiles:
            return None
        chrom = point.chrom.removeprefix("chr")
        tiles_by_chrom[chrom].update(range(first, last + 1))
        if sum(map(len, tiles_by_chrom.values())) > max_tiles:
            return None

    patterns = []
    for chrom, tiles in sorted(tiles_by_chrom.items()):
        parts = []
        prefixes = "|".join(map(str, sorted(tiles - {0})))
        if prefixes:
            parts.append(rf"(?:{prefixes})[0-9]{{{digits}}}")
        if 0 in tiles:
            parts.append(rf"[0-9]{{1,{digits}}}")
        if parts:
            patterns.append(re.escape(chrom) + ":0*(?:" + "|".join(parts) + ")")
    return "|".join(patterns) or None


def _scoped_blacklist_lines(source, chromosomes, breakpoints=(), mate_gap=0):
    """Skip plain coordinate pairs with a side outside the candidate index bins."""
    point = r"[+-]?[A-Za-z0-9_.-]+:[0-9]+"
    loci = _blacklist_locus_scope(breakpoints, mate_gap)
    if loci is None:
        chromosomes = "|".join(re.escape(chrom) for chrom in sorted(chromosomes))
        relevant = rf"(?:{chromosomes}):"
    else:
        relevant = rf"(?:{loci})(?=[\t\r\n]|$)"
    outside = rf"(?![+-]?(?:chr)?{relevant}){point}"
    excluded = re.compile(rf"(?m)^(?:{outside}\t{point}|{point}\t{outside})(?=[\t\r\n]|$)[^\n]*\n?")
    remainder = ""
    while chunk := source.read(1 << 20):
        chunk = remainder + chunk
        end = chunk.rfind("\n") + 1
        yield from excluded.sub("", chunk[:end]).split("\n")
        remainder = chunk[end:]
    if remainder:
        yield excluded.sub("", remainder)


def _point_bins(breakpoints, mate_gap):
    gap = max(0, mate_gap)
    width = max(1024, gap)
    bins = defaultdict(set)
    for point in breakpoints:
        lo = point.position - (gap if point.direction != "downstream" else 0)
        hi = point.position + (gap if point.direction == "downstream" else 0)
        bins[_rule_chrom(point.chrom)].update(range(lo // width, hi // width + 1))
    return bins, width


def _filtered_rule_lines(source, select):
    remainder = ""
    while chunk := source.read(1 << 20):
        chunk = remainder + chunk
        end = chunk.rfind("\n") + 1
        yield from select(chunk[:end]).split("\n")
        remainder = chunk[end:]
    if remainder:
        yield remainder


def _read_rule_pairs(path: Path | None, *, point_chromosomes=None, point_breakpoints=(), mate_gap=0,
                     point_scope=None):
    if path is None:
        return
    opener = open_gzip if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt", encoding="utf-8") as source:
        select = point_filter(*point_scope) if point_scope and point_chromosomes and point_filter else None
        lines = (_filtered_rule_lines(source, select) if select is not None else
                 _scoped_blacklist_lines(source, point_chromosomes, point_breakpoints, mate_gap)
                 if point_chromosomes and len(point_chromosomes) <= 8
                 and point_chromosomes.isdisjoint({"M", "MT"}) else source)
        for line in lines:
            if not line.startswith("#") and "\t" in line and line.strip():
                left, right, *_ = line.rstrip("\r\n").split("\t", 2)
                yield left, right


def _rule_chrom(chrom):
    name = chrom.removeprefix("chr")
    return "MT" if name == "M" else name


def _resolved_pairs(rules, contigs, *, keywords, names=None):
    """Only blacklist column two accepts keywords. Resolve a prefix once, as map::lower_bound."""
    names = names or {}
    for left, right in rules:
        if not left or not right:
            continue
        # Resolve gene names before wildcard/position parsing. A tuple
        # disambiguates a real gene named like a keyword after arm reversal.
        if left in names:
            left = names[left]
        if right in names and not (keywords and right in _BLACKLIST_SPECIAL):
            right = names[right]
        if left in _BLACKLIST_SPECIAL or (not keywords and right in _BLACKLIST_SPECIAL):
            continue
        if "*" not in left and "*" not in right:
            yield left, right
            continue
        resolved = []
        for text in (left, right):
            match = None if isinstance(text, tuple) else _REGION.fullmatch(text)
            if match is not None and match[2].endswith("*"):
                prefix = _rule_chrom(match[2])[:-1]
                index = bisect_left(contigs, prefix)
                if not prefix or index == len(contigs) or not contigs[index].startswith(prefix):
                    break
                text = match[1] + contigs[index] + text[match.end(2):]
            resolved.append(text)
        if len(resolved) == 2:
            yield tuple(resolved)


def _known_pairs(path: Path | None, contigs=(), names=None):
    return tuple(_resolved_pairs(_read_rule_pairs(path), contigs, keywords=False, names=names))


def _rule_overlap(start, end, rule_start, rule_end):
    # Both ends are inclusive. Only the denominator has +1 in Arriba 2.4.
    if start >= rule_start and end <= rule_end:
        return True
    overlap = min(end, rule_end) - max(start, rule_start)
    return c_float(overlap / (end - start + 1)).value > 0.5


def _blacklist_low_support(expected, cutoff):
    # Both C++ operands are float. The independent relative_support filter uses >=.
    return c_float(expected).value > c_float(cutoff).value


def _rule_matches(rule, point, gene, transcripts, *, site, other_site, own_split, other_split, mates, read_through,
                  low_support, mate_gap, prediction=None, side=0, names=None):
    if isinstance(rule, tuple):
        return gene == rule
    special = {
        "any": True, "split_read_donor": not (own_split or mates), "split_read_acceptor": not (other_split or mates),
        "split_read_any": not mates, "discordant_mates": not (own_split or other_split),
        "read_through": read_through, "low_support": low_support,
        "filter_spliced": low_support and site == other_site == "splice-site",
        "not_both_spliced": site != "splice-site" or other_site != "splice-site",
    }
    if rule in special:
        return special[rule]
    if names is not None and rule in names:
        return names[rule] == gene
    match = _REGION.fullmatch(rule)
    if match is None:
        return names is None and rule == gene[1]
    strand, contig, start, stop = match.groups()
    contig, chrom = _rule_chrom(contig), _rule_chrom(point.chrom)
    same_contig = chrom.startswith(contig[:-1]) if contig.endswith("*") else chrom == contig
    predicted = prediction()[side] if strand and prediction is not None else None
    if not same_contig or strand and predicted in ("+", "-") and strand != predicted:
        return False
    position = int(start) - 1
    if stop is not None and int(stop) != int(start):
        bounds = [tx.bounds for tx in transcripts if tx.chrom == point.chrom]
        if not bounds:
            return False
        lo, hi = min(a for a, _ in bounds), max(b for _, b in bounds)
        return _rule_overlap(lo, hi - 1, position, int(stop) - 1)
    if position == point.position:
        return True
    if own_split or other_split:
        return False
    gap = position - point.position if point.direction == "downstream" else point.position - position
    return 0 <= gap <= mate_gap


def _blacklisted(rules, first, second, genes, by_gene, *, sites, split, mates, read_through, low_support, mate_gap, prediction=None):
    for left, right in rules:
        for items in ((left, right), (right, left)):
            if all(_rule_matches(rule, point, gene, by_gene[gene],
                                 site=sites[i], other_site=sites[1 - i], own_split=split[i],
                                 other_split=split[1 - i], mates=mates, read_through=read_through,
                                 low_support=low_support, mate_gap=mate_gap, prediction=prediction, side=i,
                                 names=getattr(by_gene, "names", None))
                   for i, (rule, point, gene) in enumerate(zip(items, (first, second), genes, strict=True))):
                return True
    return False


class _BlacklistLookup:
    """Find candidate rules by partner and position before matching both sides."""

    def __init__(self, rules, by_gene, *, breakpoints=None, mate_gap=0, point_scope=None):
        self.by_gene = by_gene
        self.genes = defaultdict(list)
        self.wildcards = defaultdict(list)
        self.ranges = defaultdict(list)
        self.long_ranges = defaultdict(list)
        self.special = set()
        self.midpoints = {}
        points = defaultdict(lambda: defaultdict(list))
        # Unsigned point-to-point rules need no strand or annotation
        # evaluation. Keep the two coordinates together so a busy partner
        # doesn't have to be expanded into a set for every query.
        point_pairs = defaultdict(list)
        names = getattr(by_gene, "names", ())
        if point_scope is None and breakpoints is not None:
            point_scope = _point_bins(breakpoints, mate_gap)
        point_bins, bin_width = point_scope or (None, 1024)
        for pair in rules:
            left, right = pair
            if (isinstance(left, str) and isinstance(right, str)
                    and left not in names and right not in names):
                a, _, x = left.rpartition(":")
                b, _, y = right.rpartition(":")
                if (a and b and x.isdecimal() and y.isdecimal() and a[0] not in "+-" and b[0] not in "+-"
                        and "*" not in a and "*" not in b and ":" not in a and ":" not in b):
                    a = _rule_chrom(a)
                    x = int(x) - 1
                    if point_bins is not None and x // bin_width not in point_bins.get(a, ()):
                        continue
                    b = _rule_chrom(b)
                    y = int(y) - 1
                    if point_bins is None or y // bin_width in point_bins.get(b, ()):
                        point_pairs[a, b].append((x, y))
                    continue
            if left in _BLACKLIST_SPECIAL and right in _BLACKLIST_SPECIAL:
                self.special.add(pair)
                continue
            orientations = (pair,) if left == right else (pair, (right, left))
            for oriented in orientations:
                rule = oriented[0]
                if rule in _BLACKLIST_SPECIAL:
                    continue
                if isinstance(rule, tuple):
                    self.genes[rule[1]].append(oriented)
                    continue
                if rule in names:
                    self.genes[rule].append(oriented)
                    continue
                # Most blacklist entries are single coordinates. The range
                # parser below also handles gene names and non-point rules.
                prefix, _, number = rule.rpartition(":")
                if prefix and number.isdecimal():
                    if len(prefix) > 1 and prefix[0] in "+-":
                        prefix = prefix[1:]
                    chrom = _rule_chrom(prefix)
                    if chrom.endswith("*"):
                        self.wildcards[chrom[:-1]].append(oriented)
                    else:
                        position = int(number) - 1
                        if point_bins is None or position // bin_width in point_bins.get(chrom, ()):
                            points[chrom][position].append(oriented)
                    continue
                match = _REGION.fullmatch(rule)
                if match is None:
                    self.genes[rule].append(oriented)
                    continue
                _, contig, start, stop = match.groups()
                chrom = _rule_chrom(contig)
                if chrom.endswith("*"):
                    self.wildcards[chrom[:-1]].append(oriented)
                elif stop is not None and int(stop) > int(start):
                    lo, hi = int(start) - 1, int(stop)
                    first = lo // _BLACKLIST_RANGE_BIN
                    last = (hi - 1) // _BLACKLIST_RANGE_BIN
                    entry = lo, hi, oriented
                    if last - first > 8:
                        self.long_ranges[chrom].append(entry)
                    else:
                        for bucket in range(first, last + 1):
                            self.ranges[chrom, bucket].append(entry)
                else:
                    position = int(start) - 1
                    if point_bins is None or position // bin_width in point_bins.get(chrom, ()):
                        points[chrom][position].append(oriented)
        for (a, b), positions in point_pairs.items():
            positions.sort()
            # Retain both chromosome keys in the mixed-rule lookup too.
            points.setdefault(a, {})
            points.setdefault(b, {})
        self.point_pairs = dict(point_pairs)
        self.points = {chrom: (sorted(positions), positions) for chrom, positions in points.items()}

    def _point_pair_matches(self, first, second, split, mate_gap):
        gap = 0 if any(split) else max(mate_gap, 0)
        def window(point):
            x = point.position
            return (x, x + gap) if point.direction == "downstream" else (x - gap, x)
        left, right = window(first), window(second)
        a, b = _rule_chrom(first.chrom), _rule_chrom(second.chrom)
        for key, (lo, hi), (start, stop) in (((a, b), left, right), ((b, a), right, left)):
            rows = self.point_pairs.get(key)
            if not rows:
                continue
            i = bisect_left(rows, (lo, start))
            while i < len(rows):
                x, y = rows[i]
                if x > hi:
                    break
                if start <= y <= stop:
                    return True
                # Below the requested interval, jump to its lower bound
                # at this x. Above it, skip the rest of this x entirely.
                i = bisect_left(rows, (x + (y > stop), start), i + 1)
        return False

    def _candidates(self, point, gene, split, mate_gap):
        chrom = _rule_chrom(point.chrom)
        candidates = set(self.genes.get(gene[1], ()))
        for prefix, pairs in self.wildcards.items():
            if chrom.startswith(prefix):
                candidates.update(pairs)
        if intervals := self.points.get(chrom):
            positions, pairs = intervals
            lo = hi = point.position
            if not any(split):
                if point.direction == "downstream":
                    hi += mate_gap
                else:
                    lo -= mate_gap
            for i in range(bisect_left(positions, lo), bisect_right(positions, hi)):
                candidates.update(pairs[positions[i]])
        if chrom in self.long_ranges or self.ranges:
            key = point.chrom, gene
            if key not in self.midpoints:
                bounds = [tx.bounds for tx in self.by_gene[gene] if tx.chrom == point.chrom]
                self.midpoints[key] = (min(a for a, _ in bounds) + max(b for _, b in bounds)) // 2 if bounds else None
            midpoint = self.midpoints[key]
            if midpoint is not None:
                # A range covering more than half the gene must contain its midpoint.
                short = self.ranges.get((chrom, midpoint // _BLACKLIST_RANGE_BIN), ())
                long = self.long_ranges.get(chrom, ())
                candidates.update(pair for entries in (short, long) for lo, hi, pair in entries if lo <= midpoint < hi)
        return candidates

    def matches(self, first, second, genes, *, sites, split, mates, read_through, low_support, mate_gap, prediction=None):
        if self.point_pairs and self._point_pair_matches(first, second, split, mate_gap):
            return True
        left = self._candidates(first, genes[0], split, mate_gap)
        right = self._candidates(second, genes[1], split, mate_gap)
        candidates = self.special.copy()
        candidates.update((a, b) for a, b in left if b in _BLACKLIST_SPECIAL or (b, a) in right)
        candidates.update((a, b) for a, b in right if b in _BLACKLIST_SPECIAL)
        return _blacklisted(candidates, first, second, genes, self.by_gene, sites=sites, split=split,
                            mates=mates, read_through=read_through, low_support=low_support, mate_gap=mate_gap, prediction=prediction)


def _donor_roles(point, transcripts):
    return {tx.reverse == (point.direction == "upstream") for tx in transcripts if tx.chrom == point.chrom}


def _known_fusion(rules, first, second, genes, by_gene, sites, split, mates, cover, mate_gap, prediction=None,
                  transcript_order=None):
    if genes[0] == genes[1] or not rules:
        return False
    points = first, second
    roles = [_donor_roles(point, by_gene[gene]) for point, gene in zip(points, genes, strict=True)]
    donor_first = (True in roles[0]) + (False in roles[1])
    donor_second = (False in roles[0]) + (True in roles[1])
    distance = abs(second.position - first.position)
    distant = first.chrom != second.chrom or distance >= 1_000_000
    observed = transcript_order() if transcript_order is not None else None
    if observed is None:
        second_is_donor, ambiguous = donor_second > donor_first, donor_first == donor_second
    else:
        second_is_donor, ambiguous = observed
    orders = [(1, 0) if second_is_donor else (0, 1)]
    if ambiguous and distant:
        orders.append(orders[0][::-1])
    # The swap rule includes exactly 1 Mb. The single-read rescue is strict
    # and requires splice sites compatible with the two gene strands.
    strong = sum(split) + mates >= 2
    if (not strong and sites == ("splice-site", "splice-site") and sum(cover) < 200
            and (first.chrom != second.chrom or distance > 1_000_000)):
        left, right = (_strand_reverse(by_gene[g], point.chrom) for g, point in zip(genes, points, strict=True))
        strong = left is not None and right is not None and (left == right) == (first.direction != second.direction)
    for pair in rules:
        if not strong:
            matches = [None if isinstance(item, tuple) or item in getattr(by_gene, "names", ())
                       else _REGION.fullmatch(item) for item in pair]
            if not all(match and (match[4] is None or match[3] == match[4]) for match in matches):
                continue
        for order in orders:
            if all(_rule_matches(rule, points[i], genes[i], by_gene[genes[i]], site=sites[i], other_site=sites[1 - i],
                                 own_split=split[i], other_split=split[1 - i], mates=mates, read_through=False,
                                 low_support=False, mate_gap=mate_gap, prediction=prediction, side=i,
                                 names=getattr(by_gene, "names", None))
                   for rule, i in zip(pair, order, strict=True)):
                return True
    return False


def _spliced_fusion_fragment(fasta, transcript, point: Breakpoint, donor: bool) -> tuple[str, int | None]:
    if not transcript.exons or not transcript.bounds[0] <= point.position < transcript.bounds[1]:
        return "", None
    sequence = []
    offset = None
    for lo, hi in transcript.exons:
        if donor != transcript.reverse:
            hi = min(hi, point.position + 1)
        else:
            lo = max(lo, point.position)
        if lo < hi:
            if offset is None:
                offset = transcript.offset(hi - 1 if transcript.reverse else lo)
            sequence.append(transcript.orient(fasta.fetch(transcript.chrom, lo, hi).upper()))
    return "".join(sequence), offset


def _fusion_proteins(fasta, left, right, gene_a, gene_b, by_gene):
    for first, second, donor, acceptor in ((left, right, gene_a, gene_b), (right, left, gene_b, gene_a)):
        for tx_a in by_gene[donor]:
            if tx_a.chrom != first.chrom or first.direction != ("upstream" if tx_a.reverse else "downstream"):
                continue
            donor_coding = tx_a.coding_bounds
            if donor_coding is None:
                continue
            prefix, _ = _spliced_fusion_fragment(fasta, tx_a, first, True)
            prefix = prefix[donor_coding[0]:]
            if not prefix:
                continue
            for tx_b in by_gene[acceptor]:
                if tx_b.chrom != second.chrom or second.direction != ("downstream" if tx_b.reverse else "upstream"):
                    continue
                suffix, suffix_offset = _spliced_fusion_fragment(fasta, tx_b, second, False)
                if not suffix or suffix_offset is None:
                    continue
                protein, stop, _ = translate(prefix + suffix).partition("*")
                # Assign a codon crossing the breakpoint to the partner that supplies two bases.
                boundary = (len(prefix) + 1) // 3
                if len(protein) > boundary:
                    coding = tx_b.coding_bounds
                    in_frame = (coding is not None and suffix_offset < coding[1]
                                and (len(prefix) - suffix_offset + coding[0]) % 3 == 0)
                    frame = "in-frame" if in_frame else "out-of-frame"
                    yield tx_a.name, tx_b.name, protein, boundary, frame, bool(stop)


def _arriba_read_through(first, second):
    return (first.chrom == second.chrom and second.position - first.position < 400_000
            and first.direction == "downstream" and second.direction == "upstream")


def _classify(first, second, genes, by_gene):
    if first.chrom != second.chrom:
        return "translocation"
    if first.direction == second.direction:
        return "inversion"
    if first.direction == "upstream":
        return "duplication"
    if _arriba_read_through(first, second):
        return "read-through"
    return "deletion"


def _exonic_length(transcripts):
    intervals = sorted({exon for tx in transcripts for exon in tx.exons})
    end = length = 0
    for start, stop in intervals:
        length += max(0, stop - max(end, start))
        end = max(end, stop)
    return max(1, length)


def _location_category(sites):
    if "splice-site" in sites:
        return "splice"
    locations = tuple("intronic" if site == "intergenic" else site for site in sites)
    if locations[0] == locations[1]:
        return locations[0]
    return "mixed"


def _prefilter_unspliced_sites(key, evidence, by_gene, mate_seed_exons):
    """Return observed exon sites when an annotated splice boundary is absent."""
    if not evidence.strand_votes:
        return None
    exon_mask = evidence.strand_exonic | mate_seed_exons.get(key, 0)
    for side, (point, gene) in enumerate(zip(key[:2], key[2:], strict=True)):
        if exon_mask & (1 << side) and _arriba_splice_boundary(point, by_gene[gene]):
            return None
    return tuple("exonic" if exon_mask & (1 << side) else "intronic" for side in (0, 1))


def _unspliced_split_locations(key, evidence, by_gene, mate_seed_exons, splits):
    """Only infer early locations when every contributing split was annotated."""
    if (not splits or not evidence.strand_votes or evidence.adjacent_split_evidence
            or any((anchors[2], name) not in evidence.strand_votes for name, anchors in splits.items())):
        return None
    return _prefilter_unspliced_sites(key, evidence, by_gene, mate_seed_exons)


def _relative_location_category(key, evidence, sites, by_gene, mate_index, mate_distance,
                                duplicate_mate_index=None, prefilter_splice_states=None, *,
                                mate_strands=None, mismatch_mate_index=None, early_realigned_splits=(),
                                mate_seed_exons=None, prefilter_exon_sites=None):
    first, second, gene_a, gene_b = key
    genes = gene_a, gene_b
    if (first.chrom == second.chrom and second.position - first.position <= 500_000
            or any(gene[0].startswith("intergenic:") for gene in genes)):
        return None
    split_reads = evidence.split_reads
    if evidence.late_realign_anchors:
        split_reads = split_reads.keys() | evidence.late_realign_anchors.keys()
    if not split_reads:
        return None
    needs_mate = len(split_reads) == 1
    if first.chrom != second.chrom and key in early_realigned_splits and not needs_mate:
        if (observed := _prefilter_unspliced_sites(key, evidence, by_gene, mate_seed_exons or {})) is not None:
            return _location_category(observed)
    # A later realignment cannot invalidate the earlier strand vote. The
    # observed unspliced fallback still requires the original active split list.
    can_vote = (duplicate_mate_index is not None and evidence.strand_votes
                and not evidence.adjacent_split_evidence)
    can_observe = can_vote and not evidence.late_realign_anchors
    can_vote = can_vote and any(_arriba_splice_boundary(point, by_gene[gene])
                                for point, gene in zip((first, second), genes))

    def unspliced_category():
        # Nearby mates count towards support, but only exact seeds contribute
        # exon flags. Keep the report fallback for incomplete observations.
        seed_mask = (mate_seed_exons or {}).get(key)
        if (not can_observe or "splice-site" in sites or evidence.discordant_mates
                or (needs_mate and not (evidence.strand_exonic or seed_mask))
                or any((anchors[2], name) not in evidence.strand_votes
                       for name, anchors in evidence.split_reads.items())):
            return _location_category(sites)
        if seed_mask is None and any(
            next(_matching_discordant_mates(index, first, second, genes, 0), None) is not None
            for index in (mate_index, duplicate_mate_index, mismatch_mate_index) if index
        ):
            return _location_category(sites)
        mask = evidence.strand_exonic | (seed_mask or 0)
        observed = tuple("exonic" if mask & (1 << side) else "intronic" for side in (0, 1))
        if observed != sites and prefilter_exon_sites is not None:
            prefilter_exon_sites[key] = evidence, observed
        return _location_category(observed)

    if not (needs_mate or can_vote):
        return unspliced_category()

    def matching_names(index):
        return {name for name, _, _ in _matching_discordant_mates(
            index, first, second, genes, mate_distance, by_gene=by_gene, exact=True,
        ) if name not in split_reads}

    # Both split reads and discordant mates can vote before realignment.
    # The early support tally excludes retained duplicates, but their known
    # strand observations still vote, like the original retained mate list.
    active_mates = matching_names(mate_index) | evidence.discordant_mates.difference(split_reads)
    if needs_mate and not active_mates:
        return None
    if not can_vote:
        return unspliced_category()
    filtered_mates = matching_names(duplicate_mate_index)
    if mismatch_mate_index:
        filtered_mates.update(matching_names(mismatch_mate_index))
    filtered_mates.difference_update(active_mates)
    if filtered_mates and not active_mates:
        return _location_category(sites)
    vote_evidence = evidence
    if active_mates:
        vote_evidence = replace(evidence, discordant_mates=active_mates,
                                filtered_mate_strand_members=frozenset(filtered_mates))
    row = dict(first=first, second=second, genes=genes, evidence=vote_evidence, discordant=len(active_mates),
               has_split_fragment=True)
    confirmed = _read_confirmed_splice_flags(row, by_gene, {}, mate_strands, mate_seed_exons or {}, {})
    if confirmed is None:
        return _location_category(sites)
    if prefilter_splice_states is not None:
        prefilter_splice_states[key] = evidence, confirmed, frozenset(active_mates)
    if any(confirmed):
        return "splice"
    mask = evidence.strand_exonic | (mate_seed_exons or {}).get(key, 0)
    sites = tuple("exonic" if mask & (1 << side) else "intronic" for side in (0, 1))
    return _location_category(sites)


def _relative_context(candidates, by_gene, *, early_split_keys=(), prefilter_names=None,
                      early_mate_keys=(), merged_keys=(), mate_index=None,
                      mate_distance=ARRIBA_FALLBACK_MATE_DISTANCE, duplicate_mate_index=None,
                      prefilter_splice_states=None, mate_strands=None, mismatch_mate_index=None,
                      early_realigned_splits=(), mate_seed_exons=None, prefilter_exon_sites=None):
    if prefilter_names is None:
        prefilter_names = {}
    active = set(early_mate_keys)
    categories = Counter()
    categorized = set()
    mate_index = {} if mate_index is None else mate_index
    intragenic = Counter()
    double_splices = set()
    if prefilter_splice_states is None:
        prefilter_splice_states = {}
    split_keys = set(early_split_keys)
    genes = set()
    assembled = set()
    for key, evidence, sites, event in candidates:
        first, second, gene_a, gene_b = key
        genes.update((gene_a, gene_b))
        retained = (name for _, name in evidence.filtered_fragments or ())
        local_first = min(chain(evidence.split_reads, evidence.discordant_mates, retained), default=None)
        if local_first is not None:
            prefilter_names[key] = min(prefilter_names.get(key, local_first), local_first)
        if evidence.assembled:
            assembled.add(key)
            if evidence.seed_name is not None:
                prefilter_names[key] = evidence.seed_name
            # Post-HI support is final for this stage. Earlier seed names must
            # not resurrect zero-support candidates in the partner graph.
            splits = evidence.split_total()
            support = splits + len(evidence.discordant_mates)
            active.discard(key)
            split_keys.discard(key)
            if support and key not in merged_keys and evidence.premerge_filter is None:
                active.add(key)
            row = dict(first=first, second=second, genes=(gene_a, gene_b), evidence=evidence,
                       discordant=len(evidence.discordant_mates), has_split_fragment=evidence.has_split_fragments(),
                       raw_support=support + sum(evidence.discarded_reads.values()))
            flags = _read_confirmed_splice_flags(row, by_gene, {}, mate_strands or {}, mate_seed_exons or {}, {})
            if flags is None:
                flags = tuple(site == "splice-site" and bool(evidence.strand_exonic & (1 << i))
                              for i, site in enumerate(sites))
            prefilter_splice_states[key] = evidence, flags, frozenset(evidence.discordant_mates)
            if all(flags):
                double_splices.add(key)
            classification = tuple("splice-site" if flag else "exonic" if evidence.strand_exonic & (1 << i)
                                   else "intronic" for i, flag in enumerate(flags))
            if prefilter_exon_sites is not None:
                prefilter_exon_sites[key] = evidence, classification
            if splits:
                split_keys.add(key)
                if (key in active and support >= 2 and by_gene[gene_a] and by_gene[gene_b]
                        and (first.chrom != second.chrom or second.position - first.position > 500_000)):
                    categories[_location_category(classification)] += 1
                if (key in active and gene_a == gene_b and splits >= 2
                        and event in {"duplication", "inversion"}):
                    intragenic[event] += 1
            continue
        # Sequence realignment filters an otherwise valid split later than
        # E-value estimation in Arriba.
        if evidence.discordant_mates or evidence.split_reads or evidence.late_realign_anchors:
            active.add(key)
        if (key not in merged_keys and key not in categorized
                and (category := _relative_location_category(key, evidence, sites, by_gene, mate_index, mate_distance,
                                                             duplicate_mate_index, prefilter_splice_states,
                                                             mate_strands=mate_strands,
                                                             mismatch_mate_index=mismatch_mate_index,
                                                             early_realigned_splits=early_realigned_splits,
                                                             prefilter_exon_sites=prefilter_exon_sites,
                                                             mate_seed_exons=mate_seed_exons))):
            categories[category] += 1
            categorized.add(key)
        # Unlike the location census, the sample-wide splice ratio includes
        # proximal and already filtered fusions. A coordinate alone is not a vote.
        if (evidence.strand_votes and key not in double_splices
                and (evidence.strand_exonic | (mate_seed_exons or {}).get(key, 0)) == 3):
            state = prefilter_splice_states.get(key)
            flags = state[1] if state is not None and state[0] is evidence else None
            if flags is None and evidence.has_split_fragments():
                row = dict(first=first, second=second, genes=(gene_a, gene_b), evidence=evidence,
                           discordant=len(evidence.discordant_mates), has_split_fragment=True)
                flags = _read_confirmed_splice_flags(row, by_gene, {}, mate_strands, mate_seed_exons or {}, {})
            if flags and all(flags):
                double_splices.add(key)
        if not evidence.split_reads:
            continue
        if (gene_a == gene_b and evidence.split_total() >= 2 and key not in merged_keys
                and event in {"duplication", "inversion"}):
            intragenic[event] += 1
        split_keys.add((first, second, gene_a, gene_b))
    if sum(categories.values()) < 100 or len(categories) < 4:
        categories = {"splice": 10, "exonic": 65, "intronic": 10, "mixed": 15}
    if intragenic["duplication"] + intragenic["inversion"] < 100:
        intragenic.update(duplication=1 - intragenic["duplication"], inversion=1 - intragenic["inversion"])
    if len(double_splices) >= 100:
        same = sum(key[2] == key[3] for key in double_splices)
        different = len(double_splices) - same
        intragenic["splice_penalty"] = max(1.0, 4.0 * same / different) if different else float("inf")
    # Only merge-adjacent and multi-map decisions precede the E-value.
    active.update(set(early_split_keys) - assembled)
    active.difference_update(merged_keys)
    active.intersection_update(prefilter_names)
    partners = _relative_partner_graph(prefilter_names, active, by_gene)
    # Unannotated partners are modeled with 10,000 effective exonic bases.
    burden = {gene: 10000 / _exonic_length(by_gene[gene]) if by_gene[gene] else 1.0 for gene in genes}
    for gene, peers in partners.items():
        if gene in burden:
            burden[gene] *= max(1, sum(len(peers) >= len(partners.get(p, ())) for p in peers) - 1)
    # This sample statistic is estimated before sequence realignment.
    # Its denominator includes all annotated genes with split evidence.
    split_genes, read_through_genes = set(), set()
    for first, second, gene_a, gene_b in split_keys:
        pair = gene_a, gene_b
        if any(gene[0].startswith("intergenic:") for gene in pair):
            continue
        split_genes.update(pair)
        if _arriba_read_through(first, second):
            read_through_genes.update(pair)
    fraction = c_float(len(read_through_genes) / max(1, len(split_genes))).value
    return burden, categories, intragenic, fraction


def _flanking_gene_coordinates(bins, gene_order=None):
    # Each tile stores the full gene bounds. Take the interval from its first tile.
    starts, ends = defaultdict(list), defaultdict(list)
    for (chrom, tile), intervals in bins.items():
        for lo, hi, gene in intervals:
            if tile == lo // _BIN:
                rank = gene_order[gene] if gene_order is not None else gene[1]
                starts[chrom].append((lo, rank, gene[1]))
                ends[chrom].append((hi - 1, rank, gene[1]))

    def ordered(records):
        # Equal-distance neighbors retain the order of annotation records.
        # Consumers bisect only at (coordinate, ""), never by gene symbol.
        return [(position, name) for position, _, name in sorted(records)]

    return {chrom: (ordered(ends[chrom]), ordered(starts[chrom])) for chrom in starts}


def _reported_gene(gene, point, flanks):
    if not gene[0].startswith("intergenic:"):
        return gene[1], gene[0]
    ends, starts = flanks.get(point.chrom, ((), ()))
    position = point.position
    before = bisect_left(ends, (position, ""))
    after = bisect_left(starts, (position + 1, ""))
    flanking = []
    if before:
        nearest = ends[before - 1][0]
        same_end = bisect_left(ends, (nearest, ""))
        flanking.extend(f"{symbol}({position - nearest})" for _, symbol in ends[same_end:before])
    if after < len(starts):
        nearest = starts[after][0]
        same_start = bisect_left(starts, (nearest + 1, ""))
        flanking.extend(f"{symbol}({nearest - position})" for _, symbol in starts[after:same_start])
    return ",".join(flanking) or ".", "."


def _relative_intragenic(first, second, genes, by_gene):
    if genes[0] == genes[1]:
        return True
    # Arriba's relative-support model compares position values even across contigs.
    for point, other, gene in zip((first, second), (second, first), genes, strict=True):
        lo, hi = _gene_extent(point, by_gene[gene]) or (point.position, point.position + 1)
        if not lo - 10_000 <= other.position < hi + 10_000:
            return False
    return True


def _expected_support(first, second, genes, sites, event, count, mapped, context, by_gene, *,
                      intragenic_distance=None):
    burden, categories, intragenic, fraction = context
    # Arriba stores an IEEE single after each assignment, including
    # individual factors in the distance and location penalties.
    def single(value):
        return c_float(value).value

    multiplier = single(max(burden[gene] for gene in genes))
    # Arriba 2.4 subtracts two from an unsigned support count. For zero
    # and one the exponent wraps and the depth term falls below its floor.
    depth = max(1, mapped / 20_000_000 * 0.02 ** (count - 2)) if count >= 2 else 1
    expected = single(multiplier * depth)
    distance = max(1, second.position - first.position)
    if _relative_intragenic(first, second, genes, by_gene):
        weight = (intragenic["inversion"] if first.direction == second.direction else
                  intragenic["duplication"] if first.direction == "upstream" else 1)
        expected = single(expected * (2.0 / (intragenic["duplication"] + intragenic["inversion"])))
        expected = single(expected * weight)
        if count:
            if intragenic_distance is not None:
                distance = max(1, intragenic_distance(first, second, genes))
            expected = single(expected * ((count - 0.42) ** -2.11 * 10 ** -1.11))
            if distance < 1000:
                expected = single(expected * (max(400, distance) / 1000) ** -2)
                if distance < 400:
                    expected = single(expected * (distance / 400) ** -4.58)
        expected = single(expected * intragenic.get("splice_penalty", 1.0))
    elif count:
        expected = single(expected * ((count - 0.73) ** -2.28 * 10 ** -1.75))
        if _arriba_read_through(first, second):
            expected = single(expected * (distance / 400_000) ** -0.63)
        elif first.chrom == second.chrom and distance < 400_000:
            expected = single(expected * (distance / 400_000) ** -1.53)
    expected = single(expected * (4.0 / sum(categories.values())))
    expected = single(expected * max(categories["splice"], categories[_location_category(sites)]))
    if fraction > 0.25 and _arriba_read_through(first, second):
        expected = single(expected * (1 + ((fraction - 0.25) * 20) ** 2))
    return expected


def _genomic_sites(path: Path | None):
    pairs = defaultdict(lambda: defaultdict(list))
    if path is None:
        return {}
    for chrom_a, position_a, direction_a, chrom_b, position_b, direction_b in _read_genomic_breakends(path):
        a = _annotation_contig(chrom_a), position_a, direction_a
        b = _annotation_contig(chrom_b), position_b, direction_b
        first, second = sorted((a, b), key=lambda item: item[:2])
        pairs[first[0], second[0], first[2], second[2]][first[1]].append(second[1])
        if first[0] != second[0]:
            pairs[second[0], first[0], second[2], first[2]][second[1]].append(first[1])
    return {key: (sorted(partners), partners) for key, partners in pairs.items()}


def _genomic_lines(path):
    # Preserve explicit END and FILTER text. HTSlib would infer missing END
    # from REF and normalize short spans on plain VCF input.
    if path.suffix == ".bcf":
        with VariantFile(str(path)) as variants:
            for record in variants:
                yield str(record)
        return
    with path.open("rb") as source:
        compressed = source.read(2) == bytes((31, 139))
    opener = open_gzip if compressed else open
    with opener(path, "rt", encoding="utf-8") as stream:
        yield from stream


def _read_genomic_breakends(path):
    directions = {"-": "upstream", "+": "downstream", "upstream": "upstream", "downstream": "downstream"}
    types = {"DEL": ("downstream", "upstream"), "DUP": ("upstream", "downstream"),
             "INV": ("downstream", "downstream")}
    for line in _genomic_lines(path):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.rstrip("\r\n").split("\t")
        try:
            a, b, left, right = fields[:4]
            chrom_a, position_a = a.rsplit(":", 1)
            chrom_b, position_b = b.rsplit(":", 1)
            yield chrom_a, int(position_a) - 1, directions[left], chrom_b, int(position_b) - 1, directions[right]
            continue
        except (KeyError, ValueError):
            pass
        if len(fields) < 8 or fields[6] != "PASS":
            continue
        info = {}
        for entry in fields[7].split(";"):
            key, sep, value = entry.partition("=")
            if sep:
                info.setdefault(key, value)
        kind = info.get("SVTYPE")
        try:
            start = int(fields[1]) - 1
            if kind == "BND":
                alt = fields[4]
                match = _BREAKEND.search(alt)
                if match is None:
                    continue
                chrom, position = match.groups()[:2] if match[1] is not None else match.groups()[2:]
                yield (fields[0], start, "upstream" if match.start() == 0 else "downstream",
                       chrom, int(position) - 1, "upstream" if match[1] is not None else "downstream")
            elif kind in types:
                end = int(info["END"]) - 1
                left, right = types[kind]
                yield fields[0], start, left, fields[0], end, right
                if kind == "INV":
                    yield fields[0], start, "upstream", fields[0], end, "upstream"
        except (KeyError, ValueError):
            continue


def _genomic_window(point, models, maximum):
    bounds = _gene_extent(point, models)
    if point.direction == "upstream":
        return (bounds[0] if bounds else point.position) - maximum, point.position + 5
    return point.position - 5, (bounds[1] - 1 if bounds else point.position) + maximum


def _closest_genomic(first, second, genomic, maximum: int, genes, by_gene, *, contig_order):
    def reference_position(point):
        return contig_order.get(point.chrom, len(contig_order)), point.chrom, point.position

    flipped = reference_position(first) > reference_position(second)
    if flipped:
        first, second = second, first
        genes = genes[::-1]
    key = _annotation_contig(first.chrom), _annotation_contig(second.chrom), first.direction, second.direction
    candidates = genomic.get(key, ())
    if not candidates:
        return None
    (lo_a, hi_a), (lo_b, hi_b) = (_genomic_window(point, by_gene[gene], maximum)
                                 for point, gene in zip((first, second), genes, strict=True))
    positions, partners = candidates
    left = bisect_left(positions, lo_a)
    if first.direction == "upstream":
        # The upstream scan starts at the predecessor of lower_bound(breakpoint + 5).
        indices = range(bisect_left(positions, hi_a) - 1, left - 1, -1)
    else:
        # Arriba also walks backwards from the downstream lower bound. Only
        # the first coordinate at or above that bound can pass the window.
        indices = (left,) if left < len(positions) and positions[left] <= hi_a else ()

    def compatible(a, b):
        if first.chrom != second.chrom:
            return True
        if first.direction == "downstream" and a >= second.position:
            return False
        if second.direction == "upstream" and b <= first.position:
            return False
        itd = (first.direction == "upstream" and second.direction == "downstream" and genes[0] == genes[1]
               and second.position - first.position < 100)
        return not itd or first.position - a < 100 and b - second.position < 100

    tried = ((a, b) for a in (positions[i] for i in indices) for b in partners[a]
             if lo_b <= b <= hi_b and compatible(a, b))
    closest = min(tried, key=lambda pair: abs(pair[0] - first.position) + abs(pair[1] - second.position),
                  default=None)
    return closest[::-1] if flipped and closest is not None else closest


def _homologous(fasta, first, second, genes, by_gene, *, limit: float = 0.30, seed_windows=None):
    if genes[0] == genes[1]:
        return False
    bounds = []
    for point, gene in zip((first, second), genes, strict=True):
        transcripts = [model for model in by_gene[gene] if model.chrom == point.chrom]
        if not transcripts:
            return False
        starts, stops = zip(*(model.bounds for model in transcripts), strict=True)
        bounds.append((point.chrom, min(starts), max(stops), transcripts[0].strand))
    small, large = sorted(bounds, key=lambda value: value[2] - value[1])
    if small[0] == large[0] and small[1] < large[2] and large[1] < small[2]:
        return False
    # gene_t::length() is inclusive_end - start. The large gene limits
    # seed starts only. Its eight-base extension can cross the gene end.
    sequence = fasta.fetch(small[0], small[1], small[2] - 1).upper()
    target = fasta.fetch(large[0], large[1], large[2] + 15).upper()
    if small[3] != large[3]:
        sequence = sequence.translate(COMPLEMENT)[::-1]
    starts = (tuple(seed_windows.ranges(*large[:3])) if seed_windows is not None else None)
    return _reference_words_homologous(sequence, target, limit, starts=starts)


def _reference_words_homologous(sequence, target, limit, *, starts=None):
    threshold = c_float(c_float(limit).value * len(sequence)).value
    if len(sequence) <= 16 or len(target) < 16:
        return False
    complete = starts is None or len(starts) == 1 and starts[0][0] == 0 and starts[0][1] >= len(target) - 15
    if (complete and threshold > 0 and homologous_by_sampled_words is not None
            and sequence.isascii() and target.isascii()):
        query_bytes, target_bytes = sequence.encode("ascii"), target.encode("ascii")
        if not query_bytes.translate(None, b"ACGT") and not target_bytes.translate(None, b"ACGT"):
            query = np.frombuffer(query_bytes.translate(_HOMOLOGY_BASE_CODES), dtype=np.uint8)
            subject = np.frombuffer(target_bytes.translate(_HOMOLOGY_BASE_CODES), dtype=np.uint8)
            return bool(homologous_by_sampled_words(query, subject, threshold))
    # Normalize only the indexed eight bases. The extension is a literal
    # comparison, and a masked base suppresses a seed only at its origin.
    query = re.sub("[^ACGT]", "A", sequence)
    wanted = Counter((query[i:i + 8], sequence[i + 8:i + 16]) for i in range(0, len(sequence) - 16, 8))
    subject = re.sub("[^ACGT]", "A", target)
    matched = 0
    origins = (range(len(target) - 15) if complete else
               (i for lo, hi in starts for i in range(lo, min(hi, len(target) - 15))))
    for i in origins:
        if target[i] == "N":
            continue
        copies = wanted.pop((subject[i:i + 8], target[i + 8:i + 16]), 0)
        if copies:
            matched += copies * 8
            if matched >= threshold:
                return True
    return False


def _filter_intergenic_homologs(events, rejections, fasta, by_gene, flanks, limit, seed_windows=None):
    """Check direct homology against the observed intergenic region for surviving calls."""
    active = []
    points = defaultdict(set)
    for row in events:
        if row["reason"] != ".":
            continue
        gene_a, gene_b = row["genes"]
        intergenic_a = gene_a[0].startswith("intergenic:")
        intergenic_b = gene_b[0].startswith("intergenic:")
        if intergenic_a == intergenic_b:
            continue
        if intergenic_a:
            point, partner, gene = row["first"], row["second"], gene_b
        else:
            point, partner, gene = row["second"], row["first"], gene_a
        models = [model for model in by_gene[gene] if model.chrom == partner.chrom]
        if models:
            points[point.chrom].add(point.position)
            active.append((row, point, partner, models, gene_a if intergenic_a else gene_b))
    if not active:
        return
    for rows in (events, rejections):
        for row in rows:
            for point, gene in zip((row["first"], row["second"]), row["genes"], strict=True):
                if point.chrom in points and gene[0].startswith("intergenic:"):
                    points[point.chrom].add(point.position)
    clusters = _cluster_intergenic_positions(points, flanks)
    stops = defaultdict(int)
    for (_, position), cluster in clusters.items():
        stops[cluster] = max(stops[cluster], position + 1)
    reference_lengths = dict(zip(fasta.references, fasta.lengths, strict=True))
    dummy_bounds = getattr(getattr(by_gene, "gene_index", None), "intergenic_bounds", {})
    for row, point, partner, models, dummy in active:
        cluster = clusters[point.chrom, point.position]
        lo, hi = dummy_bounds.get(dummy, (cluster[1], stops[cluster]))
        first = point.chrom, lo, hi, "+"
        start = min(model.bounds[0] for model in models)
        stop = max(model.bounds[1] for model in models)
        second = partner.chrom, start, stop, models[0].strand
        small, large = sorted((first, second), key=lambda bound: bound[2] - bound[1])
        if small[0] == large[0] and max(small[1], large[1]) < min(small[2], large[2]):
            continue
        sequence = fasta.fetch(small[0], small[1], small[2] - 1).upper()
        if len(sequence) <= 16:
            continue
        if small[3] != large[3]:
            sequence = sequence.translate(COMPLEMENT)[::-1]
        extension = min(reference_lengths[large[0]], large[2] + 15)
        target = fasta.fetch(large[0], large[1], extension).upper()
        starts = tuple(seed_windows.ranges(*large[:3])) if seed_windows is not None else None
        if _reference_words_homologous(sequence, target, limit, starts=starts):
            row["reason"] = "homologs"


def _filter_homologous_candidates(events, fasta, by_gene, limit, seed_windows=None):
    @lru_cache(maxsize=65536)
    def homologous(a, b, point_a, point_b):
        return a != b and _homologous(fasta, point_a, point_b, (a, b), by_gene, limit=limit,
                                      seed_windows=seed_windows)

    active = [row for row in events if row["reason"] == "."]
    if active and all("map_position" in row for row in events):
        active.sort(key=lambda row: row["map_position"], reverse=True)
    elif active and all(row.get("evidence") is not None and row["evidence"].seed_name for row in events):
        by_key = {(row["first"], row["second"], *row["genes"]): row for row in events}
        order, _ = _active_key_order({key: row["evidence"].seed_name for key, row in by_key.items()}, by_gene)
        # filter_homologs pushes each surviving candidate to the front.
        active = [by_key[key] for key in reversed(list(order)) if by_key[key]["reason"] == "."]
    indices = defaultdict(set)
    for i, row in enumerate(active):
        for gene in row["genes"]:
            indices[gene].add(i)

    def priority(row):
        anchors = sum(count > 0 for count in (*row["split"], row["discordant"]))
        return -anchors, -row["support"], c_float(row["expected"]).value

    for i, row in enumerate(active):
        if row["reason"] != ".":
            continue
        first, second = row["first"], row["second"]
        a, b = row["genes"]
        if homologous(a, b, first, second):
            row["reason"] = "homologs"
            continue
        # Compare in traversal order. An earlier contender may lose to a
        # later one; a global rank sort changes non-transitive competitions.
        for j in sorted(indices[a] | indices[b]):
            if j <= i or active[j]["reason"] != ".":
                continue
            other = active[j]
            x, y = other["genes"]
            left, right = other["first"], other["second"]
            if a == x and second.position != right.position:
                partners = b, y, second, right
            elif a == y and second.position != left.position:
                partners = b, x, second, left
            elif b == x and first.position != right.position:
                partners = a, y, first, right
            elif b == y and first.position != left.position:
                partners = a, x, first, left
            else:
                continue
            if homologous(*partners):
                if priority(row) <= priority(other):
                    other["reason"] = "homologs"
                else:
                    row["reason"] = "homologs"
                    break


def _normal_coverage(bam: Path, breakpoints, endpoint_windows, *, readthrough_names=(), readthrough_endpoints=None):
    wanted = defaultdict(set)
    for point in breakpoints:
        wanted[point.chrom].add(point.position)
    if not wanted:
        return Counter(), set()
    positions = {chrom: sorted(values) for chrom, values in wanted.items()}
    counts = Counter()
    endpoints = set()
    pending_mates = defaultdict(set)
    with AlignmentFile(str(bam), "rb") as source:
        references = {ref_id: (chrom, positions[chrom]) for ref_id, chrom in enumerate(source.references)
                      if chrom in positions}
        for read in source.fetch(until_eof=True):
            flag = read.flag
            if flag & _COVERAGE_SKIP_FLAGS or (entry := references.get(read.reference_id)) is None or read.has_tag("SA"):
                continue
            chrom, sites = entry
            start, stop = read.reference_start, read.reference_end
            requested_starts, requested_ends = endpoint_windows.get(chrom, ((), ()))
            paired, reverse = flag & 1, flag & 16
            if requested_starts or requested_ends:
                cigar = read.cigartuples
                leading_clip = cigar and cigar[0][0] == 4
                trailing_clip = cigar and cigar[-1][0] == 4
                can_count_start = not leading_clip and (not paired or not reverse)
                can_count_end = not trailing_clip and (not paired or reverse)
                eligible = ((not paired and not (leading_clip or trailing_clip))
                            or (flag & 2 and not (trailing_clip if reverse else leading_clip)))
            else:
                eligible = False
            if eligible:
                if can_count_start:
                    window = start // _COVERAGE_WINDOW
                    if window in requested_starts:
                        value = chrom, "upstream", window
                        endpoints.add(value)
                        if readthrough_endpoints is not None and read.query_name not in readthrough_names:
                            if paired:
                                pending_mates[_mate_key(read, counterpart=True)].add(value)
                            else:
                                readthrough_endpoints.add(value)
                if can_count_end and stop is not None:
                    window = (stop - 1) // _COVERAGE_WINDOW
                    if window in requested_ends:
                        value = chrom, "downstream", window
                        endpoints.add(value)
                        if readthrough_endpoints is not None and read.query_name not in readthrough_names:
                            if paired:
                                pending_mates[_mate_key(read, counterpart=True)].add(value)
                            else:
                                readthrough_endpoints.add(value)
            left = bisect_left(sites, start - 10)
            if stop is None or left == len(sites) or sites[left] > stop + 9:
                continue
            covered = set()
            for block_start, block_stop in read.get_blocks():
                left, right = bisect_left(sites, block_start - 10), bisect_right(sites, block_stop + 9)
                covered.update(sites[left:right])
            counts.update((chrom, position) for position in covered)
        if pending_mates:
            # Arriba collates proper pairs before recording an endpoint. A BAM slice
            # may contain only one mate, which is not evidence of a complete fragment.
            for read in source.fetch(until_eof=True, multiple_iterators=True):
                if (not read.is_proper_pair or read.is_unmapped or read.is_secondary or read.is_supplementary
                        or read.is_duplicate or read.is_qcfail or read.has_tag("SA")):
                    continue
                if values := pending_mates.pop(_mate_key(read), None):
                    readthrough_endpoints.update(values)
                    if not pending_mates:
                        break
    return counts, endpoints


def _terminal_exon(point, transcripts):
    return any(tx.chrom == point.chrom and any(start <= point.position < stop for start, stop
               in (tx.exons[0], tx.exons[-1])) for tx in transcripts)


def _coverage_windows(point, anchor, *, has_split=None):
    scan, window = max(200, anchor), _COVERAGE_WINDOW
    if has_split is None:
        has_split = bool(anchor)
    slack = 0 if has_split else 200
    # C++ integer division truncates toward zero. A negative initial window
    # causes an immediate out-of-bounds return, not a scan from window zero.
    if point.direction == "upstream":
        begin = int((point.position - slack) / window) + 1
        end = (point.position + scan) // window + 1
    else:
        begin = int((point.position - scan) / window)
        end = (point.position + slack) // window
    return range(begin, end) if begin >= 0 else range(0)


def _gene_extent(point, transcripts):
    if isinstance(transcripts, _ExonModels) and transcripts.extent is not None:
        chrom, extent = transcripts.extent
        if chrom == point.chrom:
            return extent
    bounds = [tx.bounds for tx in transcripts if tx.chrom == point.chrom]
    extent = (min(a for a, _ in bounds), max(b for _, b in bounds)) if bounds else None
    if isinstance(transcripts, _ExonModels):
        transcripts.extent = point.chrom, extent
    return extent


def _both_breakpoints_overlap_genes(first, second, genes, by_gene):
    return first.chrom == second.chrom and all(
        (bounds := _gene_extent(point, by_gene[gene])) and bounds[0] <= first.position <= second.position < bounds[1]
        for point, gene in zip((first, second), genes, strict=True)
    )


def _intronic_fraction(point, models):
    """Count gaps up to each exon, without extending past the last annotated exon."""
    bounds = _gene_extent(point, models)
    if bounds is None:
        return 0.0
    start, stop = bounds
    previous = start
    intronic = 0
    for lo, hi in sorted({exon for tx in models if tx.chrom == point.chrom for exon in tx.exons}):
        if previous < lo:
            intronic += lo - previous
        if previous < hi - 1:
            previous = hi
    return c_float(c_float(intronic).value / c_float(stop - start).value).value if stop > start else 0.0


def _end_to_end(first, second, genes, sites, by_gene, split, discordant, *, read_through, viral):
    if first.chrom in viral or second.chrom in viral:
        return False
    if not read_through and genes[0] != genes[1] and "splice-site" in sites:
        return False
    points = first, second
    overlaps = _breakpoint_in_partner_gene(first, second, *genes, by_gene)
    if not (min(split) + discordant == 0 or sum(split) == 0 or overlaps and min(split) == 0):
        return False
    compatible = all(not by_gene[gene] or any(
        tx.chrom == point.chrom and tx.reverse == (point.direction == "downstream") for tx in by_gene[gene]
    ) for point, gene in zip(points, genes, strict=True))
    if not compatible:
        return False
    if discordant < 10 or first.chrom == second.chrom and abs(second.position - first.position) < 1_000_000:
        return True
    return (set(sites) <= {"exonic", "splice-site"}
            and all(_intronic_fraction(point, by_gene[gene]) > c_float(0.66).value
                    for point, gene in zip(points, genes, strict=True)))


def _marginal_read_through(row, by_gene):
    first, second = row["first"], row["second"]
    if not _arriba_read_through(first, second):
        return False
    minimum = c_float(c_float(0.07).value * max(row["confidence_cover"])).value
    if row["support"] >= minimum:
        return False
    # The original uses an if/else-if chain. Prefer the donor, then the
    # acceptor. Only the first annotated matching arm sets a position.
    left, right = (by_gene[gene] for gene in row["genes"])
    reverse_left = _strand_reverse(left, first.chrom)
    reverse_right = _strand_reverse(right, second.chrom)
    if reverse_left is False or (reverse_right is not True and reverse_left is True):
        lo, hi = _gene_extent(first, left)
        offset = first.position - lo
    elif reverse_right is not None:
        lo, hi = _gene_extent(second, right)
        offset = hi - 1 - second.position
    else:
        return False
    return offset > c_float(1 - c_float(0.01).value).value * (hi - 1 - lo)


def _below_minimum_support(first, second, genes, by_gene, split, mates, minimum):
    splits = sum(split)
    return (splits + mates < minimum or
            splits < minimum and _breakpoint_in_partner_gene(first, second, *genes, by_gene))


def _in_vitro_event(row, bins, counts, threshold, pair_counts, clipped_ends, spliced):
    points = row["first"], row["second"]
    genes = row["genes"]
    highest = tuple(max((gene, *_genes(bins, point.chrom, point.position)),
                        key=lambda item: counts.get(item, 0))
                    for gene, point in zip(genes, points, strict=True))
    expression = tuple(counts.get(gene, 0) for gene in highest)
    if sum(expression) <= threshold:
        return False
    evidence = row["evidence"]
    clipped = rt_clipped_count(points, evidence.discordant_mates, clipped_ends)
    sites = row.get("prefilter_sites") or row["sites"]
    exonic = tuple(bool(evidence.strand_exonic & (1 << i)) if evidence.assembled or evidence.strand_exonic
                   else site in {"exonic", "splice-site"} for i, site in enumerate(sites))
    return rt_artifact(expression, threshold, sum(row["split"]), row["discordant"], clipped,
                       row["confidence_cover"], exonic, spliced, max(pair_counts[genes], pair_counts[highest]))


def _rt_splice_flags(reason, observed):
    """Only confirmed splice sites can reopen a previously discarded event."""
    if reason in {"min_support", "relative_support", "homopolymer"}:
        if not observed or not any(observed):
            return None
    # fusions.cpp tests strand ambiguity before promoter-based inference.
    return observed or (False, False)


def _defer_before_selection(row):
    """Active candidates compete before WGS gating and the subsequent late filters."""
    if row["reason"] in {"blacklist", "short_anchor", "end_to_end", "no_coverage"}:
        row["late_readthrough_filter"] = row.get("late_readthrough_filter") or row["reason"]
        row["reason"] = "."


def _prescreen_event(first, second, genes, sites, event, split, discordant, by_gene, *, disabled, near_ends, viral):
    both_spliced = sites == ("splice-site", "splice-site")
    if ("end_to_end" not in disabled and _end_to_end(first, second, genes, sites, by_gene, split, discordant,
                                                    read_through=event == "read-through", viral=viral)):
        return "end_to_end"
    needs_coverage = (not both_spliced if event == "read-through"
                      else "splice-site" not in sites and not (sum(split) and min(split) + discordant))
    if "no_coverage" not in disabled and needs_coverage and not all(near_ends):
        return "no_coverage"
    return None


def _spliced_recovery_votes(row, chimeric_counts, expression_threshold, has_long_exon, multimappers,
                            *, splice_flags=None):
    both_spliced = (row.get("splice_orientation_compatible", True)
                    and all(row["confidence_spliced"] if splice_flags is None else splice_flags))
    if any(chimeric_counts.get(gene, 0) > expression_threshold for gene in row["genes"]):
        return int(both_spliced and row["discordant"] <= sum(row["split"]))

    if not both_spliced:
        # The reference consumes the adjacent 20-base coverage windows as unsigned values.
        coverage = sum(row["confidence_cover"]) & 0xffffffff
        if coverage > row["support"] * 1000 or any(has_long_exon(row[end]) for end in ("first", "second")):
            return 0

    evidence = row["evidence"]
    active_splits = evidence.split_reads.keys()
    raw_count = row["raw_support"]
    if evidence.count_only_splits or (
        evidence.adjacent_split_evidence and not _short_itd(row["first"], row["second"], *row["genes"])
    ):
        # Merging ordinary neighboring calls increases split counts while their
        # raw read lists remain attached to the original breakpoints.
        active_splits = active_splits - (evidence.count_only_splits or evidence.merged_split_names or ())
        raw_count -= len(evidence.split_reads) - len(active_splits)
    if evidence.physical_support is not None:
        raw_count = evidence.physical_support
    active_multi = discarded_multi = 0
    if multimappers:
        active_mates = evidence.discordant_mates.difference(evidence.split_reads)
        active_multi = sum(original_qname(name) in multimappers for name in active_splits) + sum(
            original_qname(name) in multimappers for name in active_mates)
        filtered = evidence.filtered_fragments or ()
        discarded_multi = sum(original_qname(name) in multimappers
                              and name not in (active_mates if side == 2 else active_splits)
                              for side, name in filtered)
        discarded_multi += sum(original_qname(name) in multimappers and (2, name) not in filtered
                               and name not in active_mates
                               for name in evidence.filtered_mate_strand_members or ())
    multi_count = max(active_multi + discarded_multi, evidence.physical_multihits)
    if 2 * multi_count >= raw_count:
        return 0
    return max(1, len(active_splits) + row["discordant"] - active_multi)


def _recover_both_spliced(candidates, count_votes, *, strand_splice_flags=None):
    def both_spliced(row):
        observed = strand_splice_flags(row) if strand_splice_flags is not None else None
        return (row.get("splice_orientation_compatible", True)
                and all(row["confidence_spliced"] if observed is None else observed))

    def read_through(row):
        return _arriba_read_through(row["first"], row["second"])

    eligible = {".", "in_vitro", "intronic", "relative_support", "min_support"}
    rescuable = {"in_vitro", "relative_support", "min_support"}
    by_orientation = defaultdict(list)
    for row in candidates:
        if (row["reason"] in eligible
                or row["reason"] == "inconsistently_clipped" and both_spliced(row)):
            votes = count_votes(row)
            if votes:
                by_orientation[_orientation_key(row)].append((row, votes))

    rescued = []
    for row in candidates:
        if (row["reason"] not in rescuable or not both_spliced(row)
                or read_through(row) or row["crosses_gene_boundary"] or row["genes"][0] == row["genes"][1]):
            continue
        orientation = _orientation_key(row)
        reciprocal = tuple((chrom, "upstream" if direction == "downstream" else "downstream")
                           for chrom, direction in orientation)
        votes = sum(count for _, count in by_orientation[orientation])
        votes += sum(count for peer, count in by_orientation[reciprocal]
                     if not read_through(peer) and (both_spliced(peer) or all(
                         (row[side].direction == "downstream") != (row[side].position > peer[side].position)
                         for side in ("first", "second"))))
        if votes >= 2:
            rescued.append(row)
    return rescued


def _breakpoint_orientation(first, second):
    return (first.chrom, first.direction), (second.chrom, second.direction)


def _orientation_key(row):
    return _breakpoint_orientation(row["first"], row["second"])


def _select_best_mate_rejections(alternatives, split_winners, preblacklist_duplicates=None):
    for row in alternatives:
        if row["reason"] != ".":
            continue
        key = row["first"], row["second"], *row["genes"]
        duplicates = (preblacklist_duplicates or {}).get(key)
        if not duplicates and (row["genes"], _orientation_key(row)) not in split_winners:
            continue
        # select_best.cpp changes only the fusion filter. A simultaneous split
        # winner must not consume the record before its read filters are attached.
        if duplicates:
            row["raw_support"] += len(duplicates)
            row["evidence"].discarded_reads["duplicates"] += len(duplicates)
            row["evidence"].record_duplicate_mates(duplicates)
            row["evidence"].filtered_mate_strand_members = frozenset(duplicates)
        row["reason"] = "select_best"
        yield row


def _select_best_breakpoints(candidates):
    def evidence_rank(row):
        split_sides = sum(bool(count) for count in row["split"])
        evidence = 3 if split_sides == 2 else 2 if split_sides and row["discordant"] else split_sides
        return evidence, row["support"]

    def preferred(row, current):
        rank, best_rank = evidence_rank(row), evidence_rank(current)
        if rank != best_rank:
            return rank > best_rank
        sites = {"exonic", "splice-site"}
        exonic = tuple(site in sites for site in (row.get("prefilter_sites") or row["sites"]))
        best_exonic = tuple(site in sites for site in (current.get("prefilter_sites") or current["sites"]))
        if exonic != best_exonic:
            # Arriba compares the two sides individually in candidate visitation order.
            return any(new and not best for new, best in zip(exonic, best_exonic, strict=True))
        # The reference's first arm can be the lexical second chromosome.
        sides = ("second", "first") if row.get("genomic_swapped") else ("first", "second")
        for side in sides:
            point, best = row[side], current[side]
            if point.position != best.position:
                return point.position > best.position if point.direction == "downstream" else point.position < best.position
        return False

    winners = {}
    for row in candidates:
        if row["reason"] != ".":
            continue
        orientation = _orientation_key(row)
        current = winners.get(orientation)
        if current is None or preferred(row, current):
            winners[orientation] = row
    for row in candidates:
        if row["reason"] == "." and winners[_orientation_key(row)] is not row:
            row["reason"] = "select_best"


def _cluster_intergenic_positions(points, flanks):
    cluster_at = {}
    for chrom, positions in points.items():
        ends, starts = flanks.get(chrom, ((), ()))
        previous = None
        for position in sorted(positions):
            if (previous is None or position - previous > 10_000
                    or bisect_left(ends, (previous, "")) != bisect_left(ends, (position + 1, ""))
                    or bisect_left(starts, (previous + 1, "")) != bisect_left(starts, (position + 2, ""))):
                cluster_start = position
            cluster_at[chrom, position] = chrom, cluster_start
            previous = position
    return cluster_at


def _region_key(point, gene, fallback):
    # A removed bridging fragment must not split an established 10 kb region.
    if gene[0].startswith("intergenic:") and ":at:" not in gene[0]:
        return fallback.get((point.chrom, point.position), gene)
    return gene


def _breakpoint_selection_groups(events, flanks):
    """Use the shared intergenic region as the dummy gene during breakpoint selection."""
    points = defaultdict(set)
    for row in events:
        for point, gene in zip((row["first"], row["second"]), row["genes"], strict=True):
            if gene[0].startswith("intergenic:"):
                points[point.chrom].add(point.position)
    cluster_at = _cluster_intergenic_positions(points, flanks)
    groups = defaultdict(list)
    for row in events:
        group = tuple(_region_key(point, gene, cluster_at)
                      for point, gene in zip((row["first"], row["second"]), row["genes"], strict=True))
        groups[group].append(row)
    return groups


def _intergenic_mate_families(candidates, flanks):
    """Match split-supported alternatives that share an annotated breakend and intergenic region."""
    points = defaultdict(set)
    comparable = []
    for key, evidence in candidates.items():
        if not evidence.split_reads:
            continue
        first, second, gene_a, gene_b = key
        intergenic_a = gene_a[0].startswith("intergenic:")
        intergenic_b = gene_b[0].startswith("intergenic:")
        if intergenic_a == intergenic_b:
            continue
        point, partner, partner_gene = (first, second, gene_b) if intergenic_a else (second, first, gene_a)
        points[point.chrom].add(point.position)
        comparable.append((key, point, partner, partner_gene, intergenic_a))
    clusters = _cluster_intergenic_positions(points, flanks)
    groups = defaultdict(list)
    for key, point, partner, partner_gene, intergenic_a in comparable:
        dummy = _region_key(point, key[2 if intergenic_a else 3], clusters)
        group = partner, partner_gene, intergenic_a, point.direction, dummy
        groups[group].append(key)
    families = {}
    for keys in groups.values():
        genes = sorted({key[2:] for key in keys})
        if len(genes) > 1:
            families.update((key, genes) for key in keys)
    return families


def _arriba_splice_boundary(point, models):
    return _alignment_splice_boundary(point.chrom, point.position, point.direction, models)


def _read_confirmed_splice_flags(row, by_gene, contig_order, mate_strands, mate_seed_exons, mate_ballots):
    """Use the pre-promoter strand vote to determine whether each breakend is spliced."""
    original_split = row["evidence"].seed_has_split
    if not (row["has_split_fragment"] if original_split is None else original_split):
        return False, False
    audit = {}
    labels = _published_strand_labels(row, by_gene, contig_order, False, mate_strands, audit=audit,
                                      mate_seed_exons=mate_seed_exons, mate_ballots=mate_ballots)
    if audit["strand_evidence"] == "incomplete":
        return None
    if audit["strand_evidence"] != "read_vote":
        return False, False

    first, second = row["first"], row["second"]
    seed = (first, second, *row["genes"])
    exonic = row["evidence"].strand_exonic | mate_seed_exons.get(seed, 0)
    flags = []
    for side, (point, gene, strand) in enumerate(zip((first, second), row["genes"], labels, strict=True)):
        models = by_gene[gene]
        flags.append(bool(exonic & (1 << side) and strand in {"+/+", "-/-"}
                          and _arriba_splice_boundary(point, models)))
    return tuple(flags)


def _filter_deferred_split_mismappers(pending, max_fraction):
    for row, realigned in pending:
        if row["reason"] != ".":
            continue
        row["evidence"] = realigned
        row["split"] = tuple(sum(side == i for _, _, side in realigned.split_reads.values()) for i in (0, 1))
        row["support"] = len(realigned.split_reads) + row["discordant"]
        mismappers = realigned.discarded_reads["mismappers"]
        if mismappers and mismappers >= floor(max_fraction * (mismappers + row["support"])):
            row["reason"] = "mismappers"


def _recover_genomic_support(events):
    recoverable = {"end_to_end", "intronic", "mismappers", "no_coverage", "in_vitro", "relative_support"}
    for row in events:
        if row["reason"] in recoverable and row["genomic"] is not None:
            row["reason"], row["recovered"] = ".", "genomic_support"


def _recover_many_spliced(candidates, minimum, splice_flags):
    """Rescue splice-supported calls when enough distinct breakpoint bins link the genes."""
    if len(candidates) < minimum:
        return
    allowed = {".", "inconsistently_clipped", "relative_support", "min_support", "select_best"}
    eligible = []
    bins = set()
    for row in candidates:
        first, second = row["first"], row["second"]
        if (row["reason"] not in allowed or row["genes"][0] == row["genes"][1]
                or row.get("crosses_gene_boundary", row["overlapping_genes"])
                or _arriba_read_through(first, second)):
            continue
        observed = splice_flags(row) if splice_flags is not None else None
        if observed is None:
            observed = row.get("confidence_spliced")
        spliced = any(observed) if observed is not None else "splice-site" in row["sites"]
        if spliced:
            eligible.append(row)
            bins.add((first.position // 10, second.position // 10))
    if len(bins) >= minimum:
        for row in eligible:
            if row["reason"] != ".":
                row["reason"], row["recovered"] = ".", "many_spliced"


def _retain_isoforms(events, min_spliced, disabled, *, genomic_filter_viral=None, split_winners=None,
                     spliced_vote=None, isoform_splice_flags=None, genomic_available=False, late_filters=None,
                     selection_flanks=None, by_gene=None, rejected_peers=(), selection_peers=None):
    """Select main breakpoints and recover evidence for splice isoforms."""
    grouped = defaultdict(list)
    for row in events:
        grouped[row["genes"]].append(row)
    if "spliced" not in disabled:
        rescued = [row for candidates in grouped.values()
                   for row in _recover_both_spliced(candidates, spliced_vote, strand_splice_flags=isoform_splice_flags)]
        counts = Counter(row["support"] for row in rescued)
        total, threshold = 0, 1
        for support in sorted(counts, reverse=True):
            total += counts[support]
            if total >= 200:
                threshold = support + 1
                break
        for row in rescued:
            proximal = row["first"].chrom == row["second"].chrom and row["distance"] < 1_000_000
            if row["support"] >= threshold + proximal:
                row["reason"], row["recovered"] = ".", "spliced"

    exclude_isoforms = {"merge_adjacent", "blacklist", "end_to_end", "duplicates"}
    if "select_best" not in disabled:
        selection_groups = grouped if selection_flanks is None else _breakpoint_selection_groups(events, selection_flanks)
        for candidates in selection_groups.values():
            _select_best_breakpoints(candidates)
        if split_winners is not None:
            split_winners.update((row["genes"], _orientation_key(row)) for row in events
                                 if row["reason"] == "." and any(row["split"]))

    if by_gene is not None and "marginal_read_through" not in disabled:
        for row in events:
            if row["reason"] == "." and _marginal_read_through(row, by_gene):
                row["reason"] = "marginal_read_through"

    for candidates in grouped.values():
        if "many_spliced" not in disabled:
            _recover_many_spliced(candidates, min_spliced, isoform_splice_flags)

    peers = selection_peers() if selection_peers is not None else ()
    if genomic_filter_viral is not None:
        # The WGS pass must see one common confidence snapshot. In particular
        # a mate-only winner must not be evaluated on a singleton list.
        snapshot = [*events, *peers] if peers else events
        if rejected_peers:
            filter_fusions_without_genomic_support(snapshot, genomic_filter_viral, rejected_peers=rejected_peers)
        else:
            filter_fusions_without_genomic_support(snapshot, genomic_filter_viral)

    for row in events:
        # Recovery can clear a filter that was applied before blacklist
        # evaluation. Recheck the match after recovery and the WGS gate.
        if row.get("blacklist_match") and (row["reason"] == "." or row.get("genomic") is not None):
            row["reason"] = "blacklist"
        elif (reason := row.get("late_readthrough_filter")):
            if row["reason"] == "." or (reason == "blacklist" and row.get("genomic") is not None):
                row["reason"] = reason
    if late_filters is not None:
        late_filters(events)

    recover_genomic = genomic_available and "genomic_support" not in disabled
    if recover_genomic:
        _recover_genomic_support(events)
    if "select_best" not in disabled and (recover_genomic or "many_spliced" not in disabled):
        for candidates in selection_groups.values():
            _select_best_breakpoints(candidates)

    for candidates in grouped.values():
        if "isoforms" in disabled or candidates[0]["genes"][0] == candidates[0]["genes"][1]:
            continue
        # The source stores one representative per direction pair, replacing
        # it on each visit. Rescued isoforms cannot seed further rescues.
        directions = {_orientation_key(row): row for row in candidates if row["reason"] == "."}
        for row in candidates:
            if row["reason"] == "." or row["reason"] in exclude_isoforms:
                continue
            other = directions.get(_orientation_key(row))
            if other is None or all(abs(row[side].position - other[side].position) <= 2
                                    for side in ("first", "second")):
                continue
            spliced = isoform_splice_flags(row) if isoform_splice_flags is not None else None
            # A missing native ballot is different from a complete but ambiguous vote.
            row["isoform_splice_flags"] = spliced
            both_spliced = all(spliced) if spliced is not None else row["sites"] == ("splice-site", "splice-site")
            if both_spliced:
                row["reason"], row["recovered"] = ".", "isoforms"


def _discard_small_tandem_hairpins(evidence):
    if evidence.overlapping_tandem_reads and len(evidence.split_reads) < 10:
        # Arriba does not restore overlapping ITD reads below its minimum of ten split reads.
        discarded_tandem = evidence.split_reads.keys() & evidence.overlapping_tandem_reads
        for name in discarded_tandem:
            evidence.retain_filtered_fragment(evidence.split_reads[name][2], name)
            del evidence.split_reads[name]
            del evidence.anchor_spans[name]
        evidence.discarded_reads["hairpin"] += len(discarded_tandem)


def write_fusion_breakpoints(bam: Path, gtf: Path, reference: Path, accepted: Path, discarded: Path,
                             proteins: Path, *, min_mapq: int = 0, min_support: int = 2, min_anchor: int = 23,
                             mate_distance: int = ARRIBA_FALLBACK_MATE_DISTANCE,
                             blacklist: Path | None = None,
                             fill_sequence_gaps: bool = False,
                             tags: Path | None = None, protein_domains: Path | None = None,
                             known_fusions: Path | None = None, genomic_sv: Path | None = None,
                             max_expected: float = 0.3, min_spliced_events: int = 4, require_genomic_support: bool = False,
                             interesting_contigs: tuple[str, ...] | str | None = None,
                             viral_contigs: tuple[str, ...] | str | None = None, top_viral_contigs: int = 5,
                             viral_covered_fraction: float = 0.05, disabled_filters: tuple[str, ...] | str | None = None,
                             genomic_distance: int = 100_000, exonic_fraction: float = 0.33,
                             mismatch_pvalue: float = 0.01, external_duplicate_marking: bool = False,
                             max_homolog_identity: float = 0.30, max_mismapper_fraction: float = 0.8,
                             parallel_scan: bool = False, annotation_cache: Path | None = None,
                             strandedness: str = "auto", gtf_features: str | None = None,
                             gene_set_order: Path | None = None) -> None:
    """Write filtered breakpoint evidence and translated coding products."""
    # Reading a tiny BAM in the main process is cheaper than starting workers
    # and copying the gene index to them. The scans use the same independent streams.
    parallel_scan = parallel_scan and Path(bam).stat().st_size > _PARALLEL_FUSION_SCAN_MIN_BAM_BYTES
    for label, value, minimum in (("min_support", min_support, 0), ("min_anchor", min_anchor, 0),
                                  ("genomic_distance", genomic_distance, 0), ("mate_distance", mate_distance, 1),
                                  ("min_spliced_events", min_spliced_events, 0)):
        if type(value) is not int or not minimum <= value <= 2_147_483_647:
            raise ValueError(f"Arriba {label} must be an integer between {minimum} and 2147483647")
    # validate_float receives single precision values from strtof before
    # applying inclusive bounds, including the zero lower bound of -E.
    max_expected, exonic_fraction, mismatch_pvalue, max_homolog_identity, max_mismapper_fraction = (
        c_float(value).value for value in (max_expected, exonic_fraction, mismatch_pvalue,
                                           max_homolog_identity, max_mismapper_fraction))
    if not 0 <= max_expected < float("inf") or not 0 <= exonic_fraction <= 1:
        raise ValueError("Invalid Arriba expected fusion cutoff or exonic fraction")
    disabled = _disabled_filters(disabled_filters)
    interesting = () if "uninteresting_contigs" in disabled else contig_patterns(interesting_contigs)
    with AlignmentFile(str(bam), "rb") as header, FastaFile(str(reference)) as raw_reference:
        bam_names = tuple(header.references)
        annotation_reference = _FusionReference(raw_reference, bam_names)
        lengths = dict(zip(annotation_reference.references, annotation_reference.lengths, strict=True))
        if len(lengths) >= 65535:
            raise ValueError("Too many Arriba reference contigs")
    assembly_lengths = {chrom: length for chrom, length in lengths.items()
                        if length and (not interesting or contig_matches(chrom, interesting))}
    bins, by_gene = cached_gene_annotation(
        gtf, annotation_cache, lambda path: _gene_bins(transcript_models(path, features=gtf_features, lengths=assembly_lengths)),
        context=(gtf_features, tuple(assembly_lengths.items())),
    )
    # The original loads assembly, then GTF, then BAM. Check the union
    # before collecting evidence, while ignoring non-selected references.
    contig_ids = {_annotation_contig(name) for name in lengths}
    for name in sorted({chrom for chrom, _ in bins}.union(bam_names)):
        contig_ids.add(_annotation_contig(name))
        if (not interesting or contig_matches(name, interesting)) and name not in assembly_lengths:
            raise ValueError(f"Could not find sequence of contig '{name}' in Arriba reference")
    if len(contig_ids) >= 65535:
        raise ValueError("Too many Arriba reference contigs")
    by_gene = _Annotation(by_gene, bins, lengths)
    if gene_set_order is not None:
        by_gene.gene_set_order = load_gene_set_order(gene_set_order, gtf, reference, len(by_gene.gene_order))
    for chrom in bam_names:
        by_gene.contig_order.setdefault(chrom, len(by_gene.contig_order))
    optional = None
    if tags is not None or protein_domains is not None:
        optional = OptionalFusionAnnotations(tags, protein_domains, by_gene, tuple(lengths))
    if not 0 <= mismatch_pvalue <= 1:
        raise ValueError("Arriba mismatch p-value must be between zero and one")
    if not 0 <= max_homolog_identity <= 1:
        raise ValueError("Arriba homolog identity must be between zero and one")
    if not 0 <= max_mismapper_fraction <= 1:
        raise ValueError("Arriba mismapper fraction must be between zero and one")
    if require_genomic_support and "no_genomic_support" not in disabled and genomic_sv is None:
        raise ValueError("The no_genomic_support filter requires a structural variant VCF or breakpoint TSV")
    def host_annotation(chrom, position):
        genes = _fusion_genes(bins, Breakpoint(chrom, position, "upstream"))
        return ((gene[0], gene[1] == "intergenic") for gene in genes)

    viral_filters = viral_contig_filters(bam, reference, contig_patterns(viral_contigs), top=top_viral_contigs,
                                         minimum_fraction=viral_covered_fraction, host_annotation=host_annotation)
    mate_exonic_evidence = None if "intragenic_exonic" in disabled else {}
    mate_strands = {}
    mate_seed_exons = {}
    use_spliced_recovery = "spliced" not in disabled
    chimeric_gene_reads = (defaultdict(set) if use_spliced_recovery or "in_vitro" not in disabled
                           else None)
    spliced_multihits = defaultdict(dict) if use_spliced_recovery else None
    readthrough_names = set()
    readthrough_events = set()
    flanks = _flanking_gene_coordinates(bins, by_gene.gene_order)
    duplicate_mate_rows = None if external_duplicate_marking or "duplicates" in disabled else defaultdict(list)
    in_vitro_mates = None if {"in_vitro", "duplicates"} & disabled or external_duplicate_marking else defaultdict(list)
    in_vitro_mismatches = None if in_vitro_mates is None else defaultdict(list)
    selection_mismatches = defaultdict(list) if duplicate_mate_rows is not None and "select_best" not in disabled else None
    selection_seed_geometry = None if selection_mismatches is None else {}
    lexical_owners = None if selection_mismatches is None else {}
    gene_selection_mates = None if selection_mismatches is None else defaultdict(list)
    gene_selection_splits = None if selection_mismatches is None else defaultdict(dict)
    original_split_reads = defaultdict(list) if gene_selection_splits is not None else None
    minimum_mate_rows = {} if gene_selection_mates is not None and "min_support" not in disabled else None
    clipped_ends = defaultdict(list) if "in_vitro" not in disabled else None
    fragment_observations = {}
    selected_mate_hits = {}
    protein_mate_pairs = {}
    mate_anchors = {}
    hit_groups = FusionHitGroups()
    late_queries = PendingRealignments() if "mismappers" not in disabled else None
    duplication_census = (DuplicationRate(external_duplicate_marking)
                          if not {"duplicates", "internal_tandem_duplication"} & disabled else None)
    candidates, mates, mapped, expression, rejected_chimeric_pairs = _collect(
        bam, reference, bins, by_gene, min_mapq, interesting, viral_filters, disabled,
        mismatch_pvalue, external_duplicate_marking, mate_distance,
        mate_exonic_evidence=mate_exonic_evidence, chimeric_gene_reads=chimeric_gene_reads,
        readthrough_names=readthrough_names, readthrough_events=readthrough_events, duplicate_mate_rows=duplicate_mate_rows, parallel_scan=parallel_scan,
        in_vitro_mates=in_vitro_mates, in_vitro_mismatches=in_vitro_mismatches,
        selection_mismatches=selection_mismatches, selection_seed_geometry=selection_seed_geometry,
        lexical_owners=lexical_owners, gene_selection_mates=gene_selection_mates,
        gene_selection_splits=gene_selection_splits, original_split_reads=original_split_reads,
        minimum_mate_rows=minimum_mate_rows, mate_strands=mate_strands, mate_seed_exons=mate_seed_exons,
        spliced_multihits=spliced_multihits, fragment_observations=fragment_observations, clipped_ends=clipped_ends,
        strandedness=strandedness, selected_mate_hits=selected_mate_hits, duplication_census=duplication_census,
        late_queries=late_queries, mate_anchors=mate_anchors, hit_groups=hit_groups,
        protein_mate_pairs=protein_mate_pairs,
    )
    duplication_rate = duplication_census.fraction() if duplication_census is not None else 0.0
    del duplication_census
    if len(fragment_observations) >= 10000:
        for token, hi, hit in hit_groups.pairs():
            name = hit_groups.hits[token][0] if token in hit_groups.hits else token
            hit_groups.read_lengths[f"{name},{hi}"] = (len(hit.pair[0][1]) + len(hit.pair[1][1])) // 2
    read_length_mean = mean_read_length(hit_groups.read_lengths, fragment_observations, mate_distance)
    mate_distance = _fragment_gap_limit(fragment_observations, by_gene, mate_distance, _exon_boundary_lookup(by_gene))
    seed_padding = index_padding(mate_distance, read_length_mean)
    del fragment_observations
    _stage_discordant_seeds(hit_groups, candidates, mates, by_gene, mate_seed_exons, mate_anchors,
                            clipped_ends, late_queries, bins=bins)
    merged_rejections = _assemble_fusion_seeds(hit_groups, candidates, mates, by_gene, mate_distance, disabled,
                                              selected_mate_hits, mate_anchors, clipped_ends, mate_strands)
    observed_multi_names = set(hit_groups.groups)
    if hit_groups.hits:
        observed_multi_names.update(hit_groups.names.values())
    del hit_groups
    spliced_multimappers = {name for name, hits in (spliced_multihits or {}).items()
                           if sum(flags == 3 for flags in hits.values()) > 1}
    spliced_multimappers.update(observed_multi_names)
    del observed_multi_names, spliced_multihits
    selection_gene_split_counts = {
        key: tuple(sum(side == i and lexical_owners.get(geometry, name) == name
                       for name, (side, geometry) in observations.items()) for i in range(2))
        for key, observations in (gene_selection_splits or {}).items()
    }
    del gene_selection_splits
    original_split_keys = set()
    early_realign_split_keys = set()
    prefilter_names = {}
    prefilter_mates = set()
    original_split_member_names = set()
    for key, reads in (original_split_reads or {}).items():
        first_name = min(name for name, _ in reads)
        prefilter_names[key] = first_name
        original_split_member_names.update(name for name, _ in reads)
        survivors = {name for name, geometry in reads if lexical_owners.get(geometry, name) == name}
        if survivors:
            original_split_keys.add(key)
            observed = candidates.get(key)
            if observed is not None and observed.late_realign_anchors is not None:
                if survivors == observed.late_realign_anchors.keys():
                    early_realign_split_keys.add(key)
    del original_split_reads
    # At this point the same physical chimeric alignment cannot contribute
    # as both a split and a bare discordant pair.
    for gene_pairs in (mates, gene_selection_mates or {}):
        for genes, rows in gene_pairs.items():
            for first, second, name, status, _ in rows:
                if name in original_split_member_names or status in {"duplicates", "mismatches"}:
                    continue
                key = first, second, *genes
                prefilter_names[key] = min(name, prefilter_names.get(key, name))
                prefilter_mates.add(key)
    del original_split_member_names
    inversion_rows = {}
    for genes, rows in (gene_selection_mates or {}).items():
        inversion_rows[genes] = [row for row in rows if row[0].direction == row[1].direction]
        gene_selection_mates[genes] = [row for row in rows if row[0].direction != row[1].direction]
    inversion_seeds = {(first, second, *genes) for genes, rows in inversion_rows.items()
                       for first, second, _, reason, _ in rows if reason == "."}
    inversion_index = _index_discordant_mates(inversion_rows)
    del inversion_rows
    selection_gene_index = _index_discordant_mates(gene_selection_mates or {})
    minimum_mate_index = _index_discordant_mates(minimum_mate_rows or {})
    del minimum_mate_rows
    selection_active_seeds = {(first, second, *genes) for genes, rows in (gene_selection_mates or {}).items()
                              for first, second, _, reason, _ in rows if reason == "."}
    reannotated_split_orientations = {
        (key[2:], _breakpoint_orientation(*key[:2])) for key, split in selection_gene_split_counts.items() if any(split)
    }
    split_gene_changes = reannotated_split_orientations.copy()
    reannotated_split_orientations.update(
        (key[2:], _breakpoint_orientation(*key[:2])) for key, evidence in candidates.items()
        if evidence.split_reads or evidence.realigned_splits
    )
    mate_only_gene_orientations = {
        (genes, _breakpoint_orientation(first, second)) for genes, rows in (gene_selection_mates or {}).items()
        for first, second, _, reason, changed in rows if reason == "." and changed
        and (genes, _breakpoint_orientation(first, second)) not in reannotated_split_orientations
    } if require_genomic_support and "no_genomic_support" not in disabled else set()
    competing_gene_orientations = split_gene_changes | mate_only_gene_orientations
    selection_gene_seeds = {(first, second, *genes) for genes, rows in (gene_selection_mates or {}).items()
                            for first, second, _, reason, changed in rows if reason == "."
                            and (changed or (genes, _breakpoint_orientation(first, second)) in competing_gene_orientations)}
    del gene_selection_mates
    selection_mismatch_index = _index_discordant_mates(selection_mismatches or {})
    del selection_mismatches
    duplicate_mates_by_breakpoint = _index_discordant_mates(duplicate_mate_rows or {})
    del duplicate_mate_rows
    chimeric_counts = {gene: len(reads) for gene, reads in (chimeric_gene_reads or {}).items()}
    dummy_reads = ({gene: reads for gene, reads in chimeric_gene_reads.items() if gene[0].startswith("intergenic:")}
                   if chimeric_gene_reads and in_vitro_mates else None)
    del chimeric_gene_reads
    chimeric_expression_threshold = expression_cutoff(chimeric_counts)
    rt_threshold = None if "in_vitro" in disabled or not chimeric_counts else chimeric_expression_threshold

    @lru_cache(maxsize=32768)
    def has_long_splice_vote_exon(point):
        return any(hi - lo > 1000 and lo <= point.position < hi
                   for gene in _genes(bins, point.chrom, point.position)
                   for tx in by_gene[gene] if tx.chrom == point.chrom
                   for lo, hi in tx.exons)

    def spliced_vote(row):
        return _spliced_recovery_votes(row, chimeric_counts, chimeric_expression_threshold,
                                      has_long_splice_vote_exon, spliced_multimappers,
                                      splice_flags=isoform_splice_flags(row))
    # Exact discordant seeds, including those beside split-supported events,
    # have already been assembled and will compete in the first selection.
    exon_boundaries = _exon_boundary_lookup(by_gene)

    mate_rejections = _intragenic_mate_rejections(candidates, rejected_chimeric_pairs,
                                                mate_exonic_evidence or {}, by_gene, exonic_fraction, exon_boundaries)
    rejected_chimeric_pairs.update(mate_rejections)
    mates_by_breakpoint = _index_discordant_mates(mates)
    intergenic_mate_families = _intergenic_mate_families(candidates, flanks)
    low_support_mates = _low_support_mate_rejections(candidates, rejected_chimeric_pairs, mates_by_breakpoint,
                                                     by_gene, disabled, min_support, mate_distance)
    rejected_chimeric_pairs.update(low_support_mates)
    mate_ballots = {}
    surviving_exonic_mates = {}
    rt_mate_rejections = _in_vitro_mate_rejections(in_vitro_mates or {}, candidates, rejected_chimeric_pairs,
                                                   by_gene, chimeric_counts, mate_distance, max(2, min_support),
                                                   in_vitro_mismatches or {}, mate_ballots=mate_ballots, surviving=surviving_exonic_mates,
                                                   flanks=flanks, dummy_reads=dummy_reads, provisional_min_support=low_support_mates,
                                                   hit_numbers=selected_mate_hits)
    del dummy_reads
    # A true dummy region can supply the second mate before min_support.
    for key in low_support_mates.keys() & (rt_mate_rejections.keys() | surviving_exonic_mates.keys()):
        del low_support_mates[key]
        del rejected_chimeric_pairs[key]
    candidates.update(surviving_exonic_mates)
    rejected_chimeric_pairs.update((key, evidence) for key, evidence in rt_mate_rejections.items() if key not in candidates)
    del in_vitro_mates, in_vitro_mismatches
    mate_selection = ({} if "select_best" in disabled else
                      _mate_selection_alternatives(candidates, mates, rejected_chimeric_pairs))
    # fusions.cpp:330-370 creates exact, annotated keys before recruitment.
    # A nearby surviving seed cannot turn an absent gene assignment into a
    # competing breakpoint. Only apply this to groups with a physical index.
    if mate_selection:
        mate_selection = {
            key: value for key, value in mate_selection.items()
            if (_match_selection_seed(key, inversion_index, inversion_seeds)
                if key[0].direction == key[1].direction else
                _match_selection_seed(key, selection_gene_index, selection_active_seeds))
        }
    # The original duplicates filter visits templates in name order. Only a
    # surviving exact seed can reach the original first breakpoint selection.
    early_seeds = {(first, second, name) for (first, second, name), geometry in (selection_seed_geometry or {}).items()
                   if lexical_owners[geometry] == name}
    realigned_mate_selection = {
        key: evidence for key, evidence in _mate_selection_alternatives(
            candidates, mates, rejected_chimeric_pairs, early_seeds=early_seeds,
        ).items() if key not in mate_selection and key[0].chrom == key[1].chrom
        and key[0].direction != key[1].direction and key[2] != key[3]
    } if early_seeds else {}
    if "min_support" not in disabled and min_support > 1:
        # Every original discordant pair seeds a precise record even when
        # nearby split reads also recruit it. Minimum support is decided
        # before the pair may be rejected by sequence realignment.
        for key in realigned_mate_selection.keys() & selection_active_seeds:
            first, second, gene_a, gene_b = key
            genes = gene_a, gene_b
            if ("non_coding_neighbors" not in disabled and _classify(first, second, genes, by_gene) == "read-through"
                    and not any(tx.cds for gene in genes for tx in by_gene[gene])):
                continue
            if ("intragenic_exonic" not in disabled and _breakpoint_in_partner_gene(first, second, *genes, by_gene)
                    and _intragenic_exonic_interval(first, second, by_gene[gene_a], exon_boundaries, exonic_fraction)):
                continue
            raw = _reannotated_selection_evidence(selection_gene_index, first, second, genes, mate_distance, by_gene)
            if 0 < len(raw.discordant_mates) < min_support:
                rejected_chimeric_pairs[key] = low_support_mates[key] = raw
                del realigned_mate_selection[key]
    gene_mate_selection = {}
    known_mate_only_support = Counter()
    for key in selection_gene_seeds:
        first, second, a, b = key
        genes = a, b
        orientation = genes, _breakpoint_orientation(first, second)
        known = key in candidates or key in rejected_chimeric_pairs or key in mate_selection or key in realigned_mate_selection
        if known and orientation not in mate_only_gene_orientations:
            continue
        evidence = _reannotated_selection_evidence(selection_gene_index, first, second, genes, mate_distance, by_gene)
        if known:
            support = len(evidence.discordant_mates)
            known_mate_only_support[orientation] = max(known_mate_only_support[orientation], support)
        else:
            gene_mate_selection[key] = evidence
    del mates, early_seeds, selection_seed_geometry, lexical_owners, selection_gene_seeds
    rule_contigs = ()
    if known_fusions or blacklist:
        rule_contigs = sorted(contig_ids)
    known = () if "known_fusions" in disabled else _known_pairs(known_fusions, rule_contigs, by_gene.names)
    genomic = _genomic_sites(genomic_sv)
    annotated = []
    endpoint_windows = defaultdict(lambda: (set(), set()))
    candidate_windows = {}
    combined = ((key, evidence) for key, evidence in candidates.items() if key not in merged_rejections)
    for (first, second, gene_a, gene_b), evidence in sorted(combined):
        _discard_small_tandem_hairpins(evidence)
        sites = (_site(first, by_gene[gene_a]), _site(second, by_gene[gene_b]))
        event = _classify(first, second, (gene_a, gene_b), by_gene)
        key = first, second, gene_a, gene_b
        annotated.append((key, evidence, sites, event))
        if "no_coverage" not in disabled:
            windows = []
            for side, (point, gene) in enumerate(((first, gene_a), (second, gene_b))):
                if _terminal_exon(point, by_gene[gene]):
                    windows.append(None)
                    continue
                if evidence.outer_anchors is not None:
                    outer = evidence.outer_anchors[side]
                    anchor = (outer - point.position if point.direction == "upstream" else point.position - outer)
                else:
                    anchor = max((spans[side] for spans in evidence.anchor_spans.values()), default=0)
                # Recovery can change the split count before no_coverage.
                required = endpoint_windows[point.chrom][point.direction == "downstream"]
                required.update(_coverage_windows(point, anchor, has_split=False))
                required.update(_coverage_windows(point, anchor, has_split=True))
                windows.append(anchor)
            candidate_windows[key] = tuple(windows)
    rejection_keys = (rejected_chimeric_pairs.keys() - candidates.keys()) | merged_rejections.keys()
    rejected_chimeric_pairs.update(merged_rejections)
    for key in sorted(rejection_keys):
        first, second, gene_a, gene_b = key
        sites = (_site(first, by_gene[gene_a]), _site(second, by_gene[gene_b]))
        event = _classify(first, second, (gene_a, gene_b), by_gene)
        if key in rt_mate_rejections:
            exonic = rt_mate_rejections[key].strand_exonic
            sites = tuple("exonic" if exonic & (1 << side) else "intronic" if by_gene[gene] else "intergenic"
                          for side, gene in enumerate((gene_a, gene_b)))
        elif key in low_support_mates:
            sites = tuple("exonic" if site == "splice-site" else site for site in sites)
        evidence = rejected_chimeric_pairs[key]
        if key in merged_rejections and _short_itd(*key):
            _discard_small_tandem_hairpins(evidence)
        annotated.append((key, evidence, sites, event))
    relative_selection_mates = set()
    for key, evidence in sorted((mate_selection | realigned_mate_selection | gene_mate_selection).items()):
        first, second, gene_a, gene_b = key
        genes = gene_a, gene_b
        # Combined high chimeric expression can trigger an earlier reverse-transcription artifact filter.
        # Leave ambiguous mate-only alternatives out until that full filter is reproduced.
        if not _mate_selection_expression_allows(first, second, genes, bins, chimeric_counts, rt_threshold):
            continue
        if "relative_support" not in disabled and _relative_intragenic(first, second, genes, by_gene):
            relative_selection_mates.add(key)
        # Arriba only considers a breakpoint splice-supported when split reads exist.
        sites = (_site(first, by_gene[gene_a]), _site(second, by_gene[gene_b]))
        sites = tuple("exonic" if site == "splice-site" else site for site in sites)
        event = _classify(first, second, (gene_a, gene_b), by_gene)
        annotated.append((key, evidence, sites, event))
    prefilter_splice_states = {}
    prefilter_exon_sites = {}
    context = _relative_context(annotated, by_gene, early_split_keys=original_split_keys,
                                prefilter_names=prefilter_names, early_mate_keys=prefilter_mates,
                                merged_keys=merged_rejections, mate_index=mates_by_breakpoint,
                                mate_distance=mate_distance, duplicate_mate_index=duplicate_mates_by_breakpoint,
                                prefilter_splice_states=prefilter_splice_states, mate_strands=mate_strands,
                                mismatch_mate_index=selection_mismatch_index,
                                prefilter_exon_sites=prefilter_exon_sites,
                                early_realigned_splits=early_realign_split_keys, mate_seed_exons=mate_seed_exons)
    del prefilter_names, prefilter_mates
    # The discarded table is not sorted in output_fusions.cpp. Start from
    # the complete map (including rejected and merged seeds) before splitting
    # it into reporting groups. Crossed exonic ties in select_best and the
    # last representative in recover_isoforms depend on this same order.
    seed_names = {key: evidence.seed_name for key, evidence in candidates.items()
                  if evidence.assembled and evidence.seed_name is not None}
    visit_order, projected = _active_key_order(seed_names, by_gene)
    map_positions = {key: index for index, key in enumerate(visit_order)}
    del seed_names, visit_order, projected
    all_breakpoints = {point for key, _, _, _ in annotated for point in key[:2]}
    blacklisted = None
    if all_breakpoints and blacklist is not None and "blacklist" not in disabled:
        # Raw in-vitro rows that are already rejected never reach the blacklist.
        blacklist_breakpoints = {
            point for key, _, _, _ in annotated
            if key not in rejection_keys or key not in rt_mate_rejections
            for point in key[:2]
        }
        blacklist_breakpoints.update(point for key, split in selection_gene_split_counts.items()
                                     if any(split) for point in key[:2])
        if blacklist_breakpoints:
            chromosomes = {point.chrom.removeprefix("chr") for point in blacklist_breakpoints}
            if chromosomes & {"M", "MT"}:
                # The array prefilter maps both aliases to the same row.
                # Leave the regex fallback unscoped for mitochondrial input.
                chromosomes.update(("M", "MT"))
            if any(_REGION.fullmatch(name) for name in by_gene.names):
                chromosomes = None  # preserve aliases and gene names that resemble positions
            point_scope = _point_bins(blacklist_breakpoints, mate_distance)
            rules = _read_rule_pairs(blacklist, point_chromosomes=chromosomes, point_scope=point_scope,
                                     point_breakpoints=blacklist_breakpoints, mate_gap=mate_distance)
            rules = _resolved_pairs(rules, rule_contigs, keywords=True, names=by_gene.names)
            blacklisted = _BlacklistLookup(rules, by_gene, point_scope=point_scope)
    collect_coverage = partial(fragment_coverage, bam, all_breakpoints,
                               external_duplicate_marking=external_duplicate_marking,
                               endpoint_windows=dict(endpoint_windows), readthrough_hits=readthrough_events,
                               assembly_contigs=set(assembly_lengths))
    pool = (ProcessPoolExecutor(max_workers=1, mp_context=get_context("spawn"))
            if parallel_scan and all_breakpoints else nullcontext())
    with pool as scan:
        confidence = scan.submit(collect_coverage) if scan is not None else None
        # Keep the legacy per-position column independent of directional
        # fragment coverage used by all Arriba filters and the published table.
        coverage, _ = _normal_coverage(bam, all_breakpoints, {})
        confidence_coverage, endpoints = confidence.result() if confidence is not None else collect_coverage()

    def endpoint_support(key, split):
        anchors = candidate_windows.get(key)
        if anchors is None:
            return True, True
        return tuple(anchor is None or any(
            (point.chrom, point.direction, window) in endpoints
            for window in _coverage_windows(point, anchor, has_split=any(split))
        ) for point, anchor in zip(key[:2], anchors, strict=True))

    pair_counts = (rt_breakpoint_counts(annotated, merged_rejections, prefilter_splice_states)
                   if rt_threshold is not None else Counter())
    events = []
    rejection_events = []
    selection_events = []
    realigned_selection_events = []
    competing_mate_events = defaultdict(list)
    gene_selection_events = []
    reannotated_blacklisted_orientations = set()
    gene_selection_orientations = {(key[2:], _breakpoint_orientation(*key[:2])) for key in gene_mate_selection}
    realigned_blacklisted_orientations = set()
    preblacklist_split_orientations = set()
    original_preblacklist_orientations = set()
    preblacklist_duplicate_support = {}
    post_selection_filters = {"blacklist", "short_anchor", "marginal_read_through", "end_to_end", "no_coverage"}
    protein_targets = []
    published_rows = []
    shared_late_mismappers = set()
    early_minimum_rejections = []
    with (accepted.open("w", newline="", encoding="utf-8") as calls,
          discarded.open("w", newline="", encoding="utf-8") as rejected,
          proteins.open("w", encoding="utf-8") as amino, FastaFile(str(reference)) as raw_fasta):
        fasta = _FusionReference(raw_fasta, bam_names)
        contig_order = by_gene.contig_order

        @lru_cache(maxsize=32768)
        def intragenic_distance(first, second, genes):
            # Arriba chooses gene 1 in reference-contig order and measures
            # between the lower and upper positions on that gene's chromosome.
            a, b = ((contig_order.get(point.chrom, len(contig_order)), point.chrom, point.position)
                    for point in (first, second))
            if a > b:
                first, second = second, first
                genes = genes[::-1]
            return _mate_intragenic_spliced_distance(first, second, by_gene[genes[0]], exon_boundaries(first.chrom))

        def rule_transcript_order():
            audit = {}
            row = dict(first=first, second=second, genes=(gene_a, gene_b), evidence=evidence,
                       discordant=len(discordant), split=split, has_split_fragment=bool(
                           evidence.split_reads or evidence.realigned_splits or evidence.merged_split_names
                           or key in original_split_keys or evidence.adjacent_split_evidence
                           or any(role < 2 for role, _ in evidence.filtered_fragments or ())))
            labels = _published_strand_labels(
                row, by_gene, contig_order, False, mate_strands, audit=audit,
                mate_seed_exons=mate_seed_exons, mate_ballots=mate_ballots)
            order = _observed_transcript_order(row, by_gene, contig_order, audit, labels)
            if order is not None:
                return order[0], audit["transcript_start_ambiguous"]

        def rule_prediction():
            labels = _published_strand_labels(
                dict(first=first, second=second, genes=(gene_a, gene_b), evidence=evidence,
                     discordant=len(evidence.discordant_mates)),
                by_gene, contig_order, False, mate_strands, mate_seed_exons=mate_seed_exons,
                mate_ballots=mate_ballots)
            return tuple(label.split("/")[-1] for label in labels)

        score_expected = partial(_expected_support, intragenic_distance=intragenic_distance)
        passed = csv.writer(calls, delimiter="\t", lineterminator="\n")
        failed = csv.writer(rejected, delimiter="\t", lineterminator="\n")
        for table in (passed, failed):
            table.writerow(_COLUMNS)
        if blacklisted is not None:
            for (first, second, gene_a, gene_b), split in selection_gene_split_counts.items():
                genes = gene_a, gene_b
                orientation = genes, _breakpoint_orientation(first, second)
                if not any(split) or orientation not in gene_selection_orientations:
                    continue
                evidence = _reannotated_selection_evidence(selection_gene_index, first, second, genes,
                                                            mate_distance, by_gene, exact=True)
                mates = len(evidence.discordant_mates)
                support = sum(split) + mates
                sites = _site(first, by_gene[gene_a]), _site(second, by_gene[gene_b])
                event = _classify(first, second, genes, by_gene)
                expected = score_expected(first, second, genes, sites, event, support, mapped, context, by_gene)
                if (("min_support" in disabled or support >= min_support)
                        and ("relative_support" in disabled or expected < max_expected)
                        and blacklisted.matches(first, second, genes, sites=sites, split=split, mates=mates,
                                                read_through=event == "read-through", low_support=_blacklist_low_support(expected, max_expected),
                                                mate_gap=mate_distance, prediction=rule_prediction)):
                    reannotated_blacklisted_orientations.add(orientation)
        deferred_mismappers = []
        cleared_itd_filters = set()
        annotated.sort(key=lambda item: map_positions.get(item[0], len(map_positions)))
        for (first, second, gene_a, gene_b), evidence, sites, event in annotated:
            key = first, second, gene_a, gene_b
            reporting_rejection = key in rejection_keys
            is_mate_rejection = key in mate_rejections
            is_realigned_selection = key in realigned_mate_selection
            is_gene_selection = key in gene_mate_selection
            is_selection_mate = key in mate_selection or is_realigned_selection or is_gene_selection
            relative_mate = key in relative_selection_mates
            extracted_split = bool(evidence.split_reads) and evidence.split_reads.keys() <= evidence.readthrough_splits
            proper_readthrough = (extracted_split and first.chrom == second.chrom
                                  and first.direction == "downstream" and second.direction == "upstream"
                                  and second.position - first.position < 400_000)
            filters_disabled = disabled | post_selection_filters if is_selection_mate else disabled
            discordant_mismappers = set()
            families = intergenic_mate_families.get(key, ((gene_a, gene_b),))
            mates_already_collected = (evidence.assembled or key in surviving_exonic_mates or is_gene_selection
                                       or reporting_rejection and not is_mate_rejection)
            matches = () if mates_already_collected else (
                match for genes in families for match in _matching_discordant_mates(
                    mates_by_breakpoint, first, second, genes, mate_distance,
                    by_gene=by_gene, exact=evidence.has_split_fragments(),
                )
            )
            for name, mismapper, exonic in matches:
                (discordant_mismappers if mismapper else evidence.discordant_mates).add(name)
                if name in selected_mate_hits:
                    evidence.select_hit(2, name, selected_mate_hits[name])
                evidence.exonic_support |= exonic
            recruited = evidence.discordant_mates | discordant_mismappers
            if len(recruited) > _ARRIBA_SUBSAMPLING_THRESHOLD:
                # Realignment is evaluated after subsampling. Use the order of
                # the original name/HI map, irrespective of the eventual filter.
                retained = set(sorted(recruited, key=lambda n: physical_label(n, selected_mate_hits.get(n, 1)))[
                    :_ARRIBA_SUBSAMPLING_THRESHOLD])
                evidence.discordant_mates.intersection_update(retained)
                discordant_mismappers.intersection_update(retained)
            genomic_match = _closest_genomic(first, second, genomic, genomic_distance, (gene_a, gene_b), by_gene,
                                             contig_order=contig_order)
            rt_rejection = rt_mate_rejections.get(key)
            is_rt_rejection = reporting_rejection and rt_rejection is not None
            if (rt_rejection is not None and not reporting_rejection and not evidence.split_reads
                    and not evidence.discordant_mates and discordant_mismappers and genomic_match is None):
                # The original filters these raw mate-only artifacts before sequence realignment.
                evidence = rt_rejection
                sites = tuple("exonic" if evidence.strand_exonic & (1 << side)
                              else "intronic" if by_gene[gene] else "intergenic"
                              for side, gene in enumerate((gene_a, gene_b)))
                discordant_mismappers.clear()
                is_rt_rejection = True
            if is_realigned_selection:
                # These additional rows model the original first selection, which
                # precedes realignment. Active fusion candidates keep normal support.
                evidence.discordant_mates.update(discordant_mismappers)
                # An aligned breakend inside an exon already establishes exonic
                # support, even when the later sequence realignment rejects that mate.
                evidence.exonic_support |= any(site in {"exonic", "splice-site"} for site in sites)
                discordant_mismappers.clear()
            discordant = evidence.discordant_mates.difference(evidence.split_reads)
            # Discarded positional duplicates contribute to confidence, without voting on the call.
            duplicate_names = (set() if not evidence.split_reads or not duplicate_mates_by_breakpoint else {
                name for name, _, _ in _matching_discordant_mates(
                    duplicate_mates_by_breakpoint, first, second, (gene_a, gene_b), mate_distance,
                    by_gene=by_gene, exact=True,
                )
            })
            duplicate_names.difference_update(discordant, evidence.split_reads)
            if duplicate_names:
                reads = dict.fromkeys(duplicate_names, "duplicates") | dict.fromkeys(recruited, ".")
                duplicate_names = {name for name, reason in _retained_reannotated_mates(
                    reads, hit_numbers=selected_mate_hits) if reason == "duplicates"}
            raw_duplicate_mates = len(duplicate_names)
            for name in duplicate_names:
                evidence.retain_filtered_fragment(2, name)
                evidence.mark_duplicate(2, name)
            if remaining_mismappers := discordant_mismappers.difference(discordant, evidence.split_reads):
                evidence.discarded_reads["mismappers"] += len(remaining_mismappers)
                for name in remaining_mismappers:
                    evidence.retain_filtered_fragment(2, name)
            both_spliced = sites == ("splice-site", "splice-site")
            if (evidence.late_realign_anchors and both_spliced and key in original_split_keys
                    and not (reporting_rejection or is_selection_mate or is_rt_rejection or discordant
                             or discordant_mismappers or known or genomic_match is not None)
                    and gene_a != gene_b and "min_support" not in disabled
                    and all(any(tx.cds for tx in by_gene[gene]) for gene in (gene_a, gene_b))):
                # Minimum support is decided before sequence realignment.
                # Keep the original split counts on fusions rejected at this stage.
                evidence.restore_splits_below_minimum(min_support)
            early_split_expected = None
            early_split_in_vitro = False
            deferred_realign = None
            if (key in early_realign_split_keys and "relative_support" not in disabled
                    and genomic_match is None and not (known or reporting_rejection or is_selection_mate
                                                       or evidence.split_reads or evidence.adjacent_split_evidence)
                    and evidence.discarded_reads["mismappers"] == len(evidence.late_realign_anchors) + len(remaining_mismappers)):
                # Only restore exact split fragments that were still active at
                # relative support, before the later realignment heuristic.
                raw = _reannotated_selection_evidence(
                    selection_gene_index, first, second, (gene_a, gene_b), mate_distance, by_gene, exact=True,
                )
                for name, (anchors, spans) in evidence.late_realign_anchors.items():
                    raw.add(name, *anchors, spans=spans)
                observed = (_prefilter_unspliced_sites(key, evidence, by_gene, mate_seed_exons)
                            if first.chrom != second.chrom else None)
                raw_sites = observed or tuple(
                    "exonic" if evidence.strand_exonic & (1 << side) and site != "splice-site" else site
                    for side, site in enumerate(sites)
                )
                raw_count = len(raw.split_reads) + len(raw.discordant_mates)
                raw_expected = score_expected(first, second, (gene_a, gene_b), raw_sites, event,
                                                 raw_count, mapped, context, by_gene)
                # For two split reads without mates, at least one nonspliced exonic arm
                # makes the original RT breakpoint penalty >1. Apply its expression gate
                # while the fragments are still active, before realignment.
                raw_in_vitro = (raw_count == 2 and not raw.discordant_mates and observed is not None
                                and "exonic" in observed and rt_threshold is not None
                                and not _mate_selection_expression_allows(
                                    first, second, (gene_a, gene_b), bins, chimeric_counts, rt_threshold))
                one_intergenic = (gene_a[0].startswith("intergenic:") != gene_b[0].startswith("intergenic:"))
                # filter_both_intronic inspects active alignments before
                # filter_mismappers can remove their split evidence.
                both_intronic = (observed == ("intronic", "intronic") and "intronic" not in disabled
                                 and first.chrom not in viral_filters[0] and second.chrom not in viral_filters[0]
                                 and _unspliced_split_locations(key, evidence, by_gene, mate_seed_exons,
                                                                raw.split_reads) is not None)
                defer_realign = (first.chrom != second.chrom and (one_intergenic or both_intronic)
                                 and not raw.discordant_mates and not remaining_mismappers
                                 and raw_expected < max_expected and not raw_in_vitro)
                if (("min_support" in disabled or raw_count >= min_support)
                        and (raw_expected >= max_expected or raw_in_vitro or defer_realign)):
                    early_split_in_vitro = raw_in_vitro and raw_expected < max_expected
                    if defer_realign:
                        # These split fragments were present when Arriba selected and
                        # scored the breakpoint. Keep the later realignment result separately.
                        deferred_realign = evidence
                        raw.exonic_support = bool(evidence.strand_exonic)
                    raw.strand_exonic = evidence.strand_exonic
                    raw.discarded_reads.update({reason: count for reason, count in evidence.discarded_reads.items()
                                                if reason != "mismappers"})
                    raw.filtered_fragments = {(role, name) for role, name in evidence.filtered_fragments or ()
                                              if role < 2 and name not in raw.split_reads}
                    raw.duplicate_members = ((raw.duplicate_members or set()) |
                                             (raw.filtered_fragments & (evidence.duplicate_members or set()))) or None
                    raw.strand_votes = {(role, name): vote for (role, name), vote in (evidence.strand_votes or {}).items()
                                        if name in raw.split_reads or (role, name) in raw.filtered_fragments}
                    evidence = raw
                    discordant = evidence.discordant_mates
                    discordant_mismappers.clear()
                    early_split_expected = raw_expected
            early_splice = prefilter_splice_states.get(key)
            confirmed_splice = (early_splice[1] if early_splice is not None and early_splice[0] is evidence
                                and early_splice[2] == discordant and not discordant_mismappers else None)
            # Arriba scores strand-confirmed splits and applies the blacklist
            # before realigning reads. Defer the loss of split support to the
            # existing late filter, which skips previously rejected events.
            if (evidence.late_realign_anchors and evidence.split_reads
                    and confirmed_splice and any(confirmed_splice)
                    and not (discordant or reporting_rejection or is_selection_mate or is_rt_rejection)
                    and deferred_realign is None):
                before_realign = evidence.before_split_realignment()
                if before_realign is not None:
                    deferred_realign, evidence = evidence, before_realign
            split = evidence.split_counts()
            support = sum(split) + len(discordant)
            scoring_sites = sites
            prefilter_sites = None
            if confirmed_splice is not None:
                exon_mask = evidence.strand_exonic | mate_seed_exons.get(key, 0)
                prefilter_sites = tuple("splice-site" if spliced else
                                        "exonic" if exon_mask & (1 << side) else "intronic"
                                        for side, spliced in enumerate(confirmed_splice))
                scoring_sites = prefilter_sites
            elif evidence.split_reads and "intronic" in sites:
                points = first, second
                genes = gene_a, gene_b
                near_splice = tuple(
                    site == "intronic" and bool(evidence.strand_exonic & (1 << side))
                    and (_confidence_splice(point, site, by_gene[gene])
                         or _terminal_coding_splice(point, by_gene[gene]))
                    for side, (point, gene, site) in enumerate(zip(points, genes, sites, strict=True))
                )
                if any(near_splice):
                    orientation_audit = {}
                    strands = _published_strand_labels(
                        dict(first=first, second=second, genes=genes, evidence=evidence, discordant=len(discordant)),
                        by_gene, contig_order, False, mate_strands, audit=orientation_audit,
                        mate_seed_exons=mate_seed_exons, mate_ballots=mate_ballots,
                    )
                    if orientation_audit["strand_evidence"] == "read_vote":
                        # A splice can be within two bases of an exon boundary
                        # even when the point itself is reported as intronic.
                        scoring_sites = tuple("splice-site" if near and strand in {"+/+", "-/-"} else site
                                              for site, near, strand in zip(sites, near_splice, strands, strict=True))
            # Score with the same locations counted in the early census.
            # Keep the genomic report sites and later strand calls independent.
            observed = prefilter_exon_sites.get(key)
            expected_sites = (observed[1] if observed is not None and observed[0] is evidence
                              and "splice-site" not in scoring_sites else scoring_sites)
            expected = early_split_expected if early_split_expected is not None else score_expected(
                first, second, (gene_a, gene_b), expected_sites, event, support, mapped, context, by_gene,
            )
            # Splice and exonic flags belong to the fusion seed. A coordinate
            # at an exon edge cannot make a mate-only event splice-supported.
            stage_spliced = confirmed_splice
            if stage_spliced is None:
                stage_spliced = _read_confirmed_splice_flags(
                    dict(first=first, second=second, genes=(gene_a, gene_b), evidence=evidence,
                         discordant=len(discordant), has_split_fragment=evidence.has_split_fragments(),
                         raw_support=support + sum(evidence.discarded_reads.values()) + raw_duplicate_mates),
                    by_gene, contig_order, mate_strands, mate_seed_exons, mate_ballots)
            if stage_spliced is None:
                stage_spliced = tuple(site == "splice-site" for site in scoring_sites)
            both_spliced = all(stage_spliced)
            exon_mask = evidence.strand_exonic | mate_seed_exons.get(key, 0)
            both_exonic = exon_mask == 3 if evidence.assembled else (
                exon_mask == 3 or set(sites) <= {"exonic", "splice-site"})
            intragenic_exonic = False
            if ("intragenic_exonic" not in filters_disabled and both_exonic and not both_spliced
                    and (gene_a == gene_b or _breakpoint_in_partner_gene(first, second, gene_a, gene_b, by_gene))):
                # Both the overlap and the signed distance in Arriba are
                # numerical, even for a pair of different reference contigs.
                left, right, primary_gene, _ = _genomic_sides(key, contig_order)
                intragenic_exonic = _intragenic_exonic_interval(
                    left, right, by_gene[primary_gene], exon_boundaries, exonic_fraction)
            stage_sites = tuple(
                "splice-site" if stage_spliced[i] else
                "exonic" if exon_mask & (1 << i) or site in {"exonic", "splice-site"} else site
                for i, site in enumerate(scoring_sites)
            )
            cover = (coverage[first.chrom, first.position], coverage[second.chrom, second.position])

            low_count = "min_support" not in disabled and _below_minimum_support(
                first, second, (gene_a, gene_b), by_gene, split, len(discordant), min_support)
            low_relative = "relative_support" not in disabled and (
                not expected < c_float(max_expected).value or relative_mate or
                (not any(split) and _relative_intragenic(first, second, (gene_a, gene_b), by_gene)))
            # coverage_t::get_coverage distinguishes a missing assembly (-1)
            # from an uncovered interval on a loaded chromosome (0).
            directional_cover = tuple(
                min(65535, confidence_coverage[point.chrom, direction_window(point)])
                if point.chrom in assembly_lengths else -1 for point in (first, second)
            )
            # arriba.cpp:443-469 places ITD recovery after relative_support,
            # before intronic filtering, RT screening and breakpoint selection.
            itd_recovered = False
            if (not reporting_rejection and not is_selection_mate and _short_itd(*key)
                    and "internal_tandem_duplication" not in filters_disabled
                    and both_exonic
                    and _same_coding_exon(first, second, gene_a, bins, by_gene, protrusion=7)):
                if evidence.premerge_filter is not None or not support:
                    prior = evidence.premerge_filter or evidence.rejection_reason()
                elif intragenic_exonic:
                    prior = "intragenic_exonic"
                elif low_count:
                    prior = "min_support"
                else:
                    prior = "relative_support" if low_relative else "."
                itd_recovered = recover_tandem(evidence, prior, directional_cover, duplication_rate,
                                               _ARRIBA_SUBSAMPLING_THRESHOLD, cleared=cleared_itd_filters)
                if itd_recovered:
                    split = evidence.split_counts()
                    support = sum(split) + len(discordant)
                    low_count = low_relative = False
            known_event = (support > 0 and (low_count or low_relative) and _known_fusion(
                known, first, second, (gene_a, gene_b), by_gene, stage_sites, split, len(discordant),
                directional_cover, mate_distance, prediction=rule_prediction, transcript_order=rule_transcript_order
            ))
            blocked = ("blacklist" not in filters_disabled
                       and (support > 0 and not is_rt_rejection or genomic_match is not None)
                       and blacklisted is not None
                       and blacklisted.matches(
                                   first, second, (gene_a, gene_b), sites=stage_sites, split=split,
                                   mates=len(discordant), read_through=event == "read-through",
                                   low_support=_blacklist_low_support(expected, max_expected), mate_gap=mate_distance, prediction=rule_prediction))
            early_mate_expected = None
            if (rt_rejection is not None and genomic_match is None
                    and not (reporting_rejection or is_selection_mate or known_event or any(split))):
                # Use the early list for the relative-support test as well as
                # the subsequent in vitro decision.
                early_mate_expected = score_expected(
                    first, second, (gene_a, gene_b), ("exonic", "exonic"), event,
                    len(rt_rejection.discordant_mates), mapped, context, by_gene,
                )
            if (blocked and not reporting_rejection and not proper_readthrough and any(split)
                    and not low_count and not low_relative and evidence.exonic_support):
                preblacklist_split_orientations.add(((gene_a, gene_b), _breakpoint_orientation(first, second)))
                if key in original_split_keys:
                    original_preblacklist_orientations.add(((gene_a, gene_b), _breakpoint_orientation(first, second)))
            if (evidence.realigned_splits and not reporting_rejection and not proper_readthrough
                    and blacklisted is not None and "select_best" not in disabled
                    and first.chrom == second.chrom and first.direction != second.direction
                    and gene_a != gene_b and "blacklist" not in disabled
                    and not all(site in {"intronic", "intergenic"} for site in sites)):
                genes = gene_a, gene_b
                split_before_realign = tuple(split[i] + sum(
                    side == i and name not in evidence.split_reads for side, name in evidence.realigned_splits
                ) for i in (0, 1))
                mates_before_realign = len(discordant | discordant_mismappers)
                raw_support = sum(split_before_realign) + mates_before_realign
                expected_before_realign = score_expected(first, second, genes, sites, event, raw_support,
                                                           mapped, context, by_gene)
                if (("min_support" in disabled or raw_support >= min_support)
                        and ("relative_support" in disabled or expected_before_realign < max_expected)
                        and blacklisted.matches(first, second, genes, sites=sites, split=split_before_realign,
                                                mates=mates_before_realign, read_through=event == "read-through",
                                                low_support=_blacklist_low_support(expected_before_realign, max_expected), mate_gap=mate_distance, prediction=rule_prediction)):
                    realigned_blacklisted_orientations.add((genes, _breakpoint_orientation(first, second)))
            if (any(split) and not reporting_rejection and not proper_readthrough
                    and "blacklist" not in disabled and blacklisted is not None
                    and ((gene_a, gene_b), _breakpoint_orientation(first, second)) in gene_selection_orientations):
                genes = gene_a, gene_b
                annotated_mates = _reannotated_selection_evidence(selection_gene_index, first, second, genes,
                                                                  mate_distance, by_gene, exact=True)
                if annotated_mates.discordant_mates:
                    raw_count = len(annotated_mates.discordant_mates)
                    raw_expected = score_expected(first, second, genes, sites, event, sum(split) + raw_count,
                                                      mapped, context, by_gene)
                    if (("min_support" in disabled or sum(split) + raw_count >= min_support)
                            and ("relative_support" in disabled or raw_expected < max_expected)
                            and blacklisted.matches(first, second, genes, sites=sites, split=split,
                                                    mates=raw_count, read_through=event == "read-through",
                                                    low_support=_blacklist_low_support(raw_expected, max_expected), mate_gap=mate_distance, prediction=rule_prediction)):
                        reannotated_blacklisted_orientations.add((genes, _breakpoint_orientation(first, second)))
            defer_blacklist = proper_readthrough or key in surviving_exonic_mates or deferred_realign is not None
            late_readthrough_filter = "blacklist" if defer_blacklist and blocked else None
            # Proper-pair read-throughs follow the same short_anchor,
            # end_to_end, no_coverage order as other junctions. Pre-setting
            # no_coverage here would mask the earlier filter on a tie.
            spans = list(evidence.seed_spans.values() if evidence.seed_spans else evidence.anchor_spans.values())
            for name in discordant | duplicate_names:
                if pair := mate_anchors.get(name):
                    spans.append(tuple(abs(anchor - point.position)
                                       for anchor, point in zip(pair, (first, second), strict=True)))
            if evidence.assembled and evidence.outer_anchors is not None:
                spans = [tuple(abs(anchor - point.position)
                               for point, anchor in zip((first, second), evidence.outer_anchors, strict=True))]
            short_anchor = ("short_anchor" not in filters_disabled and not both_spliced and bool(spans)
                            and any(max(values[i] for values in spans) < min_anchor for i in (0, 1)))
            if is_rt_rejection:
                if genomic_match is not None or low_count:
                    continue
                # The early mate-only seed is reported even when relative
                # support rejects it before the in vitro filter runs.
                reason = "relative_support" if low_relative else "in_vitro"
            elif key in low_support_mates:
                if known_event:
                    continue
                reason = "min_support"
            elif is_mate_rejection:
                reason = "intragenic_exonic"
            elif key in merged_rejections:
                reason = "merge_adjacent"
            elif evidence.premerge_filter is not None and not itd_recovered:
                reason = evidence.premerge_filter
            elif not evidence.split_reads and not discordant:
                reason = evidence.rejection_reason()
            elif event == "read-through" and "non_coding_neighbors" not in disabled and not any(
                tx.cds for gene in (gene_a, gene_b) for tx in by_gene[gene]
            ):
                reason = "non_coding_neighbors"
            elif not itd_recovered and intragenic_exonic:
                # This filter runs before minimum and relative support.
                reason = "intragenic_exonic"
            elif early_split_in_vitro:
                reason = "in_vitro"
            elif early_mate_expected is not None:
                # A pure mate event rejected before realignment without
                # genomic support never enters the original blacklist index.
                evidence = rt_rejection
                discordant = evidence.discordant_mates
                support = len(discordant)
                expected = early_mate_expected
                reason = ("relative_support" if "relative_support" not in disabled and expected >= max_expected
                          else "in_vitro")
            elif (("mismappers" not in disabled and (mismapped := evidence.discarded_reads["mismappers"]))
                  and mismapped >= floor(max_mismapper_fraction * (mismapped + sum(split) + len(discordant)))):
                reason = "mismappers"
            elif low_count and not known_event:
                reason = "min_support"
            elif low_relative and not known_event:
                reason = "relative_support"
            elif (not known_event and "intronic" not in disabled and not evidence.exonic_support
                  and first.chrom not in viral_filters[0] and second.chrom not in viral_filters[0]):
                reason = "intronic"
            elif blocked and not defer_blacklist:
                reason = "blacklist"
            elif short_anchor and deferred_realign is None:
                reason = "short_anchor"
            else:
                near_ends = endpoint_support(key, split)
                reason = _prescreen_event(
                    first, second, (gene_a, gene_b), stage_sites, event, split, len(discordant), by_gene,
                    disabled=filters_disabled, near_ends=near_ends, viral=viral_filters[0],
                ) or "."
            if deferred_realign is not None and (reason in {"end_to_end", "no_coverage"} or reason == "." and short_anchor):
                late_readthrough_filter = late_readthrough_filter or ("short_anchor" if short_anchor else reason)
                reason = "."
            if (reason == "mismappers" and not support and not reporting_rejection and not is_selection_mate
                    and genomic_match is None and "min_support" not in disabled
                    and gene_a != gene_b and not evidence.adjacent_split_evidence):
                pending = evidence.late_realign_anchors or {}
                # Intercontig splits are outside the reannotated mate index.
                # Their retained pre-realignment fragments still reach minimum
                # support before the original caller attempts realignment.
                raw_intercontig_split = (first.chrom != second.chrom and 0 < len(pending) < min_support
                                         and not remaining_mismappers and not known_event)
                confirmed_seed = ((key in early_realign_split_keys or raw_intercontig_split)
                                  if pending else key in selection_active_seeds)
                if (confirmed_seed
                        and evidence.discarded_reads["mismappers"] == len(pending) + len(remaining_mismappers)):
                    genes = gene_a, gene_b
                    original_mates = _reannotated_selection_evidence(selection_gene_index, first, second, genes,
                                                                   mate_distance, by_gene, exact=bool(pending))
                    if not original_mates.discarded_reads and original_mates.discordant_mates == remaining_mismappers:
                        raw_split = tuple(sum(anchors[2] == side for anchors, _ in pending.values()) for side in (0, 1))
                        raw_support = len(pending) + len(remaining_mismappers)
                        raw_sites = tuple("exonic" if evidence.strand_exonic & (1 << side) and site != "splice-site"
                                          else site for side, site in enumerate(sites))
                        raw_expected = score_expected(first, second, genes, raw_sites, event, raw_support,
                                                         mapped, context, by_gene)
                        late = pending.keys() | remaining_mismappers
                        # Minimum support preserves the original counts. Rejected
                        # records can later inherit a read's realignment tag from
                        # another fusion that actually entered that stage.
                        if (raw_support < min_support or len(pending) < min_support
                                and _breakpoint_in_partner_gene(first, second, *genes, by_gene)):
                            reason, split, support, expected = "min_support", raw_split, raw_support, raw_expected
                            for name, (anchors, spans) in pending.items():
                                evidence.add(name, *anchors, spans=spans)
                            evidence.discordant_mates = discordant = original_mates.discordant_mates
                            del evidence.discarded_reads["mismappers"]
                            evidence.filtered_fragments = {item for item in evidence.filtered_fragments or ()
                                                           if item[1] not in late}
                            if evidence.duplicate_members:
                                evidence.duplicate_members = {item for item in evidence.duplicate_members
                                                              if item[1] not in late}
                            early_minimum_rejections.append((evidence, late))
                        elif (pending and remaining_mismappers
                              and ("relative_support" in disabled or raw_expected < max_expected)
                              and not ("blacklist" not in filters_disabled and blacklisted is not None
                                       and blacklisted.matches(first, second, genes, sites=raw_sites, split=raw_split,
                                                               mates=len(remaining_mismappers),
                                                               read_through=event == "read-through",
                                                               low_support=_blacklist_low_support(raw_expected, max_expected),
                                                               mate_gap=mate_distance, prediction=rule_prediction))):
                            shared_late_mismappers.update(late)
            if (is_realigned_selection or is_gene_selection) and (reason != "." or relative_mate):
                continue
            if relative_mate and reason not in {"relative_support", "min_support"}:
                continue
            if reason == "relative_support" and not (evidence.split_reads or evidence.discarded_reads
                                                      or raw_duplicate_mates or discordant_mismappers):
                early_ballot = mate_ballots.get(key)
                if early_ballot is not None and early_ballot[0] == discordant:
                    evidence.discarded_reads.update(early_ballot[1].values())
                    evidence.record_duplicate_mates(
                        name for name, status in early_ballot[1].items() if status == "duplicates")
            reporting_events = (gene_selection_events if is_gene_selection else
                                realigned_selection_events if is_realigned_selection else
                                selection_events if is_selection_mate and not relative_mate else
                                rejection_events if relative_mate else
                                rejection_events if reporting_rejection or is_rt_rejection else events)
            orientation = (gene_a, gene_b), _breakpoint_orientation(first, second)
            before_realign = reporting_events is realigned_selection_events and orientation in realigned_blacklisted_orientations
            if (reason == "." and key in selection_active_seeds and sites == ("exonic", "exonic")
                    and (before_realign or reporting_events is selection_events
                         and orientation in preblacklist_split_orientations)):
                # select_best compares active mates; the output also reports the
                # disposition of reads already filtered for mismatches or duplicates.
                raw = _reannotated_selection_evidence(
                    selection_gene_index, first, second, (gene_a, gene_b), mate_distance, by_gene)
                if raw.discordant_mates and raw.discarded_reads["mismatches"]:
                    evidence = raw
                    discordant = raw.discordant_mates
                    support = len(discordant)
                    raw_duplicate_mates = 0
                    if (before_realign or orientation in original_preblacklist_orientations
                            or orientation in reannotated_blacklisted_orientations):
                        reason = "select_best"
                        reporting_events = rejection_events
                    else:
                        reporting_events = competing_mate_events[orientation]
            if (reporting_events is selection_events and reason == "." and first.direction == second.direction
                    and key in inversion_seeds and sites == ("exonic", "exonic")
                    and ((gene_a, gene_b), _breakpoint_orientation(first, second)) in preblacklist_split_orientations):
                genes = gene_a, gene_b
                members = dict((name, status) for name, status, _ in _matching_discordant_mates(
                    inversion_index, first, second, genes, mate_distance, by_gene=by_gene))
                if len(members) < 300 and "mismatches" not in members.values():
                    active = {name for name, status in members.items() if status == "."}
                    duplicates = {name for name, status in members.items() if status == "duplicates"}
                    if active and duplicates:
                        evidence = Evidence(discordant_mates=active, exonic_support=evidence.exonic_support)
                        discordant = active
                        support = len(active)
                        preblacklist_duplicate_support[key] = duplicates
            if (reporting_events is selection_events and reason == "." and first.chrom == second.chrom
                    and first.direction != second.direction and gene_a != gene_b
                    and sites == ("exonic", "exonic") and not discordant_mismappers
                    and ((gene_a, gene_b), _breakpoint_orientation(first, second)) in preblacklist_split_orientations):
                # Original select_best ran before blacklist. Retain opposite-facing
                # alternatives when their pre-selection evidence has no sequence-filtered mates.
                # Inversion support needs the original early mate assignments first.
                genes = gene_a, gene_b
                duplicates = {name for name, _, _ in _matching_discordant_mates(
                    duplicate_mates_by_breakpoint, first, second, genes, mate_distance, by_gene=by_gene,
                )} - discordant
                if (duplicates and len(duplicates) + support < 300
                        and next(_matching_discordant_mates(
                            selection_mismatch_index, first, second, genes, mate_distance, by_gene=by_gene,
                        ), None) is None):
                    preblacklist_duplicate_support[key] = duplicates
            # Arriba checks its split-read lists before looking up splice sites.
            # A filtered split still occupies a list; mate-only evidence cannot be spliced.
            has_split_fragment = (evidence.split_reads or evidence.realigned_splits or evidence.merged_split_names
                                  or key in original_split_keys or evidence.adjacent_split_evidence
                                  or any(role < 2 for role, _ in evidence.filtered_fragments or ()))
            if (reason == "min_support" and not has_split_fragment and discordant
                    and first.chrom != second.chrom and not evidence.discarded_reads["duplicates"]
                    and duplicate_mates_by_breakpoint):
                # The original omits duplicate mates from support but keeps
                # their read annotations for rejected mate-only fusions.
                duplicate_names = {
                    name for name, _, _ in _matching_discordant_mates(
                        duplicate_mates_by_breakpoint, first, second, (gene_a, gene_b), mate_distance, by_gene=by_gene
                    ) if name not in discordant
                }
                if duplicate_names:
                    reads = dict.fromkeys(duplicate_names, "duplicates") | dict.fromkeys(discordant, ".")
                    retained = frozenset(name for name, status in _retained_reannotated_mates(reads)
                                         if status == "duplicates")
                    evidence.discarded_reads["duplicates"] = len(retained)
                    evidence.record_duplicate_mates(retained)
                    evidence.filtered_mate_strand_members = retained
            if (first.chrom == second.chrom and discordant and not discordant_mismappers
                    and evidence.filtered_mate_strand_members is None
                    and (reason == "blacklist" and has_split_fragment
                         or reason == "min_support" and not has_split_fragment)):
                indexed = selection_gene_index
                mate_group = (gene_a, gene_b, first.chrom, first.direction, second.chrom, second.direction)
                if reason == "min_support":
                    if mate_group in inversion_index:
                        indexed = inversion_index
                    elif mate_group in minimum_mate_index:
                        indexed = minimum_mate_index
                original = _reannotated_selection_evidence(indexed, first, second, (gene_a, gene_b),
                                                           mate_distance, by_gene, exact=bool(has_split_fragment))
                retained = original.filtered_mate_strand_members
                # Only replace a known membership list with the original
                # equivalent count. The sorted duplicate owner may differ.
                if (retained and len(original.discordant_mates) == len(discordant)
                        and discordant <= original.discordant_mates | retained):
                    evidence.discordant_mates = discordant = original.discordant_mates
                    evidence.discarded_reads.update(original.discarded_reads)
                    evidence.filtered_mate_strand_members = retained
                    evidence.filtered_fragments = {member for member in evidence.filtered_fragments or ()
                                                   if member[0] < 2}
                    evidence.duplicate_members = (
                        {item for item in evidence.duplicate_members or () if item[0] < 2}
                        | (original.duplicate_members or set())) or None
                    raw_duplicate_mates = 0
            if raw_duplicate_mates:
                evidence.discarded_reads["duplicates"] += raw_duplicate_mates
            confidence_spliced = (False, False)
            if confirmed_splice is not None:
                confidence_spliced = confirmed_splice
            elif has_split_fragment:
                confidence_spliced = (_confidence_splice(first, sites[0], by_gene[gene_a]),
                                      _confidence_splice(second, sites[1], by_gene[gene_b]))
            strands = _strand_reverse(by_gene[gene_a], first.chrom), _strand_reverse(by_gene[gene_b], second.chrom)
            compatible = (None not in strands and
                          (strands[0] == strands[1]) == (first.direction != second.direction))
            row = dict(first=first, second=second, genes=(gene_a, gene_b), reason=reason, split=split,
                               genomic_swapped=(contig_order.get(first.chrom, len(contig_order)) >
                                                contig_order.get(second.chrom, len(contig_order))),
                               map_position=map_positions.get(key, len(map_positions)),
                               splice_orientation_compatible=compatible,
                               evidence=evidence, late_readthrough_filter=late_readthrough_filter, blacklist_match=blocked,
                               support=support, discordant=len(discordant), expected=expected, sites=sites,
                               event=event, genomic=genomic_match,
                               recovered=("internal_tandem_duplication" if itd_recovered else
                                          "known_fusions" if known_event and reason == "." else "."),
                               overlapping_genes=_both_breakpoints_overlap_genes(first, second, (gene_a, gene_b), by_gene),
                               distance=abs(second.position - first.position),
                               raw_support=support + sum(evidence.discarded_reads.values()),
                               cover=cover,
                               confidence_spliced=confidence_spliced, has_split_fragment=bool(has_split_fragment),
                               prefilter_sites=prefilter_sites,
                               confidence_cover=directional_cover,
                               crosses_gene_boundary=_breakpoint_in_partner_gene(first, second, gene_a, gene_b, by_gene))
            # In-vitro filtering precedes short-anchor and coverage checks. Only
            # spliced events from these three earlier filters can be reclassified.
            earlier = reason in {"min_support", "relative_support", "homopolymer"}
            if (rt_threshold is not None and "in_vitro" not in filters_disabled
                    and (earlier or reason in {".", "short_anchor", "end_to_end", "no_coverage"}
                         or reason == "blacklist" and genomic_match is None)
                    and not _mate_selection_expression_allows(first, second, row["genes"], bins,
                                                              chimeric_counts, rt_threshold)):
                spliced = (confirmed_splice if confirmed_splice is not None else
                           _read_confirmed_splice_flags(row, by_gene, contig_order, mate_strands,
                                                        mate_seed_exons, mate_ballots))
                spliced = _rt_splice_flags(reason, spliced)
                if spliced is not None and _in_vitro_event(
                        row, bins, chimeric_counts, rt_threshold, pair_counts, clipped_ends, spliced):
                    row["reason"] = "in_vitro"
            if reporting_events is events:
                _defer_before_selection(row)
            reporting_events.append(row)
            if deferred_realign is not None:
                deferred_mismappers.append((row, deferred_realign))

        for evidence, names in early_minimum_rejections:
            if shared := names & shared_late_mismappers:
                evidence.discarded_reads["mismappers"] += len(shared)

        def filter_late_fusions(rows):
            indexed = {gene for row in rows if row["reason"] == "." and row["genes"][0] != row["genes"][1]
                       for gene in row["genes"]}
            windows = SeedWindows(indexed, by_gene,
                                  dict(zip(fasta.references, fasta.lengths, strict=True)), seed_padding)
            if "homologs" not in disabled:
                _filter_homologous_candidates(rows, fasta, by_gene, max_homolog_identity, windows)
                _filter_intergenic_homologs(rows, rejection_events, fasta, by_gene, flanks, max_homolog_identity,
                                           windows)
            _filter_deferred_split_mismappers(deferred_mismappers, max_mismapper_fraction)
            if late_queries is not None:
                aligner = FusionRealigner(fasta, by_gene, mate_distance, seed_windows=windows)
                late_queries.apply(rows, rejection_events, aligner, max_mismapper_fraction, indexed)

        genomic_filter_viral = viral_filters[0] if require_genomic_support and "no_genomic_support" not in disabled else None
        split_winners = set()
        def isoform_splice_flags(row):
            if "read_confirmed_splice_flags" not in row:
                row["read_confirmed_splice_flags"] = (row["confidence_spliced"] if row["evidence"].assembled
                    else _read_confirmed_splice_flags(row, by_gene, contig_order, mate_strands, mate_seed_exons,
                                                       mate_ballots))
            return row["read_confirmed_splice_flags"]

        events.sort(key=lambda row: row["map_position"])
        selection_rejections = []
        pending_genomic = []

        def collect_selection_peers():
            # Freeze reconstructed selection outcomes before computing
            # confidence, alongside the original map's other breakpoints.
            for competitors in competing_mate_events.values():
                # A stronger eligible mate-only breakpoint suffices to rule out a
                # competitor even when the split evidence did not survive annotation.
                _select_best_breakpoints(competitors)
                selection_rejections.extend(row for row in competitors if row["reason"] == "select_best")
            selection_rejections.extend(_select_best_mate_rejections(
                selection_events, split_winners, preblacklist_duplicate_support))
            for row in realigned_selection_events:
                first, second, genes = row["first"], row["second"], row["genes"]
                if (genes, _orientation_key(row)) not in realigned_blacklisted_orientations:
                    continue
                evidence = row["evidence"]
                duplicates = {name for name, _, _ in _matching_discordant_mates(
                    duplicate_mates_by_breakpoint, first, second, genes, mate_distance, by_gene=by_gene,
                )} - evidence.discordant_mates
                if (not duplicates or len(duplicates) + row["support"] >= 300
                        or next(_matching_discordant_mates(
                            selection_mismatch_index, first, second, genes, mate_distance, by_gene=by_gene,
                        ), None) is not None):
                    continue
                row["reason"] = "select_best"
                row["raw_support"] += len(duplicates)
                evidence.discarded_reads["duplicates"] += len(duplicates)
                evidence.record_duplicate_mates(duplicates)
                evidence.filtered_mate_strand_members = frozenset(duplicates)
                selection_rejections.append(row)
            mate_only_gene_events = defaultdict(list)
            for row in gene_selection_events:
                orientation = row["genes"], _orientation_key(row)
                if orientation in reannotated_blacklisted_orientations:
                    row["reason"] = "select_best"
                    selection_rejections.append(row)
                elif orientation in mate_only_gene_orientations:
                    mate_only_gene_events[orientation].append(row)
            for orientation, rows in mate_only_gene_events.items():
                if len(rows) < 2:
                    continue
                _select_best_breakpoints(rows)
                winner = next((row for row in rows if row["reason"] == "."), None)
                if winner is None or winner["support"] <= known_mate_only_support[orientation]:
                    continue
                pending_genomic.append((winner, rows))
            return [*selection_rejections, *(r for _, group in pending_genomic for r in group)]

        _retain_isoforms(events, min_spliced=min_spliced_events, disabled=disabled, genomic_filter_viral=genomic_filter_viral,
                         split_winners=split_winners if selection_events else None, spliced_vote=spliced_vote,
                         isoform_splice_flags=isoform_splice_flags, genomic_available=genomic_sv is not None,
                         late_filters=filter_late_fusions, selection_flanks=flanks, by_gene=by_gene,
                         rejected_peers=rejection_events, selection_peers=collect_selection_peers)
        for winner, rows in pending_genomic:
            if winner["reason"] == "no_genomic_support":
                selection_rejections.extend(rows)
        events.extend(rejection_events)
        events.extend(selection_rejections)
        events.sort(key=lambda row: row["map_position"])
        assign_fusion_confidence(events)

        # A split assigned only to an event that failed the genomic support
        # check must not reenter another event through the nearby-read search.
        excluded_splits = set()
        for row in events:
            if row["reason"] == "no_genomic_support":
                excluded_splits.update(row["evidence"].split_reads)
        if excluded_splits:
            for row in events:
                if row["reason"] == ".":
                    excluded_splits.difference_update(row["evidence"].split_reads)

        @lru_cache(maxsize=32768)
        def reported_site(point, site, gene):
            return _reported_site(point, site, by_gene[gene])

        ranked = iter(_rank_published_fusions([row for row in events if row["reason"] == "."],
                                             by_gene, contig_order))
        for event_row in events:
            row = next(ranked) if event_row["reason"] == "." else event_row
            first, second = row["first"], row["second"]
            gene_a, gene_b = row["genes"]
            reason, genomic_match = row["reason"], row["genomic"]
            a_label, b_label = (f"{point.chrom}:{point.position + 1}" for point in (first, second))
            internal_ids = tuple(g[0] if len(g) == 2 else f"{g[0]}@{g[2]}" for g in (gene_a, gene_b))
            fusion_id = "|".join((*internal_ids, a_label, b_label, first.direction, second.direction))
            split, sites, cover = row["split"], row["sites"], row["confidence_cover"]
            sites_for_orientation = row.get("prefilter_sites") or sites
            published_type = _reported_fusion_type(first, second, (gene_a, gene_b), sites_for_orientation, by_gene)
            # Keep the coordinate-based ID stable while publishing in transcript order.
            first_roles = _donor_roles(first, by_gene[gene_a])
            second_roles = _donor_roles(second, by_gene[gene_b])
            second_is_donor = first_roles == {False} and second_roles == {True}
            if (sites_for_orientation[0] == "splice-site" and sites_for_orientation[1] != "splice-site"
                    and len(first_roles) == 1):
                second_is_donor = False in first_roles
            elif (sites_for_orientation[1] == "splice-site" and sites_for_orientation[0] != "splice-site"
                  and len(second_roles) == 1):
                second_is_donor = True in second_roles
            evidence_audit = {}
            strand_labels = _published_strand_labels(
                row, by_gene, contig_order, False, mate_strands, audit=evidence_audit,
                mate_seed_exons=mate_seed_exons, mate_ballots=mate_ballots,
            )
            observed_order = _observed_transcript_order(row, by_gene, contig_order, evidence_audit, strand_labels)
            if observed_order is not None:
                second_is_donor, strand_labels = observed_order
            elif (gene_a == gene_b and first.direction == second.direction
                  and "splice-site" not in sites_for_orientation and evidence_audit["strand_evidence"] == "read_vote"):
                # For an intragenic inversion, gene annotation gives the same
                # role to both ends. Arriba's predict_transcript_start uses
                # the breakend whose predicted strand agrees with the gene.
                for side, (point, label) in enumerate(zip((first, second), strand_labels, strict=True)):
                    gene_strand, predicted = label.split("/")
                    if gene_strand == predicted and gene_strand in {"+", "-"}:
                        donor = (gene_strand == "-") == (point.direction == "upstream")
                        second_is_donor = bool(side) if donor else not side
                        break
            if second_is_donor:
                first, second = second, first
                gene_a, gene_b = gene_b, gene_a
                a_label, b_label = b_label, a_label
                split, sites, cover = split[::-1], sites[::-1], cover[::-1]
                sites_for_orientation = sites_for_orientation[::-1]
                if genomic_match is not None:
                    genomic_match = genomic_match[::-1]
            genomic_labels = ((".", ".") if genomic_match is None else
                              (f"{first.chrom}:{genomic_match[0] + 1}", f"{second.chrom}:{genomic_match[1] + 1}"))
            reported_genomic = genomic_labels if genomic_match is None else tuple(
                f"{label}({abs(point.position - matched)})"
                for label, point, matched in zip(genomic_labels, (first, second), genomic_match, strict=True))
            cover = tuple(count if count >= 0 else "." for count in cover)
            name_a, identifier_a = _reported_gene(gene_a, first, flanks)
            name_b, identifier_b = _reported_gene(gene_b, second, flanks)
            if second_is_donor:
                strand_labels = strand_labels[::-1]
            report_sites = sites_for_orientation
            if (isoform_sites := row.get("isoform_splice_flags")) is not None:
                # output_fusions.cpp computes both sites before swapping
                # columns. The isoform ballots still refer to the seed order.
                report_sites = _reported_isoform_sites(row["sites"], isoform_sites,
                                                       second_is_donor=second_is_donor)
            elif (row.get("prefilter_sites") is None and evidence_audit["strand_evidence"] == "read_vote"
                  and row["evidence"].split_reads):
                # Arriba also reports a near-terminal splice when the exon
                # boundary is coding and the predicted and gene strands agree.
                report_sites = tuple(
                    "splice-site" if site == "exonic" and strand in {"+/+", "-/-"}
                    and _terminal_coding_splice(point, by_gene[gene]) else site
                    for point, gene, site, strand in zip((first, second), (gene_a, gene_b),
                                                         sites, strand_labels, strict=True)
                )
            fields = (name_a, name_b, a_label, b_label, first.direction, second.direction,
                      sum(split), row["discordant"], reason, fusion_id, identifier_a, identifier_b,
                      *split, *sites, row["event"], row["confidence"], f"{row['expected']:.6g}",
                      *genomic_labels, *cover, row["recovered"],
                      reported_site(first, report_sites[0], gene_a), reported_site(second, report_sites[1], gene_b),
                      published_type, _reported_filters(row, cleared_itd_filters), *reported_genomic)
            annotations = (optional.columns((first, second), (gene_a, gene_b), strand_labels, sum(split),
                                            mate_distance) if optional is not None else _NO_OPTIONAL_ANNOTATIONS)
            if reason != ".":
                failed.writerow((*fields, *_NO_TRANSCRIPT, ".", *strand_labels, *annotations))
                continue
            ordered_reads = _ordered_fragment_names(row, contig_order, published_type == "duplication/ITD")
            read_identifiers = ",".join(map(original_qname, ordered_reads)) or "."
            published_rows.append((fusion_id, fields, read_identifiers, strand_labels, annotations))
            # The original only suppresses assembly when the orientation or
            # the transcript start is ambiguous. Mate-only events get ellipses.
            if not evidence_audit.get("transcript_start_ambiguous") and all(
                    not label.endswith("/.") for label in strand_labels):
                support = row["evidence"]
                sources = [support]
                if published_type == "duplication/ITD":
                    sources = [other for _, other in support.adjacent_split_evidence or ()] + sources
                # A locally reconstructed ITD is absent from the BAM even
                # when its original (read name, HI) pair is present.
                # A single chimeric hit can be secondary HI=1, with ordinary
                # primary alignments under another HI of the same QNAME.
                selected_hits = dict.fromkeys(ordered_reads, 1)
                selected_hits.update((name, selected_mate_hits[name]) for name in ordered_reads
                                     if name in selected_mate_hits)
                selected_hits.update((name, hit) for source in sources
                                     for (role, name), hit in (source.selected_hits or {}).items()
                                     if source is support or role < 2)
                tandem_hits = {name: hit for source in sources
                               for (_, name), hit in (source.tandem_hits or {}).items()}
                readthrough_hits = {name: hit for source in sources
                                    for (_, name), hit in (source.readthrough_hits or {}).items()}
                # Adjacent ITDs donate only their split lists. Duplicate
                # ownership was resolved globally, before those transfers.
                duplicate_names = frozenset(
                    name for source in sources for role, name in source.duplicate_members or ()
                    if source is support or role < 2)
                mate_names = support.discordant_mates.difference(support.split_reads)
                mate_names.update(name for role, name in support.filtered_fragments or () if role == 2)
                for name in mate_names:
                    if pair := protein_mate_pairs.get((original_qname(name), selected_hits.get(name, 1))):
                        readthrough_hits.setdefault(name, pair)
                protein_targets.append(FusionProteinTarget(
                    fusion_id, (first, second), (by_gene[gene_a], by_gene[gene_b]), gene_a != gene_b,
                    frozenset(ordered_reads), ordered_support=ordered_reads, assigned_mates=frozenset(mate_names),
                    selected_hits=selected_hits, tandem_hits=tandem_hits,
                    readthrough_hits=readthrough_hits,
                    duplicate_names=duplicate_names,
                    first_genomic_side=int((contig_order.get(first.chrom, len(contig_order)), first.position) >
                                           (contig_order.get(second.chrom, len(contig_order)), second.position)),
                    donor_reverse=strand_labels[0].endswith("/-"),
                    tandem=_short_itd(row["first"], row["second"], *row["genes"]),
                ))
        transcripts = {}
        for call in fusion_protein_calls(bam, fasta, protein_targets, exon_boundaries=exon_boundaries,
                                         external_duplicate_marking=external_duplicate_marking,
                                         deduplicate="duplicates" not in disabled,
                                         excluded_splits=excluded_splits, fill_sequence_gaps=fill_sequence_gaps):
            transcripts[call.identifier] = (call.donor or ".", call.acceptor or ".",
                                            call.protein[2] if call.protein is not None else ".",
                                            call.transcript_sequence, call.peptide_sequence)
            if call.protein is None or call.protein[2] in {".", "stop-codon"} or not call.protein[0]:
                continue
            protein, boundary, frame, stop = call.protein
            stop_label = "yes" if stop else "no"
            acceptor = call.acceptor or "."
            amino.write(f">{call.identifier}|{call.donor}--{acceptor}|{frame}|{stop_label}|"
                        f"junction_aa={boundary}\n{protein}\n")
        for identifier, fields, read_identifiers, strand_labels, annotations in published_rows:
            passed.writerow((*fields, *transcripts.get(identifier, _NO_TRANSCRIPT), read_identifiers, *strand_labels, *annotations))
