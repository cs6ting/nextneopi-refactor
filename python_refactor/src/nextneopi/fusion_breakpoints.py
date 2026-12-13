"""Collect RNA fusion candidates from STAR chimeric BAM evidence."""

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
from math import exp, floor, lgamma, log, log1p
from multiprocessing import get_context
from pathlib import Path
import re

from pysam import AlignmentFile, FastaFile, VariantFile

from .coding_sequence import COMPLEMENT, translate
from .fusion_relative_partners import relative_partner_graph as _relative_partner_graph
from .fusion_confidence import (
    assign_fusion_confidence, direction_window, filter_fusions_without_genomic_support, fragment_coverage,
)
from .fusion_annotation_cache import cached_gene_annotation
from .fusion_contig_filters import contig_filter_reason, contig_matches, contig_patterns, viral_contig_filters
from .fusion_protein_output import FusionProteinTarget, fusion_protein_calls
from .fusion_realign import FusionRealigner
from .transcript_consequences import transcript_models

try:
    import numpy as np

    from ._fusion_seed_array import has_repeated_trimer, homologous_by_sampled_words
except ImportError:
    has_repeated_trimer = None
    homologous_by_sampled_words = None


_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
_BIN = 65536
_COVERAGE_WINDOW = 20
_PARALLEL_FUSION_SCAN_MIN_BAM_BYTES = 64 * 1024
_COVERAGE_SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800
_REFERENCE_TILE_SIZE = 8192
_HOMOLOGY_BASE_CODES = bytes.maketrans(b"ACGTN", bytes(range(5)))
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
# The workflow supplies neither a tag list nor a protein domain annotation.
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
    excluded_mate_contigs: bool = False
    filtered_mate_pair: bool = False
    overlapping_tandem_reads: set[str] | None = None
    filtered_fragments: set[tuple[int, str]] | None = None
    adjacent_split_evidence: list[tuple[int, "Evidence"]] | None = None
    realigned_splits: set[tuple[int, str]] | None = None
    late_realign_anchors: dict[str, tuple[tuple[int, int, int], tuple[int, int]]] | None = None
    strand_votes: dict[tuple[int, str], bool | None] | None = None
    strand_exonic: int = 0
    filtered_mate_strand_members: frozenset[str] | None = None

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

    def discard(self, reason: str, name: str, role: int) -> None:
        self.discarded_reads[reason] += 1
        self.retain_filtered_fragment(role, name)
        if reason == "mismappers" and role < 2:
            if self.realigned_splits is None:
                self.realigned_splits = set()
            self.realigned_splits.add((role, name))

    def retain_late_realign_split(self, name, anchors, spans):
        if self.late_realign_anchors is None:
            self.late_realign_anchors = {}
        previous = self.late_realign_anchors.get(name)
        if previous is None or min(anchors[:2]) > min(previous[0][:2]):
            self.late_realign_anchors[name] = anchors, spans

    def restore_splits_below_minimum(self, minimum):
        pending = self.late_realign_anchors
        if (not pending or self.adjacent_split_evidence
                or len(self.split_reads.keys() | pending.keys()) >= minimum
                or self.discarded_reads != {"mismappers": len(pending)}):
            return
        for name, (anchors, spans) in pending.items():
            self.add(name, *anchors, spans=spans)
            self.filtered_fragments.remove((anchors[2], name))
            self.realigned_splits.remove((anchors[2], name))
        del self.discarded_reads["mismappers"]
        self.exonic_support = True


class _FusionReference:
    """Cache nearby indexed reference lookups while scanning fusion evidence."""

    def __init__(self, fasta):
        self._fasta = fasta
        self.references, self.lengths = fasta.references, fasta.lengths
        self._tile = lru_cache(maxsize=384)(self._read_tile)

    def _read_tile(self, contig, start):
        return self._fasta.fetch(contig, start, start + _REFERENCE_TILE_SIZE)

    def fetch(self, contig, start, stop):
        base = start - start % _REFERENCE_TILE_SIZE
        if 0 <= start < stop <= base + _REFERENCE_TILE_SIZE and stop - start < 2048:
            return self._tile(contig, base)[start - base:stop - base]
        return self._fasta.fetch(contig, start, stop)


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


def _split_pairs(read, primary: Segment, min_mapq: int, supplementary=None):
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
        left, right = sorted((primary, other), key=lambda part: (part.query_start, part.query_end))
        if left.query_start < right.query_start and left.query_end < right.query_end:
            yield left, right, 0 if left is primary else 1


def _low_entropy(sequence, segments, *, reverse=False):
    length = len(sequence)
    if reverse:
        # The first occurrence wins when identical k-mers overlap, so scan in CIGAR order.
        sequence = sequence.translate(COMPLEMENT)[::-1]
        aligned = ((length - segment.query_end, length - segment.query_start) for segment in segments)
    else:
        aligned = ((segment.query_start, segment.query_end) for segment in segments)
    ranges = ((0, length), *aligned)
    limits = tuple(max(1, int((stop - start) * 0.2 + 0.5)) for start, stop in ranges)
    if has_repeated_trimer is not None and sequence.isascii():
        bases = sequence.encode("ascii")
        if not bases.translate(None, b"ACGTN"):
            windows = np.array([(start, stop, limit) for (start, stop), limit in zip(ranges, limits, strict=True)],
                               dtype=np.int64)
            return bool(has_repeated_trimer(bases.translate(_HOMOLOGY_BASE_CODES), windows))
    occurrences = [Counter() for _ in ranges]
    next_position = {}
    for start in range(len(sequence) - 3):
        trimer = sequence[start:start + 3]
        if "N" in trimer or start < next_position.get(trimer, 0):
            continue
        next_position[trimer] = start + 3
        for (first, last), limit, counts in zip(ranges, limits, occurrences, strict=True):
            if first <= start + 1 and start < last:
                counts[trimer] += 1
                if counts[trimer] >= limit:
                    return True
    return False


def _positional_duplicate_key(first, second):
    return tuple(sorted((first.unclipped_start(), second.unclipped_start())))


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


def _mismatch_outlier(length, edits, genome_size, pvalue_cutoff):
    if not length:
        return False
    if edits > length:
        return True
    log_coefficient = lgamma(length + 1) - lgamma(edits + 1) - lgamma(length - edits + 1)
    log_binomial = log_coefficient + edits * log(0.01) + (length - edits) * log1p(-0.01)
    if pvalue_cutoff and log_binomial < log(pvalue_cutoff):
        return True
    if not edits or not genome_size:
        return False
    log_hit_probability = log(genome_size) - (length - edits) * log(4)
    if log_hit_probability >= 0:
        return True
    log_no_hit = (log(-log1p(-exp(log_hit_probability))) if log_hit_probability > -20 else log_hit_probability)
    return log_coefficient + log_no_hit > log(-log1p(-0.01))


def _mismatch_filter(fasta, segment, sequence, point, *, genome_size, pvalue_cutoff, multimap):
    length, edits = _mismatch_counts(fasta, segment, sequence, point)
    return _mismatch_outlier(length, edits + 2 * multimap, genome_size, pvalue_cutoff)


def _homopolymer(sequence: str, join: int) -> bool:
    lo, hi = max(0, join - 5), min(len(sequence), join + 5)
    return any(sequence[start] in "ACGT" and sequence[start:start + 6] == sequence[start] * 6
               for start in range(lo, hi - 5))


def _gene_bins(models):
    by_gene = defaultdict(list)
    bounds = {}
    for tx in models.values():
        if not tx.exons:
            continue
        gene = tx.metadata.get("gene_id", tx.name), tx.metadata.get("gene_name", tx.name)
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


def _aligned_gene_annotation(segment, bins, by_gene, *, raw_discordant_splice=False, original_breakends=False,
                             splice_only=False):
    if segment is None:
        return set()
    start, end = segment.start, segment.end - 1
    endpoint_width = 1 if start == end else 3

    def endpoint_exons(lo, hi):
        genes = {gene for position in range(lo, hi) for gene in _genes(bins, segment.chrom, position)}
        return {
            (gene, tx.name, left, right)
            for gene in genes for tx in by_gene[gene] if tx.chrom == segment.chrom
            for left, right in tx.exons if left < hi and right > lo
        }

    first = endpoint_exons(start, start + endpoint_width)
    last = endpoint_exons(end - endpoint_width + 1, end + 1)
    genes = {gene for gene, *_ in (first & last) or (first | last)}
    if not genes or (len(genes) == 1 and not splice_only):
        return genes

    # Prefer genes whose exon boundaries explain the first informative clip or splice.
    position = start
    for index, (size, operation) in enumerate(segment.operations):
        if original_breakends or splice_only:
            if operation == "N":
                boundaries = ((position, "downstream"), (position + size, "upstream"))
            elif operation in "SH":
                boundaries = ((position, "upstream" if index == 0 else "downstream"),)
            else:
                boundaries = ()
            compatible = {gene for gene in genes if any(
                _alignment_splice_boundary(segment.chrom, boundary, direction, by_gene[gene])
                for boundary, direction in boundaries
            )}
            if compatible:
                return compatible
            if operation in "MDN=X":
                position += size
            continue
        if operation == "N":
            if raw_discordant_splice:
                compatible = {
                    gene for gene in genes
                    if _alignment_splice_boundary(segment.chrom, position, "downstream", by_gene[gene])
                    or _alignment_splice_boundary(segment.chrom, position + size, "upstream", by_gene[gene])
                }
                if compatible:
                    return compatible
            boundaries = ((position - 1, "downstream"), (position + size, "upstream"))
        elif operation in "SH":
            boundaries = ((position, "upstream"),) if index == 0 else ((position - 1, "downstream"),)
        else:
            boundaries = ()
        compatible = {
            gene for gene in genes if any(
                _site(Breakpoint(segment.chrom, boundary + offset, direction), by_gene[gene]) == "splice-site"
                for boundary, direction in boundaries for offset in range(-2, 3)
            )
        }
        if compatible:
            return compatible
        if operation in "MDN=X":
            position += size
    return set() if splice_only else genes


def _alignment_splice_boundary(chrom, position, direction, models):
    # Coding single-exon and coding terminal boundaries can explain an alignment
    # splice even when that boundary does not classify a fusion as splice-supported.
    upstream = direction == "upstream"
    for tx in models:
        if tx.chrom != chrom:
            continue
        terminal = (len(tx.exons) - 1 if tx.reverse else 0) if upstream else (0 if tx.reverse else len(tx.exons) - 1)
        for index, (lo, hi) in enumerate(tx.exons):
            edge = lo if upstream else hi - 1
            if abs(edge - position) > 2:
                continue
            if index != terminal or any(
                start <= edge < stop or len(tx.exons) == 1 and start < hi and stop > lo
                for start, stop, _ in tx.cds
            ):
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


def _extension_matches(fasta, sequence: str, aligned: Segment, *, before: bool) -> bool:
    sequence = sequence.translate(COMPLEMENT)[::-1] if aligned.reverse else sequence
    length = len(sequence)
    qlo, qhi = ((length - aligned.query_end, length - aligned.query_start) if aligned.reverse
                else (aligned.query_start, aligned.query_end))
    if not 0 <= qlo <= qhi <= length:
        return False
    if before != aligned.reverse:
        sample = sequence[max(0, qlo - 25):qlo]
        start = aligned.start - len(sample)
    else:
        sample = sequence[qhi:qhi + 25]
        start = aligned.end
    if len(sample) < 8 or start < 0 or aligned.chrom not in fasta.references:
        return False
    expected = fasta.fetch(aligned.chrom, start, start + len(sample)).upper()
    return (len(expected) == len(sample)
            and sum(a == b and a in "ACGT" for a, b in zip(sample, expected, strict=True)) * 10 >= 7 * len(sample))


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
    return segment is not None and point.chrom == segment.chrom and any(
        start <= point.position < stop for start, stop in segment.blocks
    )


def _overlaps_exon(segment, transcripts):
    return segment is not None and any(
        lo < stop and start < hi for tx in transcripts if tx.chrom == segment.chrom
        for lo, hi in tx.exons for start, stop in segment.blocks
    )


def _proximal_read_through(left, right, gene_a, gene_b, by_gene, distance: int = 10_000) -> bool:
    if left.chrom != right.chrom or left.direction != "downstream" or right.direction != "upstream":
        return False
    a = [tx.bounds for tx in by_gene[gene_a] if tx.chrom == left.chrom]
    b = [tx.bounds for tx in by_gene[gene_b] if tx.chrom == right.chrom]
    return ((a and right.position < max(end for _, end in a) + distance)
            or (b and left.position >= min(start for start, _ in b) - distance)) or False


def _mate_key(read, *, counterpart=False):
    own = read.reference_id, read.reference_start
    mate = read.next_reference_id, read.next_reference_start
    hit = read.get_tag("HI") if read.has_tag("HI") else 1
    if counterpart:
        return read.query_name, hit, not read.is_read1, mate, own
    return read.query_name, hit, read.is_read1, own, mate


def _candidate_terminal_clip(read):
    ops = read.cigartuples
    return bool(ops and any(operation == 4 and length >= 12 for operation, length in (ops[0], ops[-1])))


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
    if lower < 0:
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


def _same_coding_exon(left, right, models):
    return any(tx.chrom == left.chrom and any(lo <= left.position <= right.position < hi for lo, hi, _ in tx.cds)
               for tx in models)


def _split_read_mates(source, min_mapq, mate_sequences=None):
    # STAR can omit MC. Recover the other mate's complete CIGAR, including
    # splices and clipping, without retaining ordinary alignments in memory.
    pending = {}
    supplementary = defaultdict(set)
    for read in source.fetch(until_eof=True, multiple_iterators=True):
        if read.is_unmapped or read.is_qcfail or (read.is_paired and read.mate_is_unmapped):
            continue
        if read.is_supplementary:
            if read.reference_end is not None:
                supplementary[_mate_key(read)[:3]].add(
                    (read.reference_name, read.reference_start, read.reference_end, read.is_reverse)
                )
        elif (read.is_paired and not read.mate_is_unmapped and read.next_reference_id >= 0
              and read.mapping_quality >= min_mapq):
            split = read.has_tag("SA")
            if split and mate_sequences is not None:
                pending[_mate_key(read, counterpart=True)] = True
            elif (split and not read.has_tag("MC")
                  or read.is_proper_pair and _candidate_terminal_clip(read)):
                pending.setdefault(_mate_key(read, counterpart=True), False)
    segments = {}
    if not pending:
        return segments, supplementary
    mate_locations = {key[3] for key in pending}
    for read in source.fetch(until_eof=True, multiple_iterators=True):
        if (read.reference_id, read.reference_start) not in mate_locations:
            continue
        if (not read.is_paired or read.is_unmapped or read.mate_is_unmapped
                or read.is_supplementary or read.is_qcfail):
            continue
        key = _mate_key(read)
        if key in pending:
            segment = _segment(read.reference_name, read.reference_start, read.is_reverse, read.cigarstring or "")
            if segment is not None:
                segments[key] = segment
                if pending.pop(key) and read.query_sequence:
                    mate_sequences[key] = segment, read.query_sequence.upper()
                if not pending:
                    break
    return segments, supplementary


def _tandem_alignments(source, mates, fasta, min_mapq):
    chosen = {}
    refs = frozenset(fasta.references)
    for read in source.fetch(until_eof=True, multiple_iterators=True):
        if (read.is_unmapped or read.is_supplementary or read.is_secondary or read.is_qcfail
                or read.mapping_quality < min_mapq or read.has_tag("SA")
                or read.is_paired and (not read.is_proper_pair or read.mate_is_unmapped)
                or read.reference_name not in refs or not _candidate_terminal_clip(read)):
            continue
        primary = _segment(read.reference_name, read.reference_start, read.is_reverse, read.cigarstring or "",
                           read.get_tag("NM") if read.has_tag("NM") else 0)
        if primary is None:
            continue
        key = _mate_key(read)
        mate = mates.get(_mate_key(read, counterpart=True))
        # Arriba attempts paired tandem realignment only after collating opposite-strand mates.
        if read.is_paired and (mate is None or mate.reverse == primary.reverse):
            continue
        alignment = _tandem_split(read, primary, mate, fasta)
        if alignment is not None:
            chosen[key[:2]] = key, alignment
    return {key: alignment for key, alignment in chosen.values()}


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

    def find(self, chrom, forward_start, reverse_end):
        if chrom not in self.chromosomes:
            intervals = self.unindexed.pop(chrom, None)
            if intervals is None:
                return None
            self.chromosomes[chrom] = self._build(intervals)
        boundaries, spans = self.chromosomes[chrom]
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


def _proper_readthroughs(source, bins, min_mapq):
    def eligible(read):
        return (read.is_paired and read.is_proper_pair and not
                (read.is_unmapped or read.mate_is_unmapped or read.is_supplementary or
                 read.is_secondary or read.is_qcfail or read.has_tag("SA"))
                and read.is_reverse != read.mate_is_reverse and read.reference_id == read.next_reference_id
                and read.mapping_quality >= min_mapq and read.query_length and read.reference_end is not None)

    gene_boundaries = _ReadthroughBoundaries(bins)
    reverse_ends = {}
    for read in source.fetch(until_eof=True, multiple_iterators=True):
        if read.is_reverse and eligible(read):
            boundary = _proper_readthrough_boundaries(read.reference_name, read.next_reference_start,
                                                      read.reference_end, gene_boundaries)
            if boundary is not None:
                reverse_ends[_mate_key(read, counterpart=True)] = read, boundary
    result = {}
    if not reverse_ends:
        return result
    forward_locations = {key[3] for key in reverse_ends}
    for read in source.fetch(until_eof=True, multiple_iterators=True):
        if (read.reference_id, read.reference_start) not in forward_locations:
            continue
        if read.is_reverse or not eligible(read):
            continue
        key = _mate_key(read)
        entry = reverse_ends.pop(key, None)
        if entry is None:
            continue
        reverse, boundary = entry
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
        if not pair:
            result[key] = (), None, None
            result[_mate_key(reverse)] = (), None, None
        elif pair[0] is not None and pair[1] is not None and partner is not None:
            split, mate = (reverse, read) if pair[0].reverse else (read, reverse)
            result[_mate_key(split)] = pair, partner, _forward_bases(mate, partner)
    return result


def _readthroughs_from_bam(bam, bins, min_mapq):
    with AlignmentFile(str(bam), "rb") as source:
        return _proper_readthroughs(source, bins, min_mapq)


def _collect(bam: Path, reference: Path, bins, by_gene, min_mapq: int,
             interesting_contigs: tuple[str, ...], viral_filters, disabled, mismatch_pvalue, external_duplicate_marking,
             mate_distance, *, mate_exonic_evidence=None, chimeric_gene_reads=None, readthrough_names=None,
             duplicate_mate_rows=None, parallel_scan=False, in_vitro_mates=None, in_vitro_mismatches=None,
             selection_mismatches=None, selection_seed_geometry=None, lexical_owners=None,
             gene_selection_mates=None, gene_selection_splits=None, original_split_reads=None,
             minimum_mate_rows=None, mate_strands=None, mate_seed_exons=None, spliced_multihits=None):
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
    mapped = 0
    expression = Counter()
    duplicate_owners = {}
    tandem_duplicate_owners = {}
    positional_duplicates = "duplicates" not in disabled and not external_duplicate_marking
    filter_entropy = "low_entropy" not in disabled
    with AlignmentFile(str(bam), "rb") as source, FastaFile(str(reference)) as raw_fasta:
        fasta = _FusionReference(raw_fasta)
        realigner = FusionRealigner(fasta, by_gene, mate_distance + 150) if "mismappers" not in disabled else None
        mate_sequences = {} if realigner is not None or filter_entropy else None
        # Readthrough detection has its own BAM stream and does not depend on the
        # split-mate table or the tandem realignment that uses that table.
        pool = (ProcessPoolExecutor(max_workers=1, mp_context=get_context("spawn")) if parallel_scan else nullcontext())
        with pool as scan:
            readthrough = scan.submit(_readthroughs_from_bam, bam, bins, min_mapq) if scan is not None else None
            split_read_mates, supplements = _split_read_mates(source, min_mapq, mate_sequences)
            split_hits = {key[:2] for key in supplements} if chimeric_gene_reads is not None else ()
            if readthrough is None:
                proper_readthrough = _proper_readthroughs(source, bins, min_mapq)
            itd_calls = (_tandem_alignments(source, split_read_mates, fasta, min_mapq)
                         if "internal_tandem_duplication" not in disabled else {})
            if readthrough is not None:
                proper_readthrough = readthrough.result()
        readthrough_templates = {key[0] for key in proper_readthrough}
        if readthrough_names is not None:
            readthrough_names.update(readthrough_templates)
        genome_size = sum(length for chrom, length in zip(fasta.references, fasta.lengths, strict=True)
                          if not interesting_contigs or contig_matches(chrom, interesting_contigs))
        viral = viral_filters[0]
        count_contig = tuple(not interesting_contigs or contig_matches(chrom, interesting_contigs)
                             for chrom in source.references)
        for read in source.fetch(until_eof=True):
            if read.is_unmapped or read.is_paired and read.mate_is_unmapped or read.is_supplementary:
                continue
            # Arriba counts alignments before applying candidate-specific filters.
            # A secondary alignment has its own hit only when the STAR HI tag is present.
            if count_contig[read.reference_id] and (not read.is_secondary or read.has_tag("HI")):
                mapped += 1
            if (read.is_secondary and not read.has_tag("SA")) or read.is_qcfail or read.mapping_quality < min_mapq:
                continue
            if (read.is_proper_pair and not read.has_tag("SA")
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
            marked_duplicate = "duplicates" not in disabled and external_duplicate_marking and read.is_duplicate
            multi_alignment = read.is_secondary or (read.has_tag("NH") and read.get_tag("NH") > 1)
            multimap = "multimappers" not in disabled and multi_alignment
            chimeric = read.has_tag("SA")
            proper = proper_readthrough.get(_mate_key(read)) if read.is_proper_pair and not chimeric else None
            discordant_pair = (read.is_paired and not read.is_proper_pair and not read.mate_is_unmapped
                               and read.next_reference_id >= 0 and read.next_reference_start >= 0
                               or proper is not None and not proper[0])
            if not marked_duplicate and not chimeric:
                expression.update(_genes(bins, primary.chrom, (primary.start + primary.end - 1) // 2))
            tandem = itd_calls.get(_mate_key(read)) if not chimeric and _candidate_terminal_clip(read) else None
            mate_segment = None
            if ((chimeric or tandem) and read.is_paired and not read.mate_is_unmapped
                    and read.next_reference_id >= 0):
                if read.has_tag("MC"):
                    mate_segment = _segment(read.next_reference_name, read.next_reference_start,
                                            read.mate_is_reverse, read.get_tag("MC"))
                else:
                    mate_segment = split_read_mates.get(_mate_key(read, counterpart=True))
            extracted_split = proper is not None and proper[0] and tandem is None
            if extracted_split:
                extracted_pair, mate_segment, mate_bases = proper
                primary = extracted_pair[extracted_pair[2]]
            read_sequence = _forward_bases(read, primary) if chimeric or discordant_pair or tandem or extracted_split else ""
            mate_entry = mate_sequences.get(_mate_key(read, counterpart=True)) if chimeric and mate_sequences else None
            if extracted_split:
                mate_entry = mate_segment, mate_bases
            mate_entropy = False
            if filter_entropy and mate_entry is not None:
                mate_alignment, mate_bases = mate_entry
                mate_entropy = _low_entropy(mate_bases, (mate_alignment,), reverse=mate_alignment.reverse)
            observed = supplements.get(_mate_key(read)[:3], ()) if chimeric and supplements else None
            pairs = ((tandem,) if tandem else (extracted_pair,) if extracted_split else
                     _split_pairs(read, primary, min_mapq, observed))
            if (chimeric and read.is_proper_pair and mate_segment is not None
                    and primary.operations[-1 if primary.reverse else 0][1] in "SH"
                    and not marked_duplicate and not multimap):
                has_supplement = observed or supplements.get(_mate_key(read, counterpart=True)[:3])
                if not has_supplement:
                    _record_filtered_chimeric_pair(primary, mate_segment, bins, by_gene, disabled, rejected_chimeric_pairs)
                if ("hairpin" not in disabled and "internal_tandem_duplication" not in disabled
                        and (not has_supplement or observed and primary.chrom == mate_segment.chrom)):
                    tagged_pairs = tuple(_split_pairs(read, primary, min_mapq))
                    remote_clip = primary.chrom == mate_segment.chrom and primary.reverse != mate_segment.reverse and bool(
                        tagged_pairs and all(any(part.chrom != primary.chrom for part in pair[:2]) for pair in tagged_pairs)
                    )
                    verified = _tandem_split(read, primary, mate_segment, fasta) if not has_supplement or remote_clip else None
                    if verified is not None:
                        verified_geometry = _split_pair_geometry(verified)
                        if any(_split_pair_geometry(pair) == verified_geometry for pair in tagged_pairs):
                            _record_tandem_hairpin(verified, bins, by_gene, rejected_chimeric_pairs)
                        elif remote_clip:
                            # Arriba extracts tandem clips independently when STAR maps the clip to another contig.
                            duplicate = positional_duplicates and _duplicate(
                                tandem_duplicate_owners, mate_segment,
                                verified[1] if verified[0] is primary else verified[0], read.query_name,
                            )
                            _record_tandem_hairpin(verified, bins, by_gene, rejected_chimeric_pairs,
                                                   reason="duplicates" if duplicate else "hairpin")
            for segment1, segment2, primary_side in pairs:
                first, second = segment1.edge(first=False), segment2.edge(first=True)
                lengths = segment1.query_end - segment1.query_start, segment2.query_end - segment2.query_start
                left, right = sorted((first, second))
                if left == right:
                    continue
                if spliced_multihits is not None and (multi_alignment or tandem):
                    # Arriba marks multiple complete chimeric hits of a name,
                    # including an independently discovered tandem alignment.
                    spliced_multihits[read.query_name][_mate_key(read)[1], tandem is not None] = 3
                supplementary = segment2 if primary_side == 0 else segment1
                duplicate = marked_duplicate or (positional_duplicates and
                    _duplicate(duplicate_owners, mate_segment or primary, supplementary, read.query_name,
                               lexical_owners=lexical_owners))
                breakpoint_low_complexity = _homopolymer(read_sequence, segment1.query_end)
                entropy = (filter_entropy and not duplicate and (mate_entropy or
                           _low_entropy(read_sequence, (segment1, segment2), reverse=primary.reverse)))
                gap = max(segment1.short_anchor_gap, segment2.short_anchor_gap,
                          mate_segment.short_anchor_gap if mate_segment is not None else 0)
                deletion = right.position - left.position - 1
                long_gap = gap >= 700_000 or (gap > 0 and left.chrom == right.chrom
                            and left.direction == "downstream" and right.direction == "upstream"
                            and 700_000 <= deletion <= 1_500_000)
                mismatches = ("mismatches" not in disabled and not duplicate and any(
                    segment.chrom not in viral and _mismatch_filter(
                        fasta, segment, read_sequence, point, genome_size=genome_size, pvalue_cutoff=mismatch_pvalue,
                        multimap=multi_alignment and partner.chrom not in viral,
                    )
                    for segment, point, partner in ((segment1, first, segment2), (segment2, second, segment1))
                ))
                split = segment1 if primary_side == 0 else segment2
                ordinary_split = (chimeric and tandem is None and mate_segment is not None
                                  and mate_segment.chrom == split.chrom and mate_segment.reverse != split.reverse)
                if extracted_split or ordinary_split:
                    inconsistent_mate = _inconsistently_clipped_split_mate(split, mate_segment)
                else:
                    inconsistent_mate = _mate_artifact(primary, mate_segment, (left, right))
                overlapping_arms = _aligned_at(first, segment2) or _aligned_at(second, segment1)
                overlapping_mate = _aligned_at(second if primary_side == 0 else first, mate_segment)
                hairpin = overlapping_arms or overlapping_mate
                collinear = (first.chrom == second.chrom and segment1.reverse == segment2.reverse
                             and (segment2.end <= segment1.start if segment1.reverse else segment1.end <= segment2.start))
                mismapper = ("mismappers" not in disabled and not duplicate and not entropy and not mismatches
                             and (_extension_matches(fasta, read_sequence, segment1, before=False)
                                  or _extension_matches(fasta, read_sequence, segment2, before=True)))
                contig_reason = contig_filter_reason(left.chrom, right.chrom, viral_filters, disabled)
                if tandem and hairpin and not (duplicate or entropy or contig_reason) and "hairpin" not in disabled:
                    _record_tandem_hairpin(tandem, bins, by_gene, rejected_chimeric_pairs, allow_gapped_anchor=True)
                spans = segment1.end - segment1.start - 1, segment2.end - segment2.start - 1
                anchors = (*lengths, primary_side) if first == left else (*reversed(lengths), 1 - primary_side)
                if first != left:
                    spans = spans[::-1]
                original_left, original_right = (segment1, segment2) if first == left else (segment2, segment1)
                left_bases = read_sequence[original_left.query_start:original_left.query_end]
                right_bases = read_sequence[original_right.query_start:original_right.query_end]
                realign_left, realign_right = original_left, original_right
                # Remap the supplemental split segment and the separately sequenced mate.
                if realigner is not None and mate_entry is not None:
                    mate_alignment, mate_bases = mate_entry
                    clip, operation = mate_alignment.operations[-1 if primary.reverse else 0]
                    if operation == "S":
                        mate_bases = mate_bases[:-clip] if primary.reverse else mate_bases[clip:]
                    if original_left is primary:
                        realign_left, left_bases = mate_alignment, mate_bases
                    else:
                        realign_right, right_bases = mate_alignment, mate_bases
                left_exons = _aligned_gene_annotation(original_left, bins, by_gene)
                right_exons = _aligned_gene_annotation(original_right, bins, by_gene)
                mate_exons = _aligned_gene_annotation(mate_segment, bins, by_gene)
                # A split harvested from a proper pair still votes at the
                # breakpoint, including its retained filtered fragments.
                track_strand = ((chimeric or extracted_split or tandem is not None)
                                and not multi_alignment and mate_segment is not None)
                if track_strand:
                    strand_vote = _split_strand(original_left, original_right, primary, mate_segment, bins, by_gene)
                    strand_exonic = int(bool(left_exons or (original_left is primary and mate_exons)))
                    strand_exonic |= 2 * bool(right_exons or (original_right is primary and mate_exons))
                primary_exons = left_exons if original_left is primary else right_exons
                shared = (primary_exons & mate_exons) or (primary_exons | mate_exons)
                if shared and (not primary_exons or len(shared) < len(primary_exons)):
                    if original_left is primary:
                        left_exons = shared
                    else:
                        right_exons = shared
                left_genes = sorted(left_exons) if left_exons else _fusion_genes(bins, left)
                right_genes = sorted(right_exons) if right_exons else _fusion_genes(bins, right)
                if (gene_selection_splits is not None and left.chrom == right.chrom and left.direction != right.direction
                        and not (tandem or marked_duplicate or multimap or entropy or long_gap or mismatches or contig_reason)
                        and not (inconsistent_mate and "inconsistently_clipped" not in disabled)
                        and not (hairpin and "hairpin" not in disabled)):
                    early_left = original_split_genes(original_left)
                    early_right = original_split_genes(original_right)
                    early_mate = original_split_genes(mate_segment)
                    primary_genes = early_left if original_left is primary else early_right
                    shared = (primary_genes & early_mate) or (primary_genes | early_mate)
                    if shared and (not primary_genes or len(shared) < len(primary_genes)):
                        if original_left is primary:
                            early_left = shared
                        else:
                            early_right = shared
                    geometry = _positional_duplicate_key(mate_segment or primary, supplementary)
                    for a in early_left or left_genes:
                        for b in early_right or right_genes:
                            if a != b and original_split_reads is not None:
                                original_split_reads[left, right, a, b].append((read.query_name, geometry))
                            if a != b and (a not in left_genes or b not in right_genes):
                                gene_selection_splits[left, right, a, b][read.query_name] = anchors[2], geometry
                if chimeric_gene_reads is not None:
                    for side, genes in enumerate((left_genes, right_genes)):
                        for gene in genes:
                            chimeric_gene_reads[gene].add((read.query_name, side))
                for gene_a in left_genes:
                    for gene_b in right_genes:
                        if tandem and (gene_a != gene_b or left.direction != "upstream"
                                       or right.direction != "downstream"):
                            continue
                        key = left, right, gene_a, gene_b
                        if tandem and not _same_coding_exon(left, right, by_gene[gene_a]):
                            # Arriba records low-complexity reads before testing coding-exon eligibility.
                            if not entropy:
                                continue
                            evidence = rejected_chimeric_pairs[key]
                        else:
                            evidence = candidates[key]
                        if track_strand:
                            if evidence.strand_votes is None:
                                evidence.strand_votes = {}
                            evidence.strand_votes[anchors[2], read.query_name] = strand_vote
                            evidence.strand_exonic |= strand_exonic
                        if duplicate:
                            evidence.discard("duplicates", read.query_name, anchors[2])
                        elif interesting_contigs and any(
                            not contig_matches(point.chrom, interesting_contigs) for point in (left, right)
                        ):
                            evidence.discard("uninteresting_contigs", read.query_name, anchors[2])
                        elif contig_reason:
                            evidence.discard(contig_reason, read.query_name, anchors[2])
                        elif ("read_through" not in disabled and collinear
                              and _proximal_read_through(left, right, gene_a, gene_b, by_gene)
                              and (_site(left, by_gene[gene_a]), _site(right, by_gene[gene_b]))
                              != ("splice-site", "splice-site")):
                            evidence.discard("read_through", read.query_name, anchors[2])
                        elif not tandem and inconsistent_mate and "inconsistently_clipped" not in disabled:
                            evidence.discard("inconsistently_clipped", read.query_name, anchors[2])
                        elif ("homopolymer" not in disabled and breakpoint_low_complexity and not (tandem and entropy)
                              and _site(left, by_gene[gene_a]) != "splice-site"
                              and _site(right, by_gene[gene_b]) != "splice-site"):
                            evidence.discard("homopolymer", read.query_name, anchors[2])
                        elif "long_gap" not in disabled and long_gap:
                            evidence.discard("long_gap", read.query_name, anchors[2])
                        elif "same_gene" not in disabled and gene_a == gene_b and collinear and by_gene.get(gene_a):
                            evidence.discard("same_gene", read.query_name, anchors[2])
                        elif not tandem and "hairpin" not in disabled and hairpin:
                            evidence.discard("hairpin", read.query_name, anchors[2])
                        elif mismatches and not tandem:
                            evidence.discard("mismatches", read.query_name, anchors[2])
                        elif entropy:
                            evidence.discard("low_entropy", read.query_name, anchors[2])
                        elif (not tandem and mismapper) or realigner is not None and gene_a != gene_b and (
                            realigner.matches(left_bases, realign_left, gene_b, right.chrom)
                            or realigner.matches(right_bases, realign_right, gene_a, left.chrom)
                        ):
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
                                evidence.strand_exonic |= int(bool(left_exons or (original_left is primary and mate_exons)))
                                evidence.strand_exonic |= 2 * bool(right_exons or (original_right is primary and mate_exons))
                        elif multimap:
                            score = sum(lengths) - 4 * (segment1.edits + segment2.edits)
                            previous = multimapped[read.query_name].get(key)
                            if previous is None or score > previous[0]:
                                exonic = "intronic" not in disabled and (
                                    _overlaps_exon(original_left, by_gene[gene_a]) or
                                    _overlaps_exon(original_right, by_gene[gene_b]) or
                                    _overlaps_exon(mate_segment, (*by_gene[gene_a], *by_gene[gene_b]))
                                )
                                multimapped[read.query_name][key] = score, anchors, spans, exonic
                        else:
                            evidence.add(read.query_name, *anchors, spans=spans)
                            if tandem and hairpin and "hairpin" not in disabled:
                                if evidence.overlapping_tandem_reads is None:
                                    evidence.overlapping_tandem_reads = set()
                                evidence.overlapping_tandem_reads.add(read.query_name)
                            if extracted_split:
                                evidence.readthrough_splits.add(read.query_name)
                            if "intronic" not in disabled and not evidence.exonic_support:
                                evidence.exonic_support = (
                                    _overlaps_exon(original_left, by_gene[gene_a]) or
                                    _overlaps_exon(original_right, by_gene[gene_b]) or
                                    _overlaps_exon(mate_segment, (*by_gene[gene_a], *by_gene[gene_b]))
                                )
            if spliced_multihits is not None and multi_alignment and discordant_pair and not chimeric and not tandem:
                hits = spliced_multihits[read.query_name]
                hit = _mate_key(read)[1], False
                hits[hit] = hits.get(hit, 0) | (1 if read.is_read1 else 2)
            if not marked_duplicate and not multimap and discordant_pair:
                # Use both primary mate records to retain their full CIGARs.
                end = primary.edge(first=False)
                if (mate_strands is not None and not chimeric and not multi_alignment
                        and end.chrom == read.next_reference_name and primary.reverse != read.mate_is_reverse):
                    # A mismatch may exclude this mate from support while its
                    # alignment still supplies the original seed's exon annotation.
                    _remember_mate_strand(mate_strands, read, end, primary, bins, by_gene)
                genes = None
                end_uninteresting = interesting_contigs and not contig_matches(end.chrom, interesting_contigs)
                if (interesting_contigs and not chimeric and not multi_alignment
                        and (end_uninteresting or not contig_matches(read.next_reference_name, interesting_contigs))):
                    genes = _aligned_gene_annotation(primary, bins, by_gene) or _fusion_genes(bins, end)
                    mate_alignment = read.next_reference_name, read.next_reference_start
                    key = read.query_name, read.is_read1
                    uninteresting_filtered_mates[key].extend((end, gene, primary.start, mate_alignment) for gene in genes)
                    if positional_duplicates:
                        excluded_mate_starts[key] = primary.unclipped_start()
                if end_uninteresting:
                    continue
                if chimeric_gene_reads is not None and _mate_key(read)[:2] not in split_hits:
                    # A split and its discordant physical mate are one chimeric
                    # alignment, even when STAR leaves the proper-pair bit clear.
                    exonic_genes = _aligned_gene_annotation(primary, bins, by_gene)
                    genes = sorted(exonic_genes) if exonic_genes else _fusion_genes(bins, end)
                    for gene in genes:
                        chimeric_gene_reads[gene].add((read.query_name, int(read.is_read2)))
                low_entropy = filter_entropy and _low_entropy(read_sequence, (primary,))
                long_gap = "long_gap" not in disabled and primary.short_anchor_gap >= 700_000
                if long_gap or low_entropy:
                    if (low_entropy and not long_gap and not chimeric and not multi_alignment
                            and (read.query_name, read.is_read1) not in uninteresting_filtered_mates):
                        if genes is None:
                            genes = _aligned_gene_annotation(primary, bins, by_gene) or _fusion_genes(bins, end)
                        mate_alignment = read.next_reference_name, read.next_reference_start
                        entropy_filtered_mates[read.query_name, read.is_read1].extend(
                            (end, gene, primary.start, mate_alignment) for gene in genes
                        )
                    continue
                if ("mismatches" not in disabled and primary.chrom not in viral and _mismatch_filter(
                    fasta, primary, read_sequence, end, genome_size=genome_size, pvalue_cutoff=mismatch_pvalue,
                    multimap=multi_alignment and read.next_reference_name not in viral,
                )):
                    if ((in_vitro_mismatches is not None or selection_mismatches is not None)
                            and not chimeric and end.chrom == read.next_reference_name):
                        mismatch_genes = _aligned_gene_annotation(primary, bins, by_gene)
                        for gene in mismatch_genes:
                            mismatch_filtered_ends[read.query_name, read.is_read1].append((end, gene, primary))
                        if gene_selection_mates is not None:
                            gene_selection_arms[read.query_name, read.is_read1] = (end, primary, mismatch_genes, True)
                    continue
                if genes is None:
                    exonic_genes = _aligned_gene_annotation(primary, bins, by_gene)
                    genes = sorted(exonic_genes) if exonic_genes else _fusion_genes(bins, end)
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
        split_orientations = (set() if duplicate_mate_rows is None else {
            (gene_a, gene_b, *_breakpoint_orientation(first, second))
            for (first, second, gene_a, gene_b), evidence in candidates.items()
            if evidence.split_reads or selection_mismatches is not None and evidence.realigned_splits
        })
        rt_expression = None
        if in_vitro_mates is not None and chimeric_gene_reads:
            counts = {gene: len(names) for gene, names in chimeric_gene_reads.items()}
            ranked = sorted(counts.values())
            rt_expression = counts, ranked[int(0.998 * len(ranked))]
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
                                          selection_seed_geometry=selection_seed_geometry, lexical_owners=lexical_owners)
        filtered_seeds = {}
        if gene_selection_mates is not None:
            # Resolve the original split seeds after observing both the split and
            # discordant duplicate owners. The shadow seeds never enter candidates.
            for key, observations in gene_selection_splits.items():
                first, second, *genes = key
                if any(lexical_owners.get(geometry, name) == name for name, (_, geometry) in observations.items()):
                    split_orientations.add((*genes, *_breakpoint_orientation(first, second)))
            _collect_reannotated_selection_mates(gene_selection_arms, bins, by_gene, disabled, split_orientations,
                                                lexical_owners, gene_selection_mates, filtered_seeds,
                                                minimum_mate_rows=minimum_mate_rows, mate_strands=mate_strands,
                                                mate_seed_exons=mate_seed_exons)
        excluded_duplicates = _excluded_positional_duplicates(excluded_mate_starts)
        _retain_filtered_mate_rejections(uninteresting_filtered_mates, {}, candidates, fragments,
                                         rejected_chimeric_pairs, viral_filters, disabled, "uninteresting_contigs",
                                         duplicates=excluded_duplicates)
        _retain_filtered_mate_rejections(entropy_filtered_mates, discordant, candidates, fragments,
                                         rejected_chimeric_pairs, viral_filters, disabled, "low_entropy")
        for key, reason in filtered_seeds.items():
            if key not in candidates and key not in rejected_chimeric_pairs:
                rejected_chimeric_pairs[key].discarded_reads[reason] = 1
                rejected_chimeric_pairs[key].filtered_mate_pair = True
    unique_support = {key: len(value.split_reads) for key, value in candidates.items()}
    for name, assignments in multimapped.items():
        best = min(assignments, key=lambda key: (-assignments[key][0], -unique_support[key], key))
        _, anchors, spans, exonic = assignments[best]
        candidates[best].add(name, *anchors, spans=spans)
        candidates[best].exonic_support |= exonic
        for key in assignments.keys() - {best}:
            candidates[key].discard("multimappers", name, assignments[key][1][2])
    return candidates, fragments, mapped, expression, rejected_chimeric_pairs


def _remember_mate_strand(observations, read, end, segment, bins, by_gene):
    key = read.query_name, read.is_read1
    reading = (end, segment.reverse, _alignment_strand(segment, bins, by_gene),
               bool(_aligned_gene_annotation(segment, bins, by_gene)))
    if observations.setdefault(key, reading) != reading:
        observations[key] = None


def _collect_reannotated_selection_mates(arms, bins, by_gene, disabled, split_orientations, lexical_owners, groups,
                                        filtered_seeds, *, minimum_mate_rows=None, mate_strands=None,
                                        mate_seed_exons=None):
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
        elif ("small_insert_size" not in disabled
                and min(abs(first_segment.start - second_segment.start), abs(first_segment.end - second_segment.end)) <= 5):
            continue
        elif "hairpin" not in disabled and (_aligned_at(first, second_segment) or _aligned_at(second, first_segment)):
            continue
        elif "read_through" not in disabled and any(
            _proximal_read_through(first, second, a, b, by_gene) for a in first_genes for b in second_genes
        ):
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
        for first, second, _, reason, _ in rows:
            key = first, second, *genes
            if key not in seed_status or seed_status[key] == "duplicates" or reason == ".":
                seed_status[key] = reason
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


def _retained_reannotated_mates(reads, threshold=_ARRIBA_SUBSAMPLING_THRESHOLD):
    if len(reads) <= threshold:
        return reads.items()
    # Uniquely mapped reads use the original ordered map key QNAME,1.
    retained = []
    active = 0
    for name in sorted(reads, key=lambda name: name + ",1"):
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
                                     reason, *, duplicates=()):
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
                    if name not in duplicates:
                        reports[key] = reason
                    else:
                        reports.setdefault(key, "duplicates")
    for key, filter_reason in reports.items():
        evidence = rejected[key]
        evidence.discarded_reads[filter_reason] = 1
        evidence.excluded_mate_contigs = reason == "uninteresting_contigs"
        evidence.filtered_mate_pair = True


def _split_pair_geometry(pair):
    return tuple((part.chrom, part.start, part.end, part.reverse, part.query_start, part.query_end)
                 for part in pair[:2])


def _record_tandem_hairpin(pair, bins, by_gene, rejected_chimeric_pairs, *, reason="hairpin", allow_gapped_anchor=False):
    """Retain an overlapping tandem realignment supported by at least one contiguous arm."""
    first, second, _ = pair
    if first.query_end != second.query_start:
        return
    contiguous = sum(len(part.blocks) == 1 and all(op in "M=XSH" for _, op in part.operations)
                     for part in (first, second))
    if contiguous < (1 if allow_gapped_anchor else 2):
        return
    start, end = first.edge(first=False), second.edge(first=True)
    if not (_aligned_at(start, second) or _aligned_at(end, first)):
        return
    if end < start:
        start, end, first, second = end, start, second, first
    for left in _aligned_gene_annotation(first, bins, by_gene) or _fusion_genes(bins, start):
        for right in _aligned_gene_annotation(second, bins, by_gene) or _fusion_genes(bins, end):
            rejected_chimeric_pairs[start, end, left, right].discarded_reads[reason] += 1


def _record_filtered_chimeric_pair(primary, mate, bins, by_gene, disabled, rejected_chimeric_pairs):
    """Record pair-level filters when a clipped SA primary has no supplementary record."""
    if primary.chrom != mate.chrom or primary.reverse == mate.reverse:
        return
    first, second = (mate, primary) if primary.reverse else (primary, mate)
    left, right = first.edge(first=False), second.edge(first=False)
    left_genes = _aligned_gene_annotation(first, bins, by_gene) or set(_fusion_genes(bins, left))
    right_genes = _aligned_gene_annotation(second, bins, by_gene) or set(_fusion_genes(bins, right))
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
                if a.chrom == b.chrom:
                    if ("small_insert_size" not in disabled and first_mate.reverse != second_mate.reverse
                            and min(abs(first_mate.start - second_mate.start),
                                    abs(first_mate.end - second_mate.end)) <= 5):
                        continue
                    if "hairpin" not in disabled and (_aligned_at(a, second_mate) or _aligned_at(b, first_mate)):
                        continue
                    if ("same_gene" not in disabled and gene_a == gene_b and by_gene.get(gene_a)
                            and first_mate.reverse != second_mate.reverse
                            and (second_mate.start < first_mate.end if first_mate.reverse
                                 else first_mate.start < second_mate.end)):
                        continue
                if contig_filter_reason(a.chrom, b.chrom, viral_filters, disabled) is not None:
                    continue
                if b < a:
                    a_point, b_point, a_gene, b_gene = b, a, gene_b, gene_a
                else:
                    a_point, b_point, a_gene, b_gene = a, b, gene_a, gene_b
                if "read_through" not in disabled and _proximal_read_through(a_point, b_point, a_gene, b_gene, by_gene):
                    if (not rt_only and rejected is not None and readthrough_names is not None and name in readthrough_names
                            and any(gene[0].startswith("intergenic:") for gene in (a_gene, b_gene))):
                        rejected[a_point, b_point, a_gene, b_gene].discarded_reads["read_through"] += 1
                    continue
                if rt_candidate:
                    geometry = tuple(sorted((first_mate.unclipped_start(), second_mate.unclipped_start())))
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
                mismapper = realigner is not None and gene_a != gene_b and (
                    realigner.matches(seq_a[first_mate.query_start:first_mate.query_end], first_mate, gene_b, b.chrom)
                    or realigner.matches(seq_b[second_mate.query_start:second_mate.query_end], second_mate, gene_a, a.chrom)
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
                              provisional_min_support=()):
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
        return tuple(intergenic.get((point.chrom, point.position), gene) if gene[0].startswith("intergenic:") else gene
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
            if track_ballot and (duplicates or mismatch_names or proximal_names):
                # Arriba predicts strands from the early list. Filtered members
                # cast votes even though they do not count as active support.
                dispositions = dict.fromkeys(duplicates, "duplicates")
                dispositions.update(dict.fromkeys(mismatch_names, "mismatches"))
                dispositions.update(dict.fromkeys(proximal_names, "read_through"))
                dispositions.update(dict.fromkeys(supported, "."))
                retained = _retained_reannotated_mates(dispositions)
                mate_ballots[key] = (frozenset(name for name, reason in retained if reason == "."),
                                     {name: reason for name, reason in retained if reason != "."})
            if skip_report and not compare_early_filter:
                continue
            # Arriba visits names in map order. Filtered mates only occupy slots in
            # the first -U entries, while active mates fill the separate support cap.
            limit = 300
            raw_names = supported | duplicates | mismatch_names | proximal_names
            if len(raw_names) > limit:
                raw_prefix = set(sorted(raw_names)[:limit])
                duplicates.intersection_update(raw_prefix)
                mismatch_names.intersection_update(raw_prefix)
                proximal_names.intersection_update(raw_prefix)
            if len(supported) > limit:
                supported = set(sorted(supported)[:limit])
            left = sum(clip_at[name][0] == first and clip_at[name][2][0] >= 3 for name in supported)
            right = sum(clip_at[name][1] == second and clip_at[name][2][1] >= 3 for name in supported)
            clipped = min(left, right)
            escapes_filter = clipped > 2 + 0.0001 * expression or (clipped > 2 and 2 * clipped > len(supported))
            destination = surviving if escapes_filter else reports
            if destination is None:
                continue
            evidence = Evidence(discordant_mates=supported, exonic_support=True, strand_exonic=exonic)
            if duplicates:
                evidence.discarded_reads["duplicates"] = len(duplicates)
            if mismatch_names:
                evidence.discarded_reads["mismatches"] = len(mismatch_names)
            if proximal_names:
                evidence.discarded_reads["read_through"] = len(proximal_names)
            destination[key] = evidence
    return reports


def _short_itd(first, second, gene_a, gene_b):
    return (gene_a == gene_b and first.chrom == second.chrom
            and first.direction == "upstream" and second.direction == "downstream"
            and 0 <= second.position - first.position < 100)


def _transfer_adjacent_splits(combined, evidence, position, *, include_filtered=False):
    # Nearby junctions add to the support count. Only the
    # representative's reads build a non-ITD transcript.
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
    combined.exonic_support |= evidence.exonic_support
    combined.readthrough_splits.update(evidence.readthrough_splits)
    if evidence.overlapping_tandem_reads:
        if combined.overlapping_tandem_reads is None:
            combined.overlapping_tandem_reads = set()
        combined.overlapping_tandem_reads.update(evidence.overlapping_tandem_reads)
    combined.discarded_reads.update(evidence.discarded_reads)
    if evidence.realigned_splits:
        if combined.realigned_splits is None:
            combined.realigned_splits = set()
        combined.realigned_splits.update(evidence.realigned_splits)
    if include_filtered:
        combined.filtered_fragments = (combined.filtered_fragments or set()) | (evidence.filtered_fragments or set())
        combined.strand_votes = (combined.strand_votes or {}) | (evidence.strand_votes or {})
        combined.strand_exonic |= evidence.strand_exonic


def _merge_adjacent_itds(group, distance, rejected):
    # Short duplication candidates can retain physical split fragments even
    # when early filtering removed every vote. Arriba compares active support
    # and then the size of the physical split list in coordinate order.
    def score(evidence):
        active = len(evidence.split_reads.keys() - (evidence.overlapping_tandem_reads or set()))
        return active + len(evidence.discordant_mates), len(evidence.split_reads) + sum(evidence.discarded_reads.values())

    indexed = {(key[0].position, key[1].position):(key, evidence)
               for key, evidence in group if evidence.split_reads or any(
                   role < 2 for role, _ in evidence.filtered_fragments or ())}
    merged = set()
    for (first, second), (_, evidence) in sorted(indexed.items()):
        neighbors = [indexed[a, b]
                     for a in range(first - distance, first + distance + 1)
                     for b in range(second - distance, second + distance + 1)
                     if (a, b) != (first, second) and (a, b) in indexed]
        priority = score(evidence)
        if any(score(adjacent) > priority for _, adjacent in neighbors):
            continue
        for key, adjacent in neighbors:
            merged.add(key)
            if rejected is not None:
                rejected[key] = adjacent
            _transfer_adjacent_splits(evidence, adjacent, key[0].position, include_filtered=True)
    yield from ((key, evidence) for key, evidence in group if key not in merged)


def _merge_adjacent(candidates, distance: int = 5, *, rejected=None):
    grouped = defaultdict(list)
    for key, support in candidates.items():
        first, second, donor, acceptor = key
        same_direction = first.direction == second.direction
        diagonal = (None if _short_itd(first, second, donor, acceptor) else
                    first.position + second.position if same_direction else second.position - first.position)
        grouped[first.chrom, second.chrom, first.direction, second.direction, donor, acceptor, diagonal].append(
            (key, support)
        )
    for orientation, group in grouped.items():
        if orientation[-1] is None:
            yield from _merge_adjacent_itds(group, distance, rejected)
            continue
        representatives = {}
        for key, evidence in sorted(group, key=lambda row: (-len(row[1].split_reads), row[0])):
            first = key[0].position
            neighbor = next((representatives[i] for i in range(first - distance, first + distance + 1)
                             if i in representatives and evidence.split_reads and representatives[i][1].split_reads),
                            None)
            if neighbor is None:
                representatives[first] = (key, evidence)
            else:
                if rejected is not None:
                    rejected[key] = evidence
                _transfer_adjacent_splits(neighbor[1], evidence, first)
        yield from representatives.values()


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
    for point, partner in [(first, gene_b), (second, gene_a)]:
        bounds = _gene_extent(point, by_gene[partner])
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
    introns = list(dict.fromkeys(
        (start, end - 1, next_start)
        for tx in transcripts if tx.chrom == first.chrom
        for (start, end), (next_start, _) in pairwise(reversed(tx.exons) if tx.reverse else tx.exons)
        if end > cursor and end <= next_start <= right
    ))
    while introns:
        possible = []
        for order, (start, end, next_start) in enumerate(introns):
            boundary = bisect_left(exon_boundaries, max(cursor, start))
            if boundary < len(exon_boundaries) and exon_boundaries[boundary] <= min(end, right - 1):
                clipped_start = max(cursor, start)
                possible.append((boundary, (end - clipped_start) / (next_start - clipped_start + 1),
                                 order, next_start, end - clipped_start + 1))
        if not possible:
            break
        # Keep the annotation order when exon-to-skip ratios are equal.
        _, _, _, cursor, exonic_distance = min(possible)
        distance += exonic_distance
        introns = [(start, end, stop) for start, end, stop in introns if end >= cursor and stop > cursor]
    return distance + right - cursor


def _intragenic_exonic_interval(first, second, transcripts, boundaries, fraction):
    distance = second.position - first.position
    exonic = _mate_intragenic_spliced_distance(first, second, transcripts, boundaries(first.chrom))
    # Arriba stores the configured cutoff as a float and divides the lengths in double precision.
    return exonic == distance or exonic / distance < c_float(fraction).value


def _exon_boundary_lookup(by_gene):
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
    left_bounds = _gene_extent(first, by_gene[genes[0]])
    right_bounds = _gene_extent(second, by_gene[genes[1]])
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


def _reported_site(point, site, transcripts):
    """Describe the breakpoint's coding region without changing filter inputs."""
    models = tuple(tx for tx in transcripts if tx.chrom == point.chrom)
    if not any(tx.bounds[0] <= point.position < tx.bounds[1] for tx in models):
        return "intergenic"
    if site == "intronic":
        return "intron"
    overlapping = tuple(tx for tx in models if tx.offset(point.position) is not None)
    if not overlapping:
        return "intron"

    if any(start <= point.position < stop for tx in overlapping for start, stop, _ in tx.cds):
        annotation = "CDS"
    else:
        utr = Counter()
        for tx in overlapping:
            if tx.cds:
                upstream = point.position < max(stop for _, stop, _ in tx.cds)
                utr["5'UTR" if upstream != tx.reverse else "3'UTR"] += 1
        if not utr:
            annotation = "exon"
        elif len(utr) == 2 and utr["5'UTR"] == utr["3'UTR"]:
            annotation = "UTR"
        else:
            annotation = utr.most_common(1)[0][0]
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
    if genes[0] == genes[1] and known_strands:
        if sites == ("splice-site", "splice-site"):
            return "duplication/non-canonical_splicing"
        if distance < 100:
            return "duplication/ITD"
    return "duplication"


def _reported_filters(row):
    """Report discarded fragment counts alongside the event-level decision."""
    evidence = row["evidence"]
    if evidence.filtered_mate_pair:
        return row["reason"]
    filters = evidence.discarded_reads.copy()
    duplicate_mates = row["raw_support"] - row["support"] - sum(filters.values())
    if duplicate_mates > 0:
        filters["duplicates"] += duplicate_mates
    if row["reason"] != ".":
        filters.setdefault(row["reason"], 0)
    return ",".join(f"{reason}({count})" if count else reason
                    for reason, count in sorted(filters.items())) or "."


def _published_read_identifiers(row, contig_order, include_adjacent):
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
    names = []
    for role in ((1, 0) if left_order > right_order else (0, 1)):
        primary = {name for name, (_, _, side) in evidence.split_reads.items()
                   if side == role and name not in merged}
        primary.update(name for side, name in evidence.filtered_fragments or () if side == role)
        group = sorted(primary)
        for _, neighbor in adjacent:
            fragments = {name for name, (_, _, side) in neighbor.split_reads.items() if side == role}
            fragments.update(name for side, name in neighbor.filtered_fragments or () if side == role)
            group.extend(sorted(fragments))
        names.extend(dict.fromkeys(group))
    mates = evidence.discordant_mates.difference(evidence.split_reads)
    mates.update(name for side, name in evidence.filtered_fragments or () if side == 2)
    names.extend(sorted(mates))
    return ",".join(names) or "."


def _same_direction_mate_order(first, second, a, b):
    direct = abs(first.position - a[0].position) + abs(second.position - b[0].position)
    exchanged = abs(first.position - b[0].position) + abs(second.position - a[0].position)
    if direct != exchanged:
        return (a, b) if direct < exchanged else (b, a)
    return None


def _observed_mate_strands(points, evidence, mate_strands, *, seed_exonic=None, filtered_members=()):
    """Assign mates by chromosome, breakpoint direction and proximity for co-oriented ends."""
    first, second = points
    if not mate_strands or not evidence.discordant_mates:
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
        if tuple((reading[0].chrom, reading[0].direction) for reading in (a, b)) != boundaries:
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
    predicted = (None, None)
    evidence = row["evidence"]
    split_votes = evidence.strand_votes
    support = None
    status = "incomplete"
    filtered = evidence.filtered_fragments or ()
    ordinary_adjacent = evidence.adjacent_split_evidence and not _short_itd(*points, *row["genes"])
    filtered_count = sum(evidence.discarded_reads.values())
    merged_names = ()
    if ordinary_adjacent:
        # Arriba predicts strands before ordinary adjacent fusions transfer counts.
        # Only the representative's retained lists supplied its strand ballots.
        merged_names = evidence.merged_split_names or ()
        filtered_count -= sum(sum(adjacent.discarded_reads.values()) for _, adjacent in evidence.adjacent_split_evidence)
    if (split_votes and not (row["discordant"] or evidence.discordant_mates)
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
    elif (split_votes and evidence.split_reads and row["discordant"]
          and not evidence.adjacent_split_evidence and evidence.filtered_mate_strand_members is None
          and not evidence.discarded_reads.get("hairpin")):
        # Some mixed fusions carry a complete filtered-member list directly,
        # including discarded mates. Use it only when every ballot is accounted for.
        active_splits = {(role, name) for name, (_, _, role) in evidence.split_reads.items()}
        split_ballots = active_splits | {member for member in filtered if member[0] < 2}
        filtered_mates = {name for role, name in filtered if role == 2}
        if (row["discordant"] == len(evidence.discordant_mates)
                and row.get("raw_support") == len(active_splits) + len(filtered) + row["discordant"]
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
        elif (evidence.filtered_mate_strand_members is not None
              and (seed_exonic is not None or points[0].chrom != points[1].chrom
                   or row.get("reason") == "min_support" and points[0].direction == points[1].direction)):
            # Co-oriented mates, including the retained duplicates of an
            # inversion seed, can vote after assignment by breakpoint distance.
            support = _observed_mate_strands(points, evidence, mate_strands, seed_exonic=seed_exonic,
                                             filtered_members=evidence.filtered_mate_strand_members)
    if support is not None:
        votes, exonic = support
        direction_flip = points[0].direction == points[1].direction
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
        audit["observed_exonic_mask"] = None if support is None else support[1]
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
    has_split = any(row["split"])
    spliced = tuple(
        row["has_split_fragment"] and exon and predicted[side] is not None
        and predicted[side] == gene_strands[side] and _arriba_splice_boundary(points[side], by_gene[genes[side]])
        for side, exon in zip(order, exonic, strict=True)
    )
    first, second = (points[side] for side in order)
    read_through = (first.chrom == second.chrom and second.position - first.position < 400_000
                    and upstream == (False, True))
    start = _transcript_start(tuple(gene_strands[side] for side in order),
                              tuple(predicted[side] for side in order), upstream, exonic, spliced, dummy,
                              has_split=has_split, read_through=read_through)
    second_is_donor = order[0 if start is None else start] == 1
    if predicted[0] is None and start is not None:
        strand = gene_strands[order[start]]
        if strand is not None:
            upstream_match = upstream[0] == upstream[1]
            predicted = tuple(strand != (side != order[start] and upstream_match) for side in (0, 1))
    labels = tuple(label[:2] + ("." if strand is None else "-" if strand else "+")
                   for label, strand in zip(strand_labels, predicted, strict=True))
    return second_is_donor, labels


def _terminal_coding_splice(point, models):
    for model in models:
        if model.chrom != point.chrom or not model.exons:
            continue
        upstream = point.direction == "upstream"
        boundary = model.exons[0][0] if upstream else model.exons[-1][1] - 1
        if abs(boundary - point.position) <= 2 and any(
            (start if upstream else end - 1) == boundary for start, end, _ in model.cds
        ):
            return True
    return False


def _confidence_splice(point, site, models):
    if site == "splice-site":
        return True
    for tx in models:
        if tx.chrom != point.chrom:
            continue
        for index, (lo, hi) in enumerate(tx.exons):
            if point.direction == "upstream":
                boundary, internal = lo, index > 0
            else:
                boundary, internal = hi - 1, index + 1 < len(tx.exons)
            if internal and abs(point.position - boundary) <= 2:
                return True
    return False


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


def _read_rule_pairs(path: Path | None, *, point_chromosomes=None, point_breakpoints=(), mate_gap=0):
    if path is None:
        return
    opener = open_gzip if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt", encoding="utf-8") as source:
        lines = (_scoped_blacklist_lines(source, point_chromosomes, point_breakpoints, mate_gap)
                 if point_chromosomes and len(point_chromosomes) <= 8 else source)
        for line in lines:
            if not line.startswith("#") and "\t" in line and line.strip():
                left, right, *_ = line.rstrip("\r\n").split("\t", 2)
                yield left, right


def _known_pairs(path: Path | None):
    return tuple(_read_rule_pairs(path))


def _rule_matches(rule, point, gene, transcripts, *, site, other_site, own_split, other_split, mates, read_through,
                  low_support, mate_gap):
    special = {
        "any": True, "split_read_donor": not (own_split or mates), "split_read_acceptor": not (other_split or mates),
        "split_read_any": not mates, "discordant_mates": not (own_split or other_split),
        "read_through": read_through, "low_support": low_support,
        "filter_spliced": low_support and site == other_site == "splice-site",
        "not_both_spliced": site != "splice-site" or other_site != "splice-site",
    }
    if rule in special:
        return special[rule]
    match = _REGION.fullmatch(rule)
    if match is None:
        return rule in gene
    strand, contig, start, stop = match.groups()
    contig, chrom = contig.removeprefix("chr"), point.chrom.removeprefix("chr")
    same_contig = chrom.startswith(contig[:-1]) if contig.endswith("*") else chrom == contig
    strands = {tx.strand for tx in transcripts}
    if not same_contig or strand and len(strands) == 1 and strand not in strands:
        return False
    position = int(start) - 1
    if stop is not None and int(stop) > int(start):
        bounds = [tx.bounds for tx in transcripts if tx.chrom == point.chrom]
        if not bounds:
            return False
        lo, hi = min(a for a, _ in bounds), max(b for _, b in bounds)
        return 2 * max(0, min(hi, int(stop)) - max(lo, position)) > hi - lo
    if position == point.position:
        return True
    if own_split or other_split:
        return False
    gap = position - point.position if point.direction == "downstream" else point.position - position
    return 0 <= gap <= mate_gap


def _blacklisted(rules, first, second, genes, by_gene, *, sites, split, mates, read_through, low_support, mate_gap):
    for left, right in rules:
        for items in ((left, right), (right, left)):
            if all(_rule_matches(rule, point, gene, by_gene[gene],
                                 site=sites[i], other_site=sites[1 - i], own_split=split[i],
                                 other_split=split[1 - i], mates=mates, read_through=read_through,
                                 low_support=low_support, mate_gap=mate_gap)
                   for i, (rule, point, gene) in enumerate(zip(items, (first, second), genes, strict=True))):
                return True
    return False


class _BlacklistLookup:
    """Find candidate rules by partner and position before matching both sides."""

    def __init__(self, rules, by_gene, *, breakpoints=None, mate_gap=0):
        self.by_gene = by_gene
        self.genes = defaultdict(list)
        self.wildcards = defaultdict(list)
        self.ranges = defaultdict(list)
        self.long_ranges = defaultdict(list)
        self.special = set()
        self.midpoints = {}
        points = defaultdict(lambda: defaultdict(list))
        point_bins = None
        gap = max(0, mate_gap)
        bin_width = max(1024, gap)
        if breakpoints is not None:
            # A positional rule can match exactly, or within the directional
            # mate window when neither side is split. Index that superset;
            # ranges, wildcards and gene rules still use the full lookup.
            point_bins = defaultdict(set)
            for point in breakpoints:
                lo = point.position - (gap if point.direction != "downstream" else 0)
                hi = point.position + (gap if point.direction == "downstream" else 0)
                chrom = point.chrom.removeprefix("chr")
                point_bins[chrom].update(range(lo // bin_width, hi // bin_width + 1))
        for pair in rules:
            left, right = pair
            if left in _BLACKLIST_SPECIAL and right in _BLACKLIST_SPECIAL:
                self.special.add(pair)
                continue
            orientations = (pair,) if left == right else (pair, (right, left))
            for oriented in orientations:
                rule = oriented[0]
                if rule in _BLACKLIST_SPECIAL:
                    continue
                # Most blacklist entries are single coordinates. The range
                # parser below also handles gene names and non-point rules.
                prefix, _, number = rule.rpartition(":")
                if prefix and number.isdecimal():
                    if len(prefix) > 1 and prefix[0] in "+-":
                        prefix = prefix[1:]
                    chrom = prefix.removeprefix("chr")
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
                chrom = contig.removeprefix("chr")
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
        self.points = {chrom: (sorted(positions), positions) for chrom, positions in points.items()}

    def _candidates(self, point, gene, split, mate_gap):
        chrom = point.chrom.removeprefix("chr")
        candidates = {pair for label in gene for pair in self.genes.get(label, ())}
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

    def matches(self, first, second, genes, *, sites, split, mates, read_through, low_support, mate_gap):
        left = self._candidates(first, genes[0], split, mate_gap)
        right = self._candidates(second, genes[1], split, mate_gap)
        candidates = self.special.copy()
        candidates.update((a, b) for a, b in left if b in _BLACKLIST_SPECIAL or (b, a) in right)
        candidates.update((a, b) for a, b in right if b in _BLACKLIST_SPECIAL)
        return _blacklisted(candidates, first, second, genes, self.by_gene, sites=sites, split=split,
                            mates=mates, read_through=read_through, low_support=low_support, mate_gap=mate_gap)


def _donor_roles(point, transcripts):
    return {tx.reverse == (point.direction == "upstream") for tx in transcripts if tx.chrom == point.chrom}


def _known_fusion(rules, first, second, genes, by_gene, sites, split, mates, cover, mate_gap):
    if genes[0] == genes[1] or not rules:
        return False
    points = first, second
    roles = [_donor_roles(point, by_gene[gene]) for point, gene in zip(points, genes, strict=True)]
    donor_first = (True in roles[0]) + (False in roles[1])
    donor_second = (False in roles[0]) + (True in roles[1])
    distant = first.chrom != second.chrom or second.position - first.position >= 1_000_000
    orders = [(0, 1) if donor_first >= donor_second else (1, 0)]
    if donor_first == donor_second and distant:
        orders.append((1, 0))
    strong = sum(split) + mates >= 2 or (sites == ("splice-site", "splice-site") and sum(cover) < 200 and distant)
    for pair in rules:
        if not strong:
            matches = [_REGION.fullmatch(item) for item in pair]
            if not all(match and (match[4] is None or match[3] == match[4]) for match in matches):
                continue
        for order in orders:
            if all(_rule_matches(rule, points[i], genes[i], by_gene[genes[i]], site=sites[i], other_site=sites[1 - i],
                                 own_split=split[i], other_split=split[1 - i], mates=mates, read_through=False,
                                 low_support=False, mate_gap=mate_gap)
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
    a, b = genes
    shared_strand = {tx.strand for tx in by_gene[a]} & {tx.strand for tx in by_gene[b]}
    if a != b and shared_strand and second.position - first.position <= 400_000:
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


def _relative_location_category(key, evidence, sites, by_gene, mate_index, mate_distance,
                                duplicate_mate_index=None, prefilter_splice_states=None, *,
                                mate_strands=None, mismatch_mate_index=None, early_realigned_splits=(),
                                mate_seed_exons=None):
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
    can_vote = (duplicate_mate_index is not None and evidence.strand_votes
                and not (evidence.late_realign_anchors or evidence.adjacent_split_evidence)
                and any(_arriba_splice_boundary(point, by_gene[gene]) for point, gene in zip((first, second), genes)))
    if not (needs_mate or can_vote):
        return _location_category(sites)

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
        return _location_category(sites)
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
    confirmed = _read_confirmed_splice_flags(row, by_gene, {}, mate_strands, {}, {})
    if confirmed is None:
        return _location_category(sites)
    if prefilter_splice_states is not None:
        prefilter_splice_states[key] = evidence, confirmed, frozenset(active_mates)
    if any(confirmed):
        return "splice"
    sites = tuple("exonic" if evidence.strand_exonic & (1 << side) else "intronic" for side in (0, 1))
    return _location_category(sites)


def _relative_context(candidates, by_gene, *, early_split_keys=(), prefilter_names=None,
                      early_mate_keys=(), merged_keys=(), mate_index=None,
                      mate_distance=ARRIBA_FALLBACK_MATE_DISTANCE, duplicate_mate_index=None,
                      prefilter_splice_states=None, mate_strands=None, mismatch_mate_index=None,
                      early_realigned_splits=(), mate_seed_exons=None):
    if prefilter_names is None:
        prefilter_names = {}
    active = set(early_mate_keys)
    categories = Counter()
    categorized = set()
    mate_index = {} if mate_index is None else mate_index
    intragenic = Counter()
    split_keys = set(early_split_keys)
    genes = set()
    for key, evidence, sites, event in candidates:
        first, second, gene_a, gene_b = key
        genes.update((gene_a, gene_b))
        retained = (name for _, name in evidence.filtered_fragments or ())
        local_first = min(chain(evidence.split_reads, evidence.discordant_mates, retained), default=None)
        if local_first is not None:
            prefilter_names[key] = min(prefilter_names.get(key, local_first), local_first)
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
                                                             mate_seed_exons=mate_seed_exons))):
            categories[category] += 1
            categorized.add(key)
        if not evidence.split_reads:
            continue
        if gene_a == gene_b and len(evidence.split_reads) >= 2:
            intragenic[event] += 1
        split_keys.add((first, second, gene_a, gene_b))
    if sum(categories.values()) < 100 or len(categories) < 4:
        categories = {"splice": 10, "exonic": 65, "intronic": 10, "mixed": 15}
    if intragenic["duplication"] + intragenic["inversion"] < 100:
        intragenic.update(duplication=1 - intragenic["duplication"], inversion=1 - intragenic["inversion"])
    # Only merge-adjacent and multi-map decisions precede the E-value.
    active.update(early_split_keys)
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
    fraction = len(read_through_genes) / max(1, len(split_genes))
    return burden, categories, intragenic, fraction


def _flanking_gene_coordinates(bins):
    # Each tile stores the full gene bounds. Take the interval from its first tile.
    starts, ends = defaultdict(set), defaultdict(set)
    for (chrom, tile), intervals in bins.items():
        for lo, hi, (_, symbol) in intervals:
            if tile == lo // _BIN:
                starts[chrom].add((lo, symbol))
                ends[chrom].add((hi - 1, symbol))
    return {chrom: (sorted(ends[chrom]), sorted(starts[chrom])) for chrom in starts}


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
    multiplier = max(burden[gene] for gene in genes)
    expected = multiplier * max(1, mapped / 20_000_000 * 0.02 ** (count - 2))
    distance = max(1, second.position - first.position)
    if _relative_intragenic(first, second, genes, by_gene):
        if intragenic_distance is not None:
            distance = max(1, intragenic_distance(first, second, genes))
        expected *= 2 * intragenic.get(event, 1) / (intragenic["duplication"] + intragenic["inversion"])
        expected *= max(count - 0.42, 0.58) ** -2.11 * 10 ** -1.11
        expected *= (min(1000, max(400, distance)) / 1000) ** -2
        expected *= (min(400, distance) / 400) ** -4.58
    else:
        expected *= max(count - 0.73, 0.27) ** -2.28 * 10 ** -1.75
        if _arriba_read_through(first, second):
            expected *= (distance / 400_000) ** -0.63
            expected *= 1 + (max(0, fraction - 0.25) * 20) ** 2
        elif first.chrom == second.chrom and distance < 400_000:
            expected *= (distance / 400_000) ** -1.53
    return expected * 4 * max(categories["splice"], categories[_location_category(sites)]) / sum(categories.values())


def _genomic_sites(path: Path | None):
    pairs = defaultdict(lambda: defaultdict(list))
    if path is None:
        return {}
    for chrom_a, position_a, direction_a, chrom_b, position_b, direction_b in _read_genomic_breakends(path):
        a = chrom_a.removeprefix("chr"), position_a, direction_a
        b = chrom_b.removeprefix("chr"), position_b, direction_b
        first, second = sorted((a, b))
        pairs[first[0], second[0], first[2], second[2]][first[1]].append(second[1])
        if first[0] != second[0]:
            pairs[second[0], first[0], second[2], first[2]][second[1]].append(first[1])
    return {key: (sorted(partners), partners) for key, partners in pairs.items()}


def _read_genomic_breakends(path):
    if path.name.endswith((".vcf", ".vcf.gz", ".vcf.bgz", ".bcf")):
        directions = {"DEL": ("downstream", "upstream"), "DUP": ("upstream", "downstream"),
                      "INV": ("downstream", "downstream")}
        with VariantFile(str(path)) as variants:
            for record in variants:
                if "PASS" not in record.filter:
                    continue
                kind = record.info.get("SVTYPE")
                if kind in directions:
                    # HTSlib can infer `stop` from REF or expand END to cover REF.
                    # Genomic support uses the coordinate explicitly declared in INFO.
                    info_fields = str(record).split("\t", 8)[7].rstrip().split(";")
                    end_field = next((field[4:] for field in info_fields if field.startswith("END=")), "")
                    try:
                        end = int(end_field) - 1
                    except ValueError:
                        continue
                    left, right = directions[kind]
                    yield record.chrom, record.start, left, record.chrom, end, right
                    if kind == "INV":
                        yield record.chrom, record.start, "upstream", record.chrom, end, "upstream"
                    continue
                for alt in record.alts or ():
                    match = _BREAKEND.search(alt)
                    if match:
                        chrom, position = match.groups()[:2] if match[1] is not None else match.groups()[2:]
                        yield (record.chrom, record.start, "upstream" if match.start() == 0 else "downstream",
                               chrom, int(position) - 1, "upstream" if match[1] is not None else "downstream")
                    else:
                        kind = alt.strip("<>").partition(":")[0]
                        if kind in directions:
                            left, right = directions[kind]
                            yield record.chrom, record.start, left, record.chrom, record.stop - 1, right
                            if kind == "INV":
                                yield record.chrom, record.start, "upstream", record.chrom, record.stop - 1, "upstream"
        return
    directions = {"-": "upstream", "+": "downstream", "upstream": "upstream", "downstream": "downstream"}
    opener = open_gzip if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt", encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            try:
                a, b, left, right = line.rstrip().split("\t")[:4]
                chrom_a, position_a = a.rsplit(":", 1)
                chrom_b, position_b = b.rsplit(":", 1)
                yield chrom_a, int(position_a) - 1, directions[left], chrom_b, int(position_b) - 1, directions[right]
            except (KeyError, ValueError) as error:
                raise ValueError(f"Invalid Arriba genomic breakpoint in {path}, row {number}") from error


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
    key = first.chrom.removeprefix("chr"), second.chrom.removeprefix("chr"), first.direction, second.direction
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


def _homologous(fasta, first, second, genes, by_gene, *, limit: float = 0.30):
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
    sequence = fasta.fetch(*small[:3]).upper()
    target = fasta.fetch(*large[:3]).upper()
    if small[3] != large[3]:
        target = target.translate(COMPLEMENT)[::-1]
    return _reference_words_homologous(sequence, target, limit)


def _reference_words_homologous(sequence, target, limit):
    threshold = limit * len(sequence)
    if homologous_by_sampled_words is not None and sequence.isascii() and target.isascii():
        query_bytes, target_bytes = sequence.encode("ascii"), target.encode("ascii")
        # The Python reference semantics also allow literal IUPAC symbols
        # other than N. Only ordinary DNA takes the two-bit path.
        if not query_bytes.translate(None, b"ACGTN") and not target_bytes.translate(None, b"ACGTN"):
            query = np.frombuffer(query_bytes.translate(_HOMOLOGY_BASE_CODES), dtype=np.uint8)
            subject = np.frombuffer(target_bytes.translate(_HOMOLOGY_BASE_CODES), dtype=np.uint8)
            return bool(homologous_by_sampled_words(query, subject, threshold))
    width, stride = 16, 8
    kmers = {target[i:i + width] for i in range(len(target) - width + 1)}
    matches = sum(sequence[i:i + width] in kmers and "N" not in sequence[i:i + width]
                  for i in range(0, len(sequence) - width, stride))
    return bool(sequence) and matches * stride >= threshold


def _filter_intergenic_homologs(events, rejections, fasta, by_gene, flanks, limit):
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
            active.append((row, point, partner, models))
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
    for row, point, partner, models in active:
        cluster = clusters[point.chrom, point.position]
        first = point.chrom, cluster[1], stops[cluster], "+"
        start = min(model.bounds[0] for model in models)
        stop = max(model.bounds[1] for model in models)
        second = partner.chrom, start, stop, models[0].strand
        small, large = sorted((first, second), key=lambda bound: bound[2] - bound[1])
        if small[0] == large[0] and max(small[1], large[1]) < min(small[2], large[2]):
            continue
        sequence = fasta.fetch(*small[:3]).upper()
        if len(sequence) <= 16:
            continue
        if small[3] != large[3]:
            sequence = sequence.translate(COMPLEMENT)[::-1]
        extension = min(reference_lengths[large[0]], large[2] + 15)
        target = fasta.fetch(large[0], large[1], extension).upper()
        if _reference_words_homologous(sequence, target, limit):
            row["reason"] = "homologs"


def _filter_homologous_candidates(events, fasta, by_gene, limit):
    cache = {}

    def homologous(a, b, point_a, point_b):
        if a == b:
            return False
        key = tuple(sorted(((a, point_a.chrom), (b, point_b.chrom))))
        if key not in cache:
            cache[key] = _homologous(fasta, point_a, point_b, (a, b), by_gene, limit=limit)
        return cache[key]

    peers = defaultdict(list)
    active = [row for row in events if row["reason"] == "."]
    active.sort(key=lambda row: (-(sum(bool(count) for count in row["split"]) + bool(row["discordant"])),
                                 -row["support"], row["expected"]))
    for row in active:
        first, second = row["first"], row["second"]
        gene_a, gene_b = row["genes"]
        if homologous(gene_a, gene_b, first, second):
            row["reason"] = "homologs"
            continue
        sides = ((gene_a, gene_b, second), (gene_b, gene_a, first))
        if any(point != other_point and homologous(partner, other, point, other_point)
               for anchor, partner, point in sides for other, other_point in peers[anchor]):
            row["reason"] = "homologs"
            continue
        for anchor, partner, point in sides:
            peers[anchor].append((partner, point))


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


def _coverage_windows(point, anchor):
    scan, window = max(200, anchor), _COVERAGE_WINDOW
    slack = 200 if not anchor else 0
    if point.direction == "upstream":
        return range(max(0, (point.position - slack) // window + 1), (point.position + scan) // window + 1)
    return range(max(0, (point.position - scan) // window), (point.position + slack) // window)


def _gene_extent(point, transcripts):
    bounds = [tx.bounds for tx in transcripts if tx.chrom == point.chrom]
    return (min(a for a, _ in bounds), max(b for _, b in bounds)) if bounds else None


def _both_breakpoints_overlap_genes(first, second, genes, by_gene):
    return first.chrom == second.chrom and all(
        (bounds := _gene_extent(point, by_gene[gene])) and bounds[0] <= first.position <= second.position < bounds[1]
        for point, gene in zip((first, second), genes, strict=True)
    )


def _end_to_end(first, second, genes, sites, by_gene, split, discordant, *, read_through, viral):
    if first.chrom in viral or second.chrom in viral:
        return False
    if not read_through and genes[0] != genes[1] and "splice-site" in sites:
        return False
    points = first, second
    left, right = (_gene_extent(point, by_gene[gene]) for point, gene in zip(points, genes, strict=True))
    overlaps = _both_breakpoints_overlap_genes(first, second, genes, by_gene)
    if not (min(split) + discordant == 0 or sum(split) == 0 or overlaps and min(split) == 0):
        return False
    compatible = all(not by_gene[gene] or any(
        tx.chrom == point.chrom and tx.reverse == (point.direction == "downstream") for tx in by_gene[gene]
    ) for point, gene in zip(points, genes, strict=True))
    if not compatible:
        return False
    if discordant < 10 or first.chrom == second.chrom and second.position - first.position < 1_000_000:
        return True
    return (set(sites) <= {"exonic", "splice-site"} and left is not None and right is not None
            and all(_exonic_length(by_gene[gene]) < (hi - lo) * 0.34
                    for gene, (lo, hi) in zip(genes, (left, right), strict=True)))


def _prescreen_event(first, second, genes, sites, event, split, discordant, cover, by_gene, expression, *,
                     expression_threshold, candidate_counts, disabled, near_ends, viral):
    both_spliced = sites == ("splice-site", "splice-site")
    if event == "read-through" and "marginal_read_through" not in disabled:
        relative = []
        for point, gene in zip((first, second), genes, strict=True):
            if bounds := _gene_extent(point, by_gene[gene]):
                lo, hi = bounds
                distance = hi - 1 - point.position if point.direction == "downstream" else point.position - lo
                relative.append(distance / max(1, hi - lo - 1))
        if relative and max(relative) < 0.01 and sum(split) + discordant < 0.07 * max(cover):
            return "marginal_read_through"
    for gene in genes:
        if ("in_vitro" not in disabled and not both_spliced
                and expression[gene] >= expression_threshold and candidate_counts[gene] >= 5
                and (not discordant or max(split) > 5 * discordant)):
            return "in_vitro"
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
    both_spliced = all(row["confidence_spliced"] if splice_flags is None else splice_flags)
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
    if evidence.adjacent_split_evidence and not _short_itd(row["first"], row["second"], *row["genes"]):
        # Merging ordinary neighboring calls increases split counts while their
        # raw read lists remain attached to the original breakpoints.
        active_splits = active_splits - (evidence.merged_split_names or ())
        raw_count -= len(evidence.split_reads) - len(active_splits)
        raw_count -= sum(sum(neighbor.discarded_reads.values()) for _, neighbor in evidence.adjacent_split_evidence)
    active_multi = discarded_multi = 0
    if multimappers:
        active_mates = evidence.discordant_mates.difference(evidence.split_reads)
        active_multi = sum(name in multimappers for name in active_splits) + sum(
            name in multimappers for name in active_mates)
        filtered = evidence.filtered_fragments or ()
        discarded_multi = sum(name in multimappers for _, name in filtered)
        discarded_multi += sum(name in multimappers and (2, name) not in filtered
                               for name in evidence.filtered_mate_strand_members or ())
    if 2 * (active_multi + discarded_multi) >= raw_count:
        return 0
    return max(1, len(active_splits) + row["discordant"] - active_multi)


def _recover_both_spliced(candidates, count_votes, *, strand_splice_flags=None):
    def both_spliced(row):
        observed = strand_splice_flags(row) if strand_splice_flags is not None else None
        return all(row["confidence_spliced"] if observed is None else observed)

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


def _select_best_mate_rejections(alternatives, split_winners):
    for row in alternatives:
        if row["reason"] == "." and (row["genes"], _orientation_key(row)) in split_winners:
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
        exonic = tuple(site in sites for site in row["sites"])
        best_exonic = tuple(site in sites for site in current["sites"])
        if exonic != best_exonic:
            # Arriba compares the two sides individually in candidate visitation order.
            return any(new and not best for new, best in zip(exonic, best_exonic, strict=True))
        for side in ("first", "second"):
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
                    or bisect_left(ends, (previous + 1, "")) != bisect_left(ends, (position + 1, ""))
                    or bisect_left(starts, (previous + 1, "")) != bisect_left(starts, (position + 1, ""))):
                cluster_start = position
            cluster_at[chrom, position] = chrom, cluster_start
            previous = position
    return cluster_at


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
        group = tuple(cluster_at[point.chrom, point.position] if gene[0].startswith("intergenic:") else gene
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
        group = partner, partner_gene, intergenic_a, point.direction, clusters[point.chrom, point.position]
        groups[group].append(key)
    families = {}
    for keys in groups.values():
        genes = sorted({key[2:] for key in keys})
        if len(genes) > 1:
            families.update((key, genes) for key in keys)
    return families


def _arriba_splice_boundary(point, models):
    upstream = point.direction == "upstream"
    for tx in models:
        if tx.chrom != point.chrom or not tx.exons:
            continue
        # Transcript models are in transcript order. Arriba uses the previous
        # or next exon in ascending genomic coordinates, on either strand.
        terminal = tx.exons[-1 if upstream == tx.reverse else 0]
        for lo, hi in tx.exons:
            boundary = lo if upstream else hi - 1
            if abs(point.position - boundary) > 2:
                continue
            if (lo, hi) != terminal:
                return True
            if any(start <= boundary < end or (len(tx.exons) == 1 and start < hi and end > lo)
                   for start, end, _ in tx.cds):
                return True
    return False


def _read_confirmed_splice_flags(row, by_gene, contig_order, mate_strands, mate_seed_exons, mate_ballots):
    """Use the pre-promoter strand vote to determine whether each breakend is spliced."""
    if not row["has_split_fragment"]:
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
                     selection_flanks=None):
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

    itd_reasons = {"min_support", "relative_support", "hairpin", "same_gene", "short_anchor", "intragenic_exonic"}
    exclude_isoforms = {"merge_adjacent", "blacklist", "end_to_end", "duplicates"}
    if "select_best" not in disabled:
        selection_groups = grouped if selection_flanks is None else _breakpoint_selection_groups(events, selection_flanks)
        for candidates in selection_groups.values():
            _select_best_breakpoints(candidates)
        if split_winners is not None:
            split_winners.update((row["genes"], _orientation_key(row)) for row in events
                                 if row["reason"] == "." and any(row["split"]))

    for candidates in grouped.values():
        if "many_spliced" not in disabled:
            _recover_many_spliced(candidates, min_spliced, isoform_splice_flags)
        for row in candidates:
            intragenic = row["genes"][0] == row["genes"][1]
            if row["reason"] == ".":
                continue
            if ("internal_tandem_duplication" not in disabled and intragenic and row["reason"] in itd_reasons
                    and row["event"] == "duplication" and row["distance"] <= 100
                    and sum(row["split"]) >= 10 and row["sites"] == ("exonic", "exonic")
                    and sum(row["split"]) >= 0.07 * (sum(row["split"]) + max(row["cover"]))):
                row["reason"], row["recovered"] = ".", "internal_tandem_duplication"

    if genomic_filter_viral is not None:
        filter_fusions_without_genomic_support(events, genomic_filter_viral)

    for row in events:
        if (reason := row.get("late_readthrough_filter")):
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
        directions = defaultdict(list)
        for row in candidates:
            if row["reason"] == ".":
                directions[_orientation_key(row)].append(row)
        for row in candidates:
            if row["reason"] == "." or row["reason"] in exclude_isoforms:
                continue
            direction = _orientation_key(row)
            if not any(any(abs(row[side].position - other[side].position) > 2 for side in ("first", "second"))
                       for other in directions[direction]):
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
                             known_fusions: Path | None = None, genomic_sv: Path | None = None,
                             max_expected: float = 0.3, require_genomic_support: bool = False,
                             interesting_contigs: tuple[str, ...] | str | None = None,
                             viral_contigs: tuple[str, ...] | str | None = None, top_viral_contigs: int = 5,
                             viral_covered_fraction: float = 0.05, disabled_filters: tuple[str, ...] | str | None = None,
                             genomic_distance: int = 100_000, exonic_fraction: float = 0.33,
                             mismatch_pvalue: float = 0.01, external_duplicate_marking: bool = False,
                             max_homolog_identity: float = 0.30, max_mismapper_fraction: float = 0.8,
                             parallel_scan: bool = False, annotation_cache: Path | None = None) -> None:
    """Write filtered breakpoint evidence and translated coding products."""
    # Reading a tiny BAM in the main process is cheaper than starting workers
    # and copying the gene index to them. The scans use the same independent streams.
    parallel_scan = parallel_scan and Path(bam).stat().st_size > _PARALLEL_FUSION_SCAN_MIN_BAM_BYTES
    bins, by_gene = cached_gene_annotation(gtf, annotation_cache, lambda path: _gene_bins(transcript_models(path)))
    disabled = _disabled_filters(disabled_filters)
    if not 0 <= mismatch_pvalue <= 1:
        raise ValueError("Arriba mismatch p-value must be between zero and one")
    if not 0 < max_homolog_identity <= 1:
        raise ValueError("Arriba homolog identity must be greater than zero and at most one")
    if not 0 <= max_mismapper_fraction <= 1:
        raise ValueError("Arriba mismapper fraction must be between zero and one")
    if require_genomic_support and "no_genomic_support" not in disabled and genomic_sv is None:
        raise ValueError("The no_genomic_support filter requires a structural variant VCF or breakpoint TSV")
    def host_annotation(chrom, position):
        genes = _fusion_genes(bins, Breakpoint(chrom, position, "upstream"))
        return ((name, symbol == "intergenic") for name, symbol in genes)

    viral_filters = viral_contig_filters(bam, reference, contig_patterns(viral_contigs), top=top_viral_contigs,
                                         minimum_fraction=viral_covered_fraction, host_annotation=host_annotation)
    mate_exonic_evidence = None if "intragenic_exonic" in disabled else {}
    mate_strands = {}
    mate_seed_exons = {}
    use_spliced_recovery = "spliced" not in disabled
    chimeric_gene_reads = (defaultdict(set) if use_spliced_recovery or not {"select_best", "in_vitro"} & disabled
                           else None)
    spliced_multihits = defaultdict(dict) if use_spliced_recovery else None
    readthrough_names = set()
    flanks = _flanking_gene_coordinates(bins)
    interesting = () if "uninteresting_contigs" in disabled else contig_patterns(interesting_contigs)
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
    candidates, mates, mapped, expression, rejected_chimeric_pairs = _collect(
        bam, reference, bins, by_gene, min_mapq, interesting, viral_filters, disabled,
        mismatch_pvalue, external_duplicate_marking, mate_distance,
        mate_exonic_evidence=mate_exonic_evidence, chimeric_gene_reads=chimeric_gene_reads,
        readthrough_names=readthrough_names, duplicate_mate_rows=duplicate_mate_rows, parallel_scan=parallel_scan,
        in_vitro_mates=in_vitro_mates, in_vitro_mismatches=in_vitro_mismatches,
        selection_mismatches=selection_mismatches, selection_seed_geometry=selection_seed_geometry,
        lexical_owners=lexical_owners, gene_selection_mates=gene_selection_mates,
        gene_selection_splits=gene_selection_splits, original_split_reads=original_split_reads,
        minimum_mate_rows=minimum_mate_rows, mate_strands=mate_strands, mate_seed_exons=mate_seed_exons,
        spliced_multihits=spliced_multihits,
    )
    spliced_multimappers = {name for name, hits in (spliced_multihits or {}).items()
                           if sum(flags == 3 for flags in hits.values()) > 1}
    del spliced_multihits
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
    chimeric_expression = sorted(chimeric_counts.values())
    chimeric_expression_threshold = (chimeric_expression[int(0.998 * len(chimeric_expression))]
                                     if chimeric_expression else 0)
    rt_threshold = None if "in_vitro" in disabled or not chimeric_expression else chimeric_expression_threshold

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
    # Keep low-support mate-only candidates for the discarded fusion table.
    minimum_mates = 1 if min_support > 1 and "min_support" not in disabled else max(2, min_support)
    _mate_only_candidates(candidates, mates, mate_distance, minimum_mates)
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
                                                   flanks=flanks, dummy_reads=dummy_reads, provisional_min_support=low_support_mates)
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
    known = () if "known_fusions" in disabled else _known_pairs(known_fusions)
    genomic = _genomic_sites(genomic_sv)
    annotated = []
    endpoint_windows = defaultdict(lambda: (set(), set()))
    candidate_windows = {}
    merged_rejections = {}
    combined = (candidates.items() if "merge_adjacent" in disabled else
                _merge_adjacent(candidates, rejected=merged_rejections))
    for (first, second, gene_a, gene_b), evidence in sorted(combined):
        _discard_small_tandem_hairpins(evidence)
        sites = (_site(first, by_gene[gene_a]), _site(second, by_gene[gene_b]))
        event = _classify(first, second, (gene_a, gene_b), by_gene)
        key = first, second, gene_a, gene_b
        annotated.append((key, evidence, sites, event))
        if "no_coverage" not in disabled:
            windows = []
            for side, (point, gene) in enumerate(((first, gene_a), (second, gene_b))):
                anchor = max((spans[side] for spans in evidence.anchor_spans.values()), default=0)
                search = None if _terminal_exon(point, by_gene[gene]) else _coverage_windows(point, anchor)
                if search is not None:
                    endpoint_windows[point.chrom][point.direction == "downstream"].update(search)
                windows.append(search)
            candidate_windows[key] = windows
    candidate_counts = Counter(gene for key, _, _, _ in annotated for gene in set(key[2:]))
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
    context = _relative_context(annotated, by_gene, early_split_keys=original_split_keys,
                                prefilter_names=prefilter_names, early_mate_keys=prefilter_mates,
                                merged_keys=merged_rejections, mate_index=mates_by_breakpoint,
                                mate_distance=mate_distance, duplicate_mate_index=duplicate_mates_by_breakpoint,
                                prefilter_splice_states=prefilter_splice_states, mate_strands=mate_strands,
                                mismatch_mate_index=selection_mismatch_index,
                                early_realigned_splits=early_realign_split_keys, mate_seed_exons=mate_seed_exons)
    del prefilter_names, prefilter_mates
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
            rules = _read_rule_pairs(blacklist, point_chromosomes=chromosomes,
                                     point_breakpoints=blacklist_breakpoints, mate_gap=mate_distance)
            blacklisted = _BlacklistLookup(rules, by_gene, breakpoints=blacklist_breakpoints, mate_gap=mate_distance)
    readthrough_endpoints = set()
    pool = (ProcessPoolExecutor(max_workers=1, mp_context=get_context("spawn"))
            if parallel_scan and all_breakpoints else nullcontext())
    with pool as scan:
        confidence = (scan.submit(fragment_coverage, bam, all_breakpoints,
                                  external_duplicate_marking=external_duplicate_marking)
                      if scan is not None else None)
        coverage, endpoints = _normal_coverage(bam, all_breakpoints, endpoint_windows,
                                              readthrough_names=readthrough_names,
                                              readthrough_endpoints=readthrough_endpoints if readthrough_names else None)
        confidence_coverage = (confidence.result() if confidence is not None else
                               fragment_coverage(bam, all_breakpoints,
                                                 external_duplicate_marking=external_duplicate_marking))
    expressed = sorted(expression.values())
    expression_threshold = expressed[int((len(expressed) - 1) * 0.998)] if expressed else float("inf")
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
        fasta = _FusionReference(raw_fasta)
        contig_order = {chrom: index for index, chrom in enumerate(raw_fasta.references)}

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
                                                read_through=event == "read-through", low_support=expected >= max_expected,
                                                mate_gap=mate_distance)):
                    reannotated_blacklisted_orientations.add(orientation)
        deferred_mismappers = []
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
            if proper_readthrough:
                filters_disabled = filters_disabled | {"no_coverage"}
            discordant_mismappers = set()
            families = intergenic_mate_families.get(key, ((gene_a, gene_b),))
            mates_already_collected = (key in surviving_exonic_mates or is_gene_selection
                                       or reporting_rejection and not is_mate_rejection)
            matches = () if mates_already_collected else (
                match for genes in families for match in _matching_discordant_mates(
                    mates_by_breakpoint, first, second, genes, mate_distance,
                    by_gene=by_gene, exact=evidence.has_split_fragments(),
                )
            )
            for name, mismapper, exonic in matches:
                (discordant_mismappers if mismapper else evidence.discordant_mates).add(name)
                evidence.exonic_support |= exonic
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
            raw_duplicate_mates = len(duplicate_names)
            for name in duplicate_names:
                evidence.retain_filtered_fragment(2, name)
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
                defer_realign = (first.chrom != second.chrom and one_intergenic and not raw.discordant_mates
                                 and not remaining_mismappers and raw_expected < max_expected and not raw_in_vitro)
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
                    raw.strand_votes = {(role, name): vote for (role, name), vote in (evidence.strand_votes or {}).items()
                                        if name in raw.split_reads or (role, name) in raw.filtered_fragments}
                    evidence = raw
                    discordant = evidence.discordant_mates
                    discordant_mismappers.clear()
                    early_split_expected = raw_expected
            split = tuple(sum(side == i for _, _, side in evidence.split_reads.values()) for i in (0, 1))
            support = len(evidence.split_reads) + len(discordant)
            scoring_sites = sites
            early_splice = prefilter_splice_states.get(key)
            confirmed_splice = (early_splice[1] if early_splice is not None and early_splice[0] is evidence
                                and early_splice[2] == discordant and not discordant_mismappers else None)
            prefilter_sites = None
            if confirmed_splice is not None:
                prefilter_sites = tuple("splice-site" if spliced else
                                        "exonic" if evidence.strand_exonic & (1 << side) else "intronic"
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
            expected = early_split_expected if early_split_expected is not None else score_expected(
                first, second, (gene_a, gene_b), scoring_sites, event, support, mapped, context, by_gene,
            )
            cover = (coverage[first.chrom, first.position], coverage[second.chrom, second.position])

            low_count = "min_support" not in disabled and (support < min_support or (
                is_selection_mate and not relative_mate
                and _breakpoint_in_partner_gene(first, second, gene_a, gene_b, by_gene)
            ))
            low_relative = "relative_support" not in disabled and (expected >= max_expected or relative_mate)
            known_event = (support > 0 and (low_count or low_relative) and _known_fusion(
                known, first, second, (gene_a, gene_b), by_gene, sites, split, len(discordant), cover, mate_distance
            ))
            blocked = (not is_rt_rejection and "blacklist" not in filters_disabled and support > 0
                       and blacklisted is not None
                       and blacklisted.matches(
                                   first, second, (gene_a, gene_b), sites=sites, split=split,
                                   mates=len(discordant), read_through=event == "read-through",
                                   low_support=expected >= max_expected, mate_gap=mate_distance))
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
                                                low_support=expected_before_realign >= max_expected, mate_gap=mate_distance)):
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
                                                    low_support=raw_expected >= max_expected, mate_gap=mate_distance)):
                        reannotated_blacklisted_orientations.add((genes, _breakpoint_orientation(first, second)))
            defer_blacklist = proper_readthrough or key in surviving_exonic_mates or deferred_realign is not None
            late_readthrough_filter = "blacklist" if defer_blacklist and blocked else None
            if proper_readthrough and not both_spliced and "no_coverage" not in disabled and not late_readthrough_filter:
                searches = candidate_windows[key]
                has_coverage = all(search is None or any(
                    (point.chrom, point.direction, window) in readthrough_endpoints for window in search
                ) for point, search in zip((first, second), searches, strict=True))
                if not has_coverage:
                    late_readthrough_filter = "no_coverage"
            short_anchor = ("short_anchor" not in disabled and not both_spliced and evidence.anchor_spans
                            and any(max(values[i] for values in evidence.anchor_spans.values()) < min_anchor for i in (0, 1)))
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
            elif not evidence.split_reads and not discordant:
                reason = (evidence.discarded_reads.most_common(1)[0][0] if evidence.discarded_reads else "no_support")
            elif proper_readthrough and "non_coding_neighbors" not in disabled and not any(
                tx.cds for gene in (gene_a, gene_b) for tx in by_gene[gene]
            ):
                reason = "non_coding_neighbors"
            elif ("intragenic_exonic" not in filters_disabled and first.chrom == second.chrom
                  and not (evidence.split_reads and both_spliced)
                  and (set(sites) <= {"exonic", "splice-site"} or evidence.strand_exonic == 3)
                  and (gene_a == gene_b or _breakpoint_in_partner_gene(first, second, gene_a, gene_b, by_gene))
                  and (genomic_match is None or not blocked)
                  and _intragenic_exonic_interval(first, second, by_gene[gene_a], exon_boundaries, exonic_fraction)):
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
            elif blocked and not defer_blacklist:
                # The blacklist can replace an earlier rejection when genomic
                # evidence makes the fusion eligible for recovery.
                if known_event or genomic_match is not None:
                    reason = "blacklist"
                elif low_count:
                    reason = "min_support"
                elif low_relative:
                    reason = "relative_support"
                else:
                    reason = "blacklist"
            elif (("mismappers" not in disabled and (mismapped := evidence.discarded_reads["mismappers"]))
                  and mismapped >= floor(max_mismapper_fraction * (mismapped + len(evidence.split_reads) + len(discordant)))):
                reason = "mismappers"
            elif low_count and not known_event:
                reason = "min_support"
            elif low_relative and not known_event:
                reason = "relative_support"
            elif (support == 2 and not known_event and rt_threshold is not None
                  and (prefilter_sites == ("exonic", "exonic")
                       or evidence.merged_split_names and not discordant
                       and set(prefilter_sites or scoring_sites) == {"exonic", "intronic"})
                  and not _mate_selection_expression_allows(first, second, (gene_a, gene_b), bins,
                                                            chimeric_counts, rt_threshold)):
                # Adjacent merged split reads contribute to the original RT
                # support limit even though their lists stay at their own cut sites.
                reason = "in_vitro"
            elif ("intronic" not in disabled and not evidence.exonic_support
                  and first.chrom not in viral_filters[0] and second.chrom not in viral_filters[0]):
                reason = "intronic"
            elif short_anchor and deferred_realign is None:
                reason = "short_anchor"
            elif ("non_coding_neighbors" not in disabled and event == "read-through"
                  and not any(tx.cds for gene in (gene_a, gene_b) for tx in by_gene[gene])):
                reason = "non_coding_neighbors"
            else:
                searches = candidate_windows.get((first, second, gene_a, gene_b), (None, None))
                near_ends = tuple(search is None or any((point.chrom, point.direction, window) in endpoints for window in search)
                                  for point, search in zip((first, second), searches, strict=True))
                reason = _prescreen_event(
                    first, second, (gene_a, gene_b), scoring_sites, event, split, len(discordant), cover, by_gene, expression,
                    expression_threshold=expression_threshold, candidate_counts=candidate_counts,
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
                            early_minimum_rejections.append((evidence, late))
                        elif (pending and remaining_mismappers
                              and ("relative_support" in disabled or raw_expected < max_expected)
                              and not ("blacklist" not in filters_disabled and blacklisted is not None
                                       and blacklisted.matches(first, second, genes, sites=raw_sites, split=raw_split,
                                                               mates=len(remaining_mismappers),
                                                               read_through=event == "read-through",
                                                               low_support=raw_expected >= max_expected,
                                                               mate_gap=mate_distance))):
                            shared_late_mismappers.update(late)
            if (is_realigned_selection or is_gene_selection) and (reason != "." or relative_mate):
                continue
            if relative_mate and reason != "relative_support":
                continue
            if reason == "relative_support" and not (evidence.split_reads or evidence.discarded_reads
                                                      or raw_duplicate_mates or discordant_mismappers):
                early_ballot = mate_ballots.get(key)
                if early_ballot is not None and early_ballot[0] == discordant:
                    evidence.discarded_reads.update(early_ballot[1].values())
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
                    raw_duplicate_mates = 0
            confidence_spliced = (False, False)
            if confirmed_splice is not None:
                confidence_spliced = confirmed_splice
            elif has_split_fragment:
                confidence_spliced = (_confidence_splice(first, sites[0], by_gene[gene_a]),
                                      _confidence_splice(second, sites[1], by_gene[gene_b]))
            row = dict(first=first, second=second, genes=(gene_a, gene_b), reason=reason, split=split,
                               evidence=evidence, late_readthrough_filter=late_readthrough_filter,
                               support=support, discordant=len(discordant), expected=expected, sites=sites,
                               event=event, genomic=genomic_match, recovered="known_fusions" if known_event and reason == "." else ".",
                               overlapping_genes=_both_breakpoints_overlap_genes(first, second, (gene_a, gene_b), by_gene),
                               distance=abs(second.position - first.position),
                               raw_support=support + sum(evidence.discarded_reads.values()) + raw_duplicate_mates,
                               cover=cover,
                               confidence_spliced=confidence_spliced, has_split_fragment=bool(has_split_fragment),
                               prefilter_sites=prefilter_sites,
                               confidence_cover=tuple(min(65535, confidence_coverage[point.chrom, direction_window(point)])
                                                      for point in (first, second)),
                               crosses_gene_boundary=any(
                                   (extent := _gene_extent(point, by_gene[gene]) or (point.position, point.position + 1))
                                   and extent[0] <= other.position < extent[1]
                                   for point, other, gene in ((first, second, gene_a), (second, first, gene_b))
                               ))
            if (rt_threshold is not None and reason in {"min_support", "relative_support", "homopolymer"}
                    and support == 1
                    and not _mate_selection_expression_allows(first, second, (gene_a, gene_b), bins,
                                                              chimeric_counts, rt_threshold)):
                # Arriba can reclassify an already discarded singleton when
                # a strand-confirmed breakpoint is spliced. Its other support,
                # coverage, and exonic-ratio conditions are automatic here.
                spliced = _read_confirmed_splice_flags(row, by_gene, contig_order, mate_strands,
                                                       mate_seed_exons, mate_ballots)
                if spliced is not None and any(spliced):
                    row["reason"] = "in_vitro"
            reporting_events.append(row)
            if deferred_realign is not None:
                deferred_mismappers.append((row, deferred_realign))

        for evidence, names in early_minimum_rejections:
            if shared := names & shared_late_mismappers:
                evidence.discarded_reads["mismappers"] += len(shared)

        def filter_late_fusions(rows):
            if "homologs" not in disabled:
                _filter_homologous_candidates(rows, fasta, by_gene, max_homolog_identity)
                _filter_intergenic_homologs(rows, rejection_events, fasta, by_gene, flanks, max_homolog_identity)
            _filter_deferred_split_mismappers(deferred_mismappers, max_mismapper_fraction)

        genomic_filter_viral = viral_filters[0] if require_genomic_support and "no_genomic_support" not in disabled else None
        split_winners = set()
        def isoform_splice_flags(row):
            if "read_confirmed_splice_flags" not in row:
                row["read_confirmed_splice_flags"] = _read_confirmed_splice_flags(
                    row, by_gene, contig_order, mate_strands, mate_seed_exons, mate_ballots)
            return row["read_confirmed_splice_flags"]

        _retain_isoforms(events, min_spliced=4, disabled=disabled, genomic_filter_viral=genomic_filter_viral,
                         split_winners=split_winners if selection_events else None, spliced_vote=spliced_vote,
                         isoform_splice_flags=isoform_splice_flags, genomic_available=genomic_sv is not None,
                         late_filters=filter_late_fusions, selection_flanks=flanks)
        assign_fusion_confidence(events)
        for competitors in competing_mate_events.values():
            # A stronger eligible mate-only breakpoint suffices to rule out a
            # competitor even when the split evidence did not survive annotation.
            _select_best_breakpoints(competitors)
            rejection_events.extend(row for row in competitors if row["reason"] == "select_best")
        assign_fusion_confidence(rejection_events)
        selection_rejections = list(_select_best_mate_rejections(selection_events, split_winners))
        for row in selection_events:
            key = row["first"], row["second"], *row["genes"]
            if row["reason"] == "." and key in preblacklist_duplicate_support:
                duplicates = preblacklist_duplicate_support[key]
                row["reason"] = "select_best"
                row["raw_support"] += len(duplicates)
                row["evidence"].discarded_reads["duplicates"] += len(duplicates)
                selection_rejections.append(row)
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
            winner = next(row for row in rows if row["reason"] == ".")
            if winner["support"] <= known_mate_only_support[orientation]:
                continue
            filter_fusions_without_genomic_support((winner,), genomic_filter_viral)
            if winner["reason"] == "no_genomic_support":
                selection_rejections.extend(rows)
        assign_fusion_confidence(selection_rejections)
        events.extend(rejection_events)
        events.extend(selection_rejections)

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

        for row in events:
            first, second = row["first"], row["second"]
            gene_a, gene_b = row["genes"]
            reason, genomic_match = row["reason"], row["genomic"]
            a_label, b_label = (f"{point.chrom}:{point.position + 1}" for point in (first, second))
            fusion_id = "|".join((gene_a[0], gene_b[0], a_label, b_label, first.direction, second.direction))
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
            if row["evidence"].excluded_mate_contigs:
                cover = tuple(count if contig_matches(point.chrom, interesting) else "."
                              for point, count in zip((first, second), cover, strict=True))
            name_a, identifier_a = _reported_gene(gene_a, first, flanks)
            name_b, identifier_b = _reported_gene(gene_b, second, flanks)
            if second_is_donor:
                strand_labels = strand_labels[::-1]
            report_sites = sites_for_orientation
            if (isoform_sites := row.get("isoform_splice_flags")) is not None:
                report_sites = tuple("splice-site" if spliced else "exonic" if site == "splice-site" else site
                                     for site, spliced in zip(sites, isoform_sites, strict=True))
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
                      published_type, _reported_filters(row), *reported_genomic)
            if reason != ".":
                failed.writerow((*fields, *_NO_TRANSCRIPT, ".", *strand_labels, *_NO_OPTIONAL_ANNOTATIONS))
                continue
            read_identifiers = _published_read_identifiers(row, contig_order, published_type == "duplication/ITD")
            published_rows.append((fusion_id, fields, read_identifiers, strand_labels))
            if sum(split):
                evidence = row["evidence"]
                protein_targets.append(FusionProteinTarget(
                    fusion_id, (first, second), (by_gene[gene_a], by_gene[gene_b]), gene_a != gene_b,
                    frozenset(evidence.split_reads.keys() | evidence.discordant_mates),
                    frozenset(evidence.merged_split_names or ()) if published_type != "duplication/ITD" else frozenset(),
                ))
        transcripts = {}
        for call in fusion_protein_calls(bam, fasta, protein_targets,
                                         external_duplicate_marking=external_duplicate_marking,
                                         deduplicate="duplicates" not in disabled,
                                         excluded_splits=excluded_splits):
            transcripts[call.identifier] = (call.donor or ".", call.acceptor or ".",
                                            call.protein[2] if call.protein is not None else ".",
                                            call.transcript_sequence, call.peptide_sequence)
            if call.protein is None:
                continue
            protein, boundary, frame, stop = call.protein
            stop_label = "yes" if stop else "no"
            acceptor = call.acceptor or "."
            amino.write(f">{call.identifier}|{call.donor}--{acceptor}|{frame}|{stop_label}|"
                        f"junction_aa={boundary}\n{protein}\n")
        for identifier, fields, read_identifiers, strand_labels in published_rows:
            passed.writerow((*fields, *transcripts.get(identifier, _NO_TRANSCRIPT), read_identifiers, *strand_labels, *_NO_OPTIONAL_ANNOTATIONS))
