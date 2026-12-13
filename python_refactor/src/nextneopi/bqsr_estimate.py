"""Estimate the default GATK 4.6.1 substitution-quality report from aligned DNA."""

from bisect import bisect_right
from collections import defaultdict
from collections.abc import Iterable, Iterator
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from .bqsr import empirical_quality, overlapping_reads
from .bqsr_gather import CalibrationCount, write_report


_WINDOW = 1 << 16
_BASES = b"ACGT"
_COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
_CONTEXTS = {bytes((left, right)): bytes((left, right)).decode() for left in _BASES for right in _BASES}
_ARGUMENTS = [
    ("binary_tag_name", "null"),
    ("covariate", "ReadGroupCovariate,QualityScoreCovariate,ContextCovariate,CycleCovariate"),
    ("default_platform", "null"),
    ("deletions_default_quality", "45"),
    ("force_platform", "null"),
    ("indels_context_size", "3"),
    ("insertions_default_quality", "45"),
    ("low_quality_tail", "2"),
    ("maximum_cycle_value", "500"),
    ("mismatches_context_size", "2"),
    ("mismatches_default_quality", "-1"),
    ("no_standard_covs", "false"),
    ("quantizing_levels", "16"),
    ("recalibration_report", "null"),
    ("run_without_dbsnp", "false"),
    ("solid_nocall_strategy", "THROW_EXCEPTION"),
    ("solid_recal_mode", "SET_Q_ZERO"),
]

AlignmentBlock = tuple[int, int, int, bool]
CovariateCounts = dict[tuple[int, str, int | str], list[int]]


def stage_known_sites(paths: tuple[Path, ...], directory: Path) -> tuple[Path, ...]:
    """Index plain known-site VCFs once for all samples and interval shards."""
    prepared = []
    for index, path in enumerate(paths):
        if path.suffix == ".gz":
            prepared.append(path)
            continue
        directory.mkdir(parents=True, exist_ok=True)
        target = directory / f"{index:02d}-{path.name}.gz"
        with TemporaryDirectory(prefix=".sites-", dir=directory) as temporary:
            staged = Path(temporary) / target.name
            pysam.tabix_compress(str(path), str(staged))
            pysam.tabix_index(str(staged), preset="vcf")
            Path(str(staged) + ".tbi").replace(Path(str(target) + ".tbi"))
            staged.replace(target)
        prepared.append(target)
    return tuple(prepared)


def merge_spans(spans: Iterable[tuple[int, int]]) -> tuple[list[int], list[int]]:
    starts, ends = [], []
    for start, end in sorted(spans):
        if ends and start < ends[-1]:
            ends[-1] = max(ends[-1], end)
        else:
            starts.append(start)
            ends.append(end)
    return starts, ends


class KnownSites:
    """Index plain VCFs in memory and cache windows of indexed compressed resources."""

    def __init__(self, paths: list[Path], stack: ExitStack):
        self.indexed = []
        by_contig = defaultdict(list)
        for path in paths:
            if path.suffix in (".gz", ".bgz", ".bgzf"):
                self.indexed.append(stack.enter_context(pysam.TabixFile(str(path))))
            else:
                with path.open() as source:
                    for line in source:
                        if not line.startswith("#") and line.strip():
                            contig, start, end = self.record_span(line)
                            by_contig[contig].append((start, end))
        self.unindexed = {name: merge_spans(spans) for name, spans in by_contig.items()}
        self.window = "", 0, 0
        self.starts, self.ends = [], []

    def overlaps(self, contig: str, start: int, end: int) -> Iterator[tuple[int, int]]:
        if self.indexed:
            name, left, right = self.window
            if name != contig or start < left or end > right:
                left = start // _WINDOW * _WINDOW
                right = max(end, left + _WINDOW + 1_024)
                records = (self.record_span(line) for source in self.indexed if contig in source.contigs
                           for line in source.fetch(contig, left, right))
                self.starts, self.ends = merge_spans(
                    (first, last) for _, first, last in records
                )
                self.window = contig, left, right
            yield from self._overlaps(self.starts, self.ends, start, end)
        if contig in self.unindexed:
            starts, ends = self.unindexed[contig]
            yield from self._overlaps(starts, ends, start, end)

    @staticmethod
    def record_span(line: str) -> tuple[str, int, int]:
        contig, position, _, reference, _, _, _, info, *_ = line.rstrip("\n").split("\t", 8)
        start = int(position) - 1
        end = next((int(field[4:]) for field in info.split(";") if field.startswith("END=")
                    and field[4:] != "."), start + len(reference))
        return contig, start, end

    @staticmethod
    def _overlaps(starts: list[int], ends: list[int], start: int, end: int) -> Iterator[tuple[int, int]]:
        for index in range(bisect_right(ends, start), len(starts)):
            if starts[index] >= end:
                break
            yield starts[index], ends[index]


class ReferenceBases:
    def __init__(self, source: pysam.FastaFile):
        self.source = source
        self.contig = None
        self.start = 0
        self.bases = b""

    def fetch(self, contig: str, start: int, end: int) -> bytes:
        if self.contig != contig or start < self.start or end > self.start + len(self.bases):
            self.contig = contig
            self.start = start // _WINDOW * _WINDOW
            self.bases = self.source.fetch(contig, self.start, max(end, self.start + _WINDOW + 1_024)).upper().encode()
        if end > self.start + len(self.bases):
            raise ValueError(f"Read alignment extends beyond reference contig {contig}:{end}")
        return self.bases[start - self.start:end - self.start]


def alignment_blocks(read: pysam.AlignedSegment, cigar: list[tuple[int, int]]) -> list[AlignmentBlock]:
    """Map aligned sequence and deletions to half-open reference spans."""
    reference, offset = read.reference_start, 0
    blocks = []
    matching = [index for index, (op, size) in enumerate(cigar) if size and op in (0, 7, 8)]
    first_match, last_match = (matching[0], matching[-1]) if matching else (-1, -1)
    pending_insertion = 0
    for index, (operator, size) in enumerate(cigar):
        if not size:
            continue
        if operator in (0, 7, 8):
            offset += pending_insertion
            pending_insertion = 0
            blocks.append((reference, reference + size, offset, False))
            offset += size
            reference += size
        elif operator == 2 and first_match < index < last_match:
            # GATK places a deletion before any adjacent insertion.
            if blocks and blocks[-1][3]:
                previous_start, _, _, _ = blocks.pop()
            else:
                previous_start = reference
            blocks.append((previous_start, reference + size, offset, True))
            reference += size
        elif operator == 1:
            pending_insertion += size
        elif operator == 4:
            offset += size
        elif operator not in (2, 5, 6):
            raise ValueError(f"{read.query_name}: unsupported CIGAR operator {operator}")
    return blocks


def adaptor_boundary(read: pysam.AlignedSegment, end: int) -> int | None:
    if (not read.template_length or not read.is_paired or read.mate_is_unmapped
            or read.mate_is_reverse == read.is_reverse):
        return None
    if read.is_reverse:
        boundary = read.next_reference_start - 1
        if end <= read.next_reference_start + 1:
            return None
    else:
        boundary = read.reference_start + abs(read.template_length)
        if read.reference_start > read.next_reference_start + read.template_length:
            return None
    return boundary if read.reference_start <= boundary < end else None


def query_offset(blocks: list[AlignmentBlock], position: int) -> tuple[int, bool]:
    for start, end, offset, deletion in blocks:
        if start <= position < end:
            return (offset if deletion else offset + position - start), deletion
    raise ValueError(f"Reference position {position + 1} not represented by the read")


def clip_alignment(read: pysam.AlignedSegment, blocks: list[AlignmentBlock]) -> tuple[int, int, list[AlignmentBlock]]:
    left, right = read.query_alignment_start, read.query_alignment_end
    if blocks:
        boundary = adaptor_boundary(read, blocks[-1][1])
        if boundary is not None:
            offset, deletion = query_offset(blocks, boundary)
            if read.is_reverse:
                left = max(left, offset + (not deletion))
            else:
                right = min(right, offset)
    aligned = []
    for start, end, offset, deletion in blocks:
        if deletion:
            if left < offset < right and aligned:
                aligned.append((start, end, offset - left, True))
        else:
            first = max(left, offset)
            last = min(right, offset + end - start)
            if first < last:
                aligned.append((start + first - offset, start + last - offset, first - left, False))
    while aligned and aligned[-1][3]:
        aligned.pop()
    return left, right, aligned


def observe(read: pysam.AlignedSegment, reference: ReferenceBases, known: KnownSites, counts: CovariateCounts) -> None:
    cigar = read.cigartuples or []
    qualities = read.query_qualities
    if (read.flag & 0x704 or read.mapping_quality in (0, 255) or read.reference_start < 0
            or not qualities or any(op == 3 for op, _ in cigar)
            or read.infer_query_length() != len(qualities)):
        return
    blocks = alignment_blocks(read, cigar)
    left, right, blocks = clip_alignment(read, blocks)
    if left >= right or not blocks:
        return

    sequence = read.query_sequence[left:right].upper().encode()
    qualities = qualities[left:right]
    length = len(sequence)
    if length > 500:
        raise ValueError(f"{read.query_name}: exceeds calibration cycle limit 500")
    contig = read.reference_name
    start, end = blocks[0][0], blocks[-1][1]
    bases = reference.fetch(contig, start, end)
    errors = bytearray(length)
    for first, last, offset, deletion in blocks:
        if not deletion:
            errors[offset:offset + last - first] = bytearray(
                a != b for a, b in zip(sequence[offset:offset + last - first], bases[first - start:last - start])
            )

    masked = bytearray(length)
    for first, last in known.overlaps(contig, start, end):
        if first < start:
            lo = 0
        else:
            lo, deletion = query_offset(blocks, first)
            lo = max(0, lo - deletion)
        hi = length if last > end else query_offset(blocks, last - 1)[0] + 1
        masked[lo:hi] = b"\x01" * (hi - lo)

    if read.is_reverse:
        sequence = sequence.translate(_COMPLEMENT)[::-1]
        qualities.reverse()
        errors.reverse()
        masked.reverse()
    sign = -1 if read.is_paired and read.is_read2 else 1
    tail = 0
    while tail < length and qualities[tail] <= 2:
        tail += 1
    for index, (base, quality, error, skip) in enumerate(zip(sequence, qualities, errors, masked)):
        if not skip and quality >= 6 and base in _BASES:
            count = counts[quality, "Cycle", sign * (index + 1)]
            count[0] += 1
            count[1] += error
            if index > tail:
                context = _CONTEXTS.get(sequence[index - 1:index + 1])
                if context is not None:
                    count = counts[quality, "Context", context]
                    count[0] += 1
                    count[1] += error


def summarize(groups: dict[str, CovariateCounts]) -> tuple[list[int], dict[str, list[tuple]]]:
    histogram = [0] * 94
    rows = {"RecalTable0": [], "RecalTable1": [], "RecalTable2": []}
    for group, counts in sorted(groups.items()):
        by_quality = defaultdict(lambda: [0, 0])
        covariates = []
        for (score, name, value), (observations, errors) in counts.items():
            if name == "Cycle":
                count = by_quality[score]
                count[0] += observations
                count[1] += errors
            # GATK orders formatted covariate values as strings, including signed cycles.
            covariates.append((score, str(value), name, "M", empirical_quality(observations, errors, score),
                               observations, errors))
        total = None
        for score, (observations, errors) in sorted(by_quality.items()):
            quality = empirical_quality(observations, errors, score)
            histogram[quality] += observations
            rows["RecalTable1"].append((group, score, "M", quality, observations, errors))
            count = CalibrationCount(observations, errors * 100_000, score)
            if total is None:
                total = count
            else:
                total.combine(count)
        if total is not None:
            quality = empirical_quality(total.observations, total.errors, total.prior)
            rows["RecalTable0"].append((group, "M", quality, total.prior, total.observations, total.errors))
        rows["RecalTable2"].extend((group, *row) for row in sorted(covariates))
    return histogram, rows


def estimate_bqsr(
    input_bam: Path, fasta: Path, known_sites: list[Path], output: Path, intervals: Path | None = None,
) -> None:
    """Count substitutions by read group, reported score, sequencing cycle and sequence context."""
    if not known_sites:
        raise ValueError("Provide at least one known-site VCF")
    with ExitStack() as stack:
        source = stack.enter_context(pysam.AlignmentFile(input_bam, "rb"))
        reference = ReferenceBases(stack.enter_context(pysam.FastaFile(fasta)))
        known = KnownSites(known_sites, stack)
        read_groups = {group["ID"]: group for group in source.header.to_dict().get("RG", ())}
        if not read_groups:
            raise ValueError(f"{input_bam}: missing read groups")
        group_names = {name: group.get("PU", name) for name, group in read_groups.items()}
        counts = {name: defaultdict(lambda: [0, 0]) for name in group_names.values()}
        reads = source.fetch(until_eof=True) if intervals is None else overlapping_reads(source, intervals)
        for read in reads:
            if read.has_tag("RG"):
                group = group_names.get(read.get_tag("RG"))
                if group is not None:
                    observe(read, reference, known, counts[group])
    histogram, rows = summarize(counts)
    write_report(output, _ARGUMENTS, histogram, rows)
