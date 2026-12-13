"""Collect Picard-style alignment summary metrics at the ALL_READS level."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass, field
from functools import partial
from math import isfinite, nan, sqrt
from multiprocessing import get_context
from pathlib import Path
from tempfile import NamedTemporaryFile


CATEGORIES = ("FIRST_OF_PAIR", "SECOND_OF_PAIR", "PAIR", "UNPAIRED")
METRIC_COLUMNS = (
    "CATEGORY", "TOTAL_READS", "PF_READS", "PCT_PF_READS", "PF_NOISE_READS", "PF_READS_ALIGNED",
    "PCT_PF_READS_ALIGNED", "PF_ALIGNED_BASES", "PF_HQ_ALIGNED_READS", "PF_HQ_ALIGNED_BASES",
    "PF_HQ_ALIGNED_Q20_BASES", "PF_HQ_MEDIAN_MISMATCHES", "PF_MISMATCH_RATE", "PF_HQ_ERROR_RATE",
    "PF_INDEL_RATE", "MEAN_READ_LENGTH", "SD_READ_LENGTH", "MEDIAN_READ_LENGTH", "MAD_READ_LENGTH",
    "MIN_READ_LENGTH", "MAX_READ_LENGTH", "MEAN_ALIGNED_READ_LENGTH", "READS_ALIGNED_IN_PAIRS",
    "PCT_READS_ALIGNED_IN_PAIRS", "PF_READS_IMPROPER_PAIRS", "PCT_PF_READS_IMPROPER_PAIRS",
    "BAD_CYCLES", "STRAND_BALANCE", "PCT_CHIMERAS", "PCT_ADAPTER", "PCT_SOFTCLIP", "PCT_HARDCLIP",
    "AVG_POS_3PRIME_SOFTCLIP_LENGTH", "SAMPLE", "LIBRARY", "READ_GROUP",
)
MATCH_OPS = (0, 7, 8)
NO_CALL = b"N"
REVERSE_BASE = bytes.maketrans(b"ACGTRYKMSWBDHVN", b"TGCAYRMKSWVHDBN")
BASE_CODE = bytes(c if c in b"ACGTRYKMSWBDHVN" else ord("N") if c == ord(".") else 0 for c in range(256))
HQ = bytes(int(20 <= q <= 127) for q in range(256))
PARALLEL_READ_MIN = 500_000
ADAPTERS = (
    b"AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    b"AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    b"AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
)
ADAPTER_SEEDS = {
    adapter[start:start + 16]
    for sequence in ADAPTERS for adapter in (sequence, sequence.translate(REVERSE_BASE)[::-1])
    for start in range(len(adapter) - 15) if adapter[start:start + 16].count(b"N") <= 1
}
ADAPTER_MASKS = [
    {seed[:offset] + seed[offset + 1:] for seed in ADAPTER_SEEDS}
    for offset in range(16)
]


def _ratio(x, y):
    return x / y if y else 0.0


def _weighted_sum(histogram):
    return sum(value * count for value, count in histogram.items())


def _median(histogram):
    total = sum(histogram.values())
    if not total:
        return 0.0
    lower, upper = (total + 1) // 2, total // 2 + 1
    first = None
    running = 0
    for value, count in sorted(histogram.items()):
        running += count
        if first is None and running >= lower:
            first = value
        if running >= upper:
            return (first + value) / 2


def _adapter(read, sequence):
    if len(sequence) < 16 or (not read.is_unmapped and read.mapping_quality):
        return False
    prefix = sequence[-16:].translate(REVERSE_BASE)[::-1] if read.is_reverse and not read.is_unmapped else sequence[:16]
    return any(prefix[:i] + prefix[i + 1:] in mask for i, mask in enumerate(ADAPTER_MASKS))


def _chimera(read, maximum_insert_size):
    if (read.has_tag("SA") or read.reference_id != read.next_reference_id
            or abs(read.template_length) > maximum_insert_size or read.is_reverse == read.mate_is_reverse):
        return True
    if read.is_reverse:
        return read.next_reference_start + 1 >= read.reference_end
    return read.template_length <= 0


@dataclass
class Counts:
    total: int = 0
    passing: int = 0
    mapped: int = 0
    noise: int = 0
    mapped_bases: int = 0
    hq_mapped: int = 0
    hq_bases: int = 0
    hq_q20: int = 0
    hq_mismatches: Counter = field(default_factory=Counter)
    mismatches: int = 0
    indels: int = 0
    length: Counter = field(default_factory=Counter)
    aligned_length: Counter = field(default_factory=Counter)
    paired: int = 0
    improper: int = 0
    bad_cycles: Counter = field(default_factory=Counter)
    positive: int = 0
    chimeras: int = 0
    eligible_chimeras: int = 0
    adapters: int = 0
    softclip: int = 0
    hardclip: int = 0
    clipped_end: int = 0
    reads_clipped_end: int = 0

    def merge(self, other: "Counts") -> None:
        for key in self.__dataclass_fields__:
            setattr(self, key, getattr(self, key) + getattr(other, key))

    def metrics(self, category, *, alignment_information):
        if self.total and not self.passing:
            raise ValueError(f"No reads passed vendor quality filters in {category}")
        observations = self.passing
        bases = _weighted_sum(self.length)
        length_mean = _ratio(bases, observations)
        median = _median(self.length)
        deviations = Counter()
        for length, count in self.length.items():
            deviations[abs(length - median)] += count
        sd = sqrt(sum(count * (length - length_mean) ** 2 for length, count in self.length.items()) / (observations - 1)) if observations > 1 else nan if observations else 0.0
        row = {
            "CATEGORY": category,
            "TOTAL_READS": self.total, "PF_READS": observations, "PCT_PF_READS": _ratio(observations, self.total),
            "PF_NOISE_READS": self.noise, "PCT_ADAPTER": _ratio(self.adapters, observations),
            "MEAN_READ_LENGTH": length_mean, "SD_READ_LENGTH": sd, "MEDIAN_READ_LENGTH": median,
            "MAD_READ_LENGTH": _median(deviations), "MIN_READ_LENGTH": min(self.length, default=0),
            "MAX_READ_LENGTH": max(self.length, default=0),
            "BAD_CYCLES": sum(count * 5 >= self.total * 4 for count in self.bad_cycles.values()) if observations else 0,
        }
        if observations and alignment_information:
            row.update(
                PF_READS_ALIGNED=self.mapped, PCT_PF_READS_ALIGNED=_ratio(self.mapped, observations),
                PF_ALIGNED_BASES=self.mapped_bases, PF_HQ_ALIGNED_READS=self.hq_mapped,
                PF_HQ_ALIGNED_BASES=self.hq_bases, PF_HQ_ALIGNED_Q20_BASES=self.hq_q20,
                PF_HQ_MEDIAN_MISMATCHES=_median(self.hq_mismatches),
                PF_MISMATCH_RATE=_ratio(self.mismatches, self.mapped_bases),
                PF_HQ_ERROR_RATE=_ratio(_weighted_sum(self.hq_mismatches), self.hq_bases),
                PF_INDEL_RATE=_ratio(self.indels, self.mapped_bases),
                MEAN_ALIGNED_READ_LENGTH=_ratio(_weighted_sum(self.aligned_length), observations),
                READS_ALIGNED_IN_PAIRS=self.paired, PCT_READS_ALIGNED_IN_PAIRS=_ratio(self.paired, self.mapped),
                PF_READS_IMPROPER_PAIRS=self.improper, PCT_PF_READS_IMPROPER_PAIRS=_ratio(self.improper, self.mapped),
                STRAND_BALANCE=_ratio(self.positive, self.mapped), PCT_CHIMERAS=_ratio(self.chimeras, self.eligible_chimeras),
                PCT_SOFTCLIP=_ratio(self.softclip, bases), PCT_HARDCLIP=_ratio(self.hardclip, bases),
                AVG_POS_3PRIME_SOFTCLIP_LENGTH=_ratio(self.clipped_end, self.reads_clipped_end),
            )
        return row


def _record_read(read, cigar, sequence, counts, maximum_insert_size, alignment_information):
    if read.is_supplementary:
        return
    counts.total += 1
    if read.is_qcfail:
        return
    counts.passing += 1
    counts.noise += int(read.has_tag("XN") and read.get_tag("XN") == 1)
    counts.length[len(sequence)] += 1
    counts.aligned_length[sum(length for op, length in cigar if op in (*MATCH_OPS, 1))] += 1
    counts.adapters += int(_adapter(read, sequence))
    counts.hardclip += sum(length for op, length in cigar if op == 5)
    if read.is_unmapped:
        return
    counts.softclip += sum(length for op, length in cigar if op == 4)
    oriented = reversed(cigar) if read.is_reverse else iter(cigar)
    aligned = False
    clip = 0
    for op, length in oriented:
        if op not in (4, 5):
            aligned = True
        elif aligned and op == 4:
            clip += length
    if clip:
        counts.clipped_end += clip
        counts.reads_clipped_end += 1
    if not alignment_information:
        return
    counts.mapped += 1
    counts.improper += int(read.is_paired and not read.is_proper_pair)
    counts.positive += int(not read.is_reverse)
    if read.is_paired and not read.mate_is_unmapped:
        counts.paired += 1
        if not read.has_tag("MQ") or min(read.get_tag("MQ"), read.mapping_quality) >= 20:
            counts.eligible_chimeras += 1
            counts.chimeras += int(_chimera(read, maximum_insert_size))
    elif read.mapping_quality >= 20:
        counts.eligible_chimeras += 1
        counts.chimeras += int(read.has_tag("SA"))


def _record_bases(read, cigar, sequence, reference, counts, alignment_information):
    read_length = len(sequence)
    if read.is_unmapped or read.is_qcfail or not alignment_information:
        for pos, symbol in enumerate(sequence):
            if symbol == ord("N"):
                cycle = read_length - pos if read.is_reverse else pos + 1
                counts.bad_cycles[cycle] += 1
        return
    hq = read.mapping_quality >= 20
    counts.hq_mapped += int(hq and not read.is_supplementary)
    qualities = bytes(read.query_qualities or ()) if hq else b""
    query, start = 0, read.reference_start
    mismatches = aligned = passing = 0
    for op, span in cigar:
        if op in MATCH_OPS:
            length = min(span, len(reference) - start) if reference is not None else span
            if length <= 0:
                query += span
                start += span
                continue
            block = sequence[query:query + length]
            target = reference[start:start + length] if reference is not None else block
            if len(block) != length:
                raise ValueError(f"Invalid alignment block for {read.query_name}")
            aligned += length
            if hq:
                passing += qualities[query:query + length].translate(HQ).count(b"\x01")
            if block != target or NO_CALL in block:
                for i, (base, expected) in enumerate(zip(block, target, strict=True)):
                    is_mismatch = base != expected
                    mismatches += is_mismatch
                    if is_mismatch or base == ord("N"):
                        # Picard restarts the bad-cycle offset at each alignment block.
                        cycle = read_length - i if read.is_reverse else i + 1
                        counts.bad_cycles[cycle] += 1
            start += span
            query += span
        elif op in (1, 4):
            query += span
            counts.indels += int(op == 1)
        elif op in (2, 3):
            start += span
            counts.indels += int(op == 2)
    counts.mapped_bases += aligned
    counts.mismatches += mismatches
    if hq:
        counts.hq_bases += aligned
        counts.hq_q20 += passing
    counts.hq_mismatches[mismatches if hq else 0] += 1


def indexed_contig_groups(bam: Path, threads: int) -> tuple[tuple[str, ...], ...]:
    if threads < 2 or bam.suffix != ".bam":
        return ()
    from pysam import AlignmentFile

    with AlignmentFile(str(bam), "rb", check_sq=False) as source:
        if not source.has_index():
            return ()
        counts = source.get_index_statistics()
        heavy = [(item.contig,) for item in counts if item.mapped >= PARALLEL_READ_MIN]
        if len(heavy) < 2:
            return ()
        remaining = tuple(item.contig for item in counts if item.mapped < PARALLEL_READ_MIN)
    return (*heavy, (*remaining, "*"))


def _count_alignment(contigs, *, bam: Path, fasta: Path | None, threads, maximum_insert_size, alignment_information):
    from pysam import AlignmentFile, FastaFile

    unpaired, first, second = Counts(), Counts(), Counts()
    with ExitStack() as resources:
        source = resources.enter_context(AlignmentFile(str(bam), "r" if bam.suffix == ".sam" else "rb",
                                                        threads=threads, check_sq=False))
        reference = resources.enter_context(FastaFile(str(fasta))) if fasta else None
        ref_id, bases = -1, None
        records = (read for contig in contigs for read in source.fetch(contig)) if contigs else source.fetch(until_eof=True)
        for read in records:
            if read.is_secondary:
                continue
            if alignment_information and reference is not None and not read.is_unmapped and ref_id != read.reference_id:
                ref_id = read.reference_id
                bases = reference.fetch(read.reference_name).upper().encode("ascii").translate(BASE_CODE)
            sequence = (read.query_sequence or "").upper().encode("ascii").translate(BASE_CODE)
            cigar = read.cigartuples or ()
            counts = (first if read.is_read1 else second) if read.is_paired else unpaired
            _record_read(read, cigar, sequence, counts, maximum_insert_size, alignment_information)
            _record_bases(read, cigar, sequence, bases, counts, alignment_information)
    return unpaired, first, second


def summarize_alignment(bam: Path, fasta: Path | None, *, threads=1, maximum_insert_size=100000,
                        alignment_information=True):
    chunks = indexed_contig_groups(bam, threads)
    count = partial(_count_alignment, bam=bam, fasta=fasta, maximum_insert_size=maximum_insert_size,
                    alignment_information=alignment_information)
    if chunks:
        merged = (Counts(), Counts(), Counts())
        with ProcessPoolExecutor(max_workers=min(threads, len(chunks)), mp_context=get_context("spawn")) as pool:
            for part in pool.map(partial(count, threads=1), chunks):
                for result, counts in zip(merged, part, strict=True):
                    result.merge(counts)
        unpaired, first, second = merged
    else:
        unpaired, first, second = count(None, threads=threads)
    paired = Counts()
    paired.merge(first)
    paired.merge(second)
    rows = {
        name: obj.metrics(name, alignment_information=alignment_information)
        for name, obj in zip(CATEGORIES, (first, second, paired, unpaired), strict=True)
    }
    rows["PAIR"]["BAD_CYCLES"] = rows["FIRST_OF_PAIR"]["BAD_CYCLES"] + rows["SECOND_OF_PAIR"]["BAD_CYCLES"]
    selected = [rows[name] for name in CATEGORIES[:3]] if first.total else []
    if unpaired.total or not first.total:
        selected.append(rows["UNPAIRED"])
    histograms = {
        "PAIRED_TOTAL_LENGTH_COUNT": paired.length, "PAIRED_ALIGNED_LENGTH_COUNT": paired.aligned_length,
        "UNPAIRED_TOTAL_LENGTH_COUNT": unpaired.length, "UNPAIRED_ALIGNED_LENGTH_COUNT": unpaired.aligned_length,
    }
    return selected, {name: bins for name, bins in histograms.items() if bins}


def format_picard_decimal(value: float) -> str:
    if not isfinite(value):
        return "?"
    text = f"{value:.6f}"
    if (abs(value) * 1_000_000) % 1 == 0.5:
        numerator, denominator = abs(value).as_integer_ratio()
        units, remainder = divmod(numerator * 1_000_000, denominator)
        if remainder * 2 == denominator:
            whole, fraction = divmod(units, 1_000_000)
            sign = "-" if value < 0 else ""
            text = f"{sign}{whole}.{fraction:06d}"
    return text.rstrip("0").rstrip(".")


def _cell(value):
    if isinstance(value, float):
        return format_picard_decimal(value)
    return str(value)


def write_alignment_summary(bam: Path, fasta: Path, output: Path, *, threads=1) -> None:
    rows, histograms = summarize_alignment(bam, fasta, threads=threads)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=output.parent, delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(f"## htsjdk.samtools.metrics.StringHeader\n# CollectAlignmentSummaryMetrics INPUT={bam} REFERENCE_SEQUENCE={fasta}\n\n")
            stream.write("## METRICS CLASS\tpicard.analysis.AlignmentSummaryMetrics\n")
            stream.write("\t".join(METRIC_COLUMNS) + "\n")
            for row in rows:
                stream.write("\t".join(_cell(row.get(col, "" if col in METRIC_COLUMNS[-3:] else 0)) for col in METRIC_COLUMNS) + "\n")
            if histograms:
                stream.write("\n## HISTOGRAM\tjava.lang.Integer\n")
                stream.write("\t".join(("READ_LENGTH", *histograms)) + "\n")
                for length in sorted({length for bins in histograms.values() for length in bins}):
                    stream.write("\t".join(map(str, (length, *(bins[length] for bins in histograms.values())))) + "\n")
            stream.write("\n")
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
