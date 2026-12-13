"""Compute allele evidence from indexed BAM reads for the RNA and VarScan branches."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from struct import Struct
from tempfile import TemporaryDirectory
from typing import Iterable

import pysam


_BASES = "=ACGTN"
_MATCH = (0, 7, 8)
_FILTER = 4 | 256 | 512 | 1024
_FLOAT = Struct("f")
_BLOCK = 1 << 17


def _f32(value: float) -> float:
    return _FLOAT.unpack(_FLOAT.pack(value))[0]


def _base(code: str) -> str:
    return code if code in _BASES else "N"


@dataclass(frozen=True)
class _ReadMetrics:
    clipped_length: int
    left_clip: int
    mismatch_quality: int
    query_length: int
    three_prime: int
    q2: int
    reverse: bool
    mapq: int
    single_mapq: int
    mismatch_fraction: float


def _metrics(read, sequence, qualities, fetch) -> _ReadMetrics:
    left_clip = 0
    right_clip = clipped = len(sequence)
    mismatch_score = current_score = 0
    previous_mismatch = -2
    ref, query = read.reference_start, 0
    for index, (op, length) in enumerate(read.cigartuples):
        if op == 0:
            reference = fetch(ref, ref + length).upper()
            current = sequence[query:query + length]
            if reference != current:
                for offset, (expected, actual) in enumerate(zip(reference, current)):
                    if expected != "N" and actual not in (expected, "="):
                        at = query + offset
                        if at != previous_mismatch + 1:
                            mismatch_score += current_score
                            current_score = 0
                        current_score = max(current_score, qualities[at])
                        previous_mismatch = at
            ref += length
            query += length
        elif op in (2, 3):
            ref += length
        elif op == 1:
            query += length
        elif op == 4:
            query += length
            clipped -= length
            if index == 0:
                left_clip += length
            else:
                right_clip -= length
    # The original threshold treats a terminal run of Q2 bases using its
    # read-coordinate boundary, separately from the aligned clipping.
    reverse = read.is_reverse
    edge = len(sequence) - 1
    scan = range(len(sequence)) if reverse else range(edge, -1, -1)
    q2 = next((i - 1 for i in scan if qualities[i] != 2), -1)
    three_prime = max(left_clip, q2) if reverse else min(edge, right_clip, edge if q2 < 0 else q2)
    single_mapq = read.mapping_quality
    if read.is_proper_pair:
        single_mapq = read.get_tag("SM") if read.has_tag("SM") else 0
    mismatches = read.get_tag("NM") if read.has_tag("NM") else 0
    return _ReadMetrics(clipped, left_clip, mismatch_score + current_score, len(sequence),
                        three_prime, q2, reverse, read.mapping_quality, single_mapq,
                        _f32(mismatches / clipped) if clipped else 0.0)


@dataclass
class _Counts:
    count: int = 0
    mapq: int = 0
    base_quality: int = 0
    single_mapq: int = 0
    forward: int = 0
    location: float = 0.0
    mismatches: float = 0.0
    mismatch_quality: int = 0
    q2: int = 0
    q2_distance: float = 0.0
    length: int = 0
    distance: float = 0.0

    def accept(self, metrics: _ReadMetrics, index: int, quality: int) -> None:
        self.count += 1
        self.mapq += metrics.mapq
        self.base_quality += quality
        self.single_mapq += metrics.single_mapq
        self.forward += not metrics.reverse
        center = metrics.clipped_length / 2.0
        if center:
            off_center = _f32(abs(index - metrics.left_clip - center) / center)
            self.location = _f32(self.location + 1.0 - off_center)
        self.mismatches = _f32(self.mismatches + metrics.mismatch_fraction)
        self.mismatch_quality += metrics.mismatch_quality
        if metrics.q2 >= 0:
            self.q2 += 1
            self.q2_distance = _f32(self.q2_distance + _f32(abs(index - metrics.q2) / metrics.query_length))
        self.length += metrics.clipped_length
        self.distance = _f32(self.distance + _f32(abs(index - metrics.three_prime) / metrics.query_length))

    def format(self, allele: str) -> str:
        def mean(value, count):
            return f"{_f32(_f32(value) / count) if count else 0.0:.2f}"

        n = self.count
        return ":".join((allele, str(n), mean(self.mapq, n), mean(self.base_quality, n), mean(self.single_mapq, n),
                         str(self.forward), str(n - self.forward), mean(self.location, n), mean(self.mismatches, n),
                         mean(self.mismatch_quality, n), str(self.q2), mean(self.q2_distance, self.q2),
                         mean(self.length, n), mean(self.distance, n)))


def _events(read, start: int, stop: int):
    """Yield represented reference columns, with indels on the preceding base."""
    cigar = read.cigartuples or ()
    reference, query = read.reference_start, 0
    for index, (op, size) in enumerate(cigar):
        if reference >= stop:
            return
        if op in _MATCH:
            end = reference + size
            for pos in range(max(start, reference), min(end, stop)):
                indel = 0
                if pos == end - 1 and index + 1 < len(cigar):
                    next_op, count = cigar[index + 1]
                    indel = count if next_op == 1 else -count if next_op == 2 else 0
                yield pos, query + pos - reference, indel
            reference = end
            query += size
        elif op in (2, 3):
            for pos in range(max(start, reference), min(reference + size, stop)):
                yield pos, None, 0
            reference += size
        elif op in (1, 4):
            query += size


def _read_region(alignments, contig, start, stop, fetch, min_mapq, min_baseq, insertion_centric):
    columns: dict[int, dict[str, _Counts]] = {}
    deletions: dict[int, dict[str, _Counts]] = defaultdict(dict)
    depth: dict[int, int] = defaultdict(int)
    scan_start = max(0, start - 1)
    for read in alignments.fetch(contig, scan_start, stop):
        if read.is_unmapped:
            continue
        permitted = read.mapping_quality >= min_mapq and not read.flag & _FILTER
        metrics = None
        sequence = read.query_sequence or ""
        qualities = read.query_qualities
        for pos, index, indel in _events(read, scan_start, stop):
            buckets = columns.setdefault(pos, {})
            if not permitted or index is None or not sequence:
                continue
            quality = 255 if qualities is None else qualities[index]
            if quality < min_baseq:
                continue
            if metrics is None:
                metrics = _metrics(read, sequence, qualities if qualities is not None else [255] * len(sequence), fetch)
            depth[pos] += 1
            if indel > 0:
                inserted = "".join(_base(code) for code in sequence[index + 1:index + 1 + indel])
                buckets.setdefault("+" + inserted, _Counts()).accept(metrics, index, 0)
            elif indel < 0:
                key = "-" + fetch(pos + 1, pos + 1 - indel)
                deletions[pos + 1].setdefault(key, _Counts()).accept(metrics, index, 0)
            if indel <= 0 or not insertion_centric:
                buckets.setdefault(_base(sequence[index]), _Counts()).accept(metrics, index, quality)

    empty = _Counts()
    for pos in sorted(columns):
        if pos < start:
            continue
        counts = columns[pos]
        deleted = deletions.get(pos, {})
        fields = [counts.get(allele, empty).format(allele) for allele in _BASES]
        fields.extend(counts[allele].format(allele) for allele in sorted(counts) if allele.startswith("+"))
        fields.extend(deleted[allele].format(allele) for allele in sorted(deleted))
        coverage = depth[pos] + sum(stat.count for stat in deleted.values())
        yield "\t".join([contig, str(pos + 1), fetch(pos, pos + 1) or "N", str(coverage), *fields]) + "\n"


def write_readcounts(bam: Path, reference: Path, sites: Iterable[tuple[str, int, int]], output: Path, *,
                     min_mapq: int = 0, min_baseq: int = 20, insertion_centric: bool = False) -> None:
    """Write a table for inclusive, one-based regions in the supplied order."""
    with (pysam.AlignmentFile(str(bam), reference_filename=str(reference), require_index=True) as alignments,
          pysam.FastaFile(str(reference)) as fasta, TemporaryDirectory(prefix=".readcounts-", dir=output.parent) as scratch):
        @lru_cache(maxsize=12)
        def block(contig, offset):
            return fasta.fetch(contig, offset, min(offset + _BLOCK, fasta.get_reference_length(contig)))

        staged = Path(scratch) / output.name
        contigs = set(alignments.references)
        with staged.open("w") as target:
            for contig, first, last in sites:
                if contig not in contigs:
                    continue

                def fetch(start, end):
                    offset = start // _BLOCK * _BLOCK
                    if end <= offset + _BLOCK:
                        return block(contig, offset)[start - offset:end - offset]
                    return fasta.fetch(contig, start, end)

                target.writelines(_read_region(alignments, contig, first - 1, last, fetch,
                                               min_mapq, min_baseq, insertion_centric))
        staged.replace(output)
