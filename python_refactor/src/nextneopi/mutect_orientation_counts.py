"""Collect tumor pileup orientation counts for the Mutect2 artifact model."""

from collections import Counter
from dataclasses import dataclass, field
from io import BytesIO
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory
from urllib.parse import quote_plus

import numpy as np

try:
    from numba import njit
except ImportError:
    njit = None

from .read_orientation import _BASES, _CONTEXTS, _MAX_DEPTH


_BASE_INDEX = np.full(256, 4)
_BASE_INDEX[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4)


@dataclass
class OrientationCounts:
    sample: str
    reference: Counter = field(default_factory=Counter)
    singleton: Counter = field(default_factory=Counter)
    alternate: Counter = field(default_factory=Counter)

    def add_window(self, pileup, reference: str):
        bases = pileup.bases
        depths = bases.sum(axis=(0, 1))
        cumul = np.cumsum(pileup.mapping, axis=0)
        total = cumul[-1]
        left = np.argmax(cumul > (total - 1) // 2, axis=0)
        right = np.argmax(cumul > total // 2, axis=0)
        clean = (depths > 0) & (pileup.indels <= depths // 100) & (left + right >= 100)
        context_bases = _BASE_INDEX[np.frombuffer(reference.encode("ascii"), dtype=np.uint8)]
        positions = np.flatnonzero(clean[:max(0, len(context_bases) - 2)])
        flanks = context_bases[positions], context_bases[positions + 1], context_bases[positions + 2]
        valid = (flanks[0] < 4) & (flanks[1] < 4) & (flanks[2] < 4)
        positions = positions[valid]
        first, middle, last = (flank[valid] for flank in flanks)
        reference_only = depths[positions] == bases[middle, :, positions].sum(axis=1)
        codes = (first * 16 + middle * 4 + last)[reference_only]
        reference_depths = np.minimum(depths[positions[reference_only]], _MAX_DEPTH)
        width = _MAX_DEPTH + 1
        histogram = np.bincount(codes * width + reference_depths)
        for entry in np.flatnonzero(histogram):
            context, depth = divmod(int(entry), width)
            self.reference[_CONTEXTS[context], depth] += int(histogram[entry])
        for index in positions[~reference_only]:
            context = reference[index:index + 3]
            ref = _BASES.index(context[1])
            counts = bases[:, :, index].sum(axis=1)
            counts[ref] = -1
            alt = int(counts.argmax())
            alt_count = int(counts[alt])
            depth = min(int(depths[index]), _MAX_DEPTH)
            if not alt_count:
                self.reference[context, depth] += 1
            else:
                f1r2 = int(bases[alt, 0, index])
                if alt_count == 1:
                    self.singleton[f"{context}_{_BASES[alt]}_{'F1R2' if f1r2 else 'F2R1'}", depth] += 1
                else:
                    ref_f1r2, ref_f2r1 = bases[ref, :, index]
                    self.alternate[context, int(ref_f1r2 + ref_f2r1), alt_count,
                                   int(ref_f1r2), f1r2, _BASES[alt]] += 1

    def write(self, output: Path):
        alt_labels = tuple(f"{context}_{alt}_{orientation}" for context in _CONTEXTS
                           for alt in _BASES if alt != context[1] for orientation in ("F1R2", "F2R1"))

        def histogram(labels, counts):
            yield f"# {self.sample}\n## HISTOGRAM\tjava.lang.Integer\n"
            yield "depth\t" + "\t".join(labels) + "\n"
            for depth in range(1, _MAX_DEPTH + 1):
                yield str(depth) + "\t" + "\t".join(str(counts[label, depth]) for label in labels) + "\n"

        def alt_table():
            yield f"#<METADATA>SAMPLE={self.sample}\ncontext\tref_count\talt_count\tref_f1r2\talt_f1r2\talt\n"
            for row, occurrences in sorted(self.alternate.items()):
                yield ("\t".join(map(str, row)) + "\n") * occurrences

        with TemporaryDirectory(prefix=".orientation-", dir=output.parent) as temporary:
            staged = Path(temporary) / output.name
            with tarfile.open(staged, "w:gz", compresslevel=3) as archive:
                for name, rows in (("ref_histogram", histogram(_CONTEXTS, self.reference)),
                                   ("alt_histogram", histogram(alt_labels, self.singleton)), ("alt_table", alt_table())):
                    data = "".join(rows).encode()
                    member = tarfile.TarInfo(quote_plus(self.sample, safe="") + "." + name)
                    member.size = len(data)
                    archive.addfile(member, BytesIO(data))
            staged.replace(output)


def _add_bases(bases, mapping, offset, sequence, qualities, mapq, direction):
    for index in range(len(qualities)):
        if qualities[index] > 20:
            position = offset + index
            mapping[mapq, position] += 1
            base = _BASE_INDEX[sequence[index]]
            if base < 4:
                bases[base, direction, position] += 1


if njit is not None:
    _add_bases = njit(cache=True, nogil=True)(_add_bases)


def next_reference_operator(cigar, index):
    return next((op for op, _ in cigar[index:] if op in (0, 2, 7, 8)), -1)


def orientation_index(read):
    """Return the GATK F1R2/F2R1 index, including reads without a mate."""
    return int((read.is_paired and read.is_read1) == read.is_reverse)


class WindowPileup:
    def __init__(self, start: int, stop: int):
        self.start = start
        self.stop = stop
        width = stop - start
        self.bases = np.zeros((4, 2, width), dtype=np.int32)
        self.indels = np.zeros(width, dtype=np.int32)
        self.mapping = np.zeros((61, width), dtype=np.int32)

    def add_match(self, start, sequence, qualities, read, preceding_op, following_op):
        mapq = min(read.mapping_quality, self.mapping.shape[0] - 1)
        direction = orientation_index(read)
        if njit is None:
            indices = np.flatnonzero(qualities > 20)
            positions = start - self.start + indices
            self.mapping[mapq, positions] += 1
            base = _BASE_INDEX[sequence[indices]]
            valid = base < 4
            self.bases[base[valid], direction, positions[valid]] += 1
        else:
            _add_bases(self.bases, self.mapping, start - self.start, sequence, qualities, mapq, direction)
        after_insertion = preceding_op == 1 and qualities[0] > 20
        if after_insertion:
            self.indels[start - self.start] += 1
        if following_op == 2 and qualities[-1] > 20 and (not after_insertion or len(qualities) > 1):
            self.indels[start - self.start + len(qualities) - 1] += 1

    def remove_capped_bases(self, read, cutoffs):
        """Remove previously counted bases whose overlap quality fell to 20."""
        sequence = np.frombuffer(read.query_sequence.upper().encode(), dtype=np.uint8)
        qualities = np.frombuffer(read.query_qualities, dtype=np.uint8)
        mapq = min(read.mapping_quality, self.mapping.shape[0] - 1)
        direction = orientation_index(read)
        cigar = read.cigartuples
        reference, query = read.reference_start, 0
        for i, (op, size) in enumerate(cigar):
            if op in (0, 7, 8):
                left, right = max(self.start, reference), min(self.stop, reference + size)
                if left < right:
                    offset = query + left - reference
                    selected = slice(offset, offset + right - left)
                    positions = np.arange(left, right)
                    capped = (qualities[selected] > 20) & (positions >= cutoffs[selected])
                    drop = positions[capped] - self.start
                    self.mapping[mapq, drop] -= 1
                    base = _BASE_INDEX[sequence[selected][capped]]
                    valid = base < 4
                    self.bases[base[valid], direction, drop[valid]] -= 1
                    after_insertion = left == reference and i and cigar[i - 1][0] == 1 and capped[0]
                    if after_insertion:
                        self.indels[left - self.start] -= 1
                    if (right == reference + size and capped[-1] and (not after_insertion or right - left > 1)
                            and next_reference_operator(cigar, i + 1) == 2):
                        self.indels[right - 1 - self.start] -= 1
            if op in (0, 2, 7, 8):
                reference += size
            if op in (0, 1, 4, 7, 8):
                query += size
