"""Encode variant evidence in the layout of the published GATK read CNN."""

import numpy as np


WINDOW = READS = 128
FEATURES = 15
ANNOTATIONS = ("MQ", "DP", "SOR", "FS", "QD", "MQRankSum", "ReadPosRankSum")
_CIGAR = "MIDNSHP=XB"
_VISIBLE_CIGAR = (0, 1, 2, 4)
_AMBIGUOUS = {
    "K": (0, 0, .5, .5), "M": (.5, .5, 0, 0), "R": (.5, 0, 0, .5), "Y": (0, .5, .5, 0),
    "S": (0, .5, 0, .5), "W": (.5, 0, .5, 0), "B": (0, .333, .333, .334),
    "V": (.333, .333, 0, .334), "H": (.333, .333, .334, 0), "D": (.333, 0, .333, .334),
    "X": (.25,) * 4, "N": (.25,) * 4,
}
_BASES = "ACGT*"
_MASK = (1 << 48) - 1
_MULTIPLIER = 0x5DEECE66D


def _base_tables():
    lut = np.zeros((256, 256, 5), dtype=np.float32)
    for q in range(256):
        right = 1.0 - 10.0 ** (-q / 10.0)
        wrong = (1.0 - right) / 3.0
        for code, letter in enumerate("ACGT"):
            lut[q, ord(letter), :4] = wrong
            lut[q, ord(letter), code] = right
    lut[:, ord("*"), 4] = 1
    for letter, probabilities in _AMBIGUOUS.items():
        lut[:, ord(letter), :4] = probabilities
    reference = np.zeros((256, 5), dtype=np.float32)
    for code, letter in enumerate(_BASES):
        reference[ord(letter), code] = 1
    for letter in _AMBIGUOUS:
        reference[ord(letter), :4] = .25
    return lut, reference


_READ_BASE, _REFERENCE_BASE = _base_tables()


def _read_start(read):
    return -1 if read.is_unmapped else read.reference_start - read.query_alignment_start


def _sort_base(read, variant, snv):
    query = read.query_sequence
    position = variant.pos - _read_start(read)
    if snv:
        return query[max(0, min(position - 1, len(query) - 1))]
    consumed = 0
    for operation, length in read.cigartuples or ():
        consumed += length
        if consumed > position:
            return query[max(0, min(position, len(query) - 1))] if operation == 0 else _CIGAR[operation]
    return "Y"


def _insertions(reads, start):
    insertions = {}
    for read in reads:
        difference = start - _read_start(read)
        if abs(difference) >= WINDOW:
            continue
        position = -difference
        for operation, length in read.cigartuples or ():
            if operation == 1:
                insertions[position] = max(insertions.get(position, 0), length)
            if operation in _VISIBLE_CIGAR:
                position += length
    return insertions


def _padded(values, insertions, fill, *, beginning, reference=False):
    for position in sorted(insertions, reverse=True):
        addition = fill * insertions[position]
        if position < beginning:
            values = addition + values
        elif not reference or position <= len(values):
            values = values[:position] + addition + values[position:]
        elif position < WINDOW:
            values += b"\0" * (position - len(values)) + addition
    return values


def _read_row(row, read, start, insertions):
    offset = start - _read_start(read)
    local = insertions.copy()
    position = -offset
    for operation, length in read.cigartuples or ():
        if operation == 1 and position in insertions:
            local[position] = insertions[position] - length
        elif operation == 2:
            local[position] = length
        if operation in _VISIBLE_CIGAR:
            position += length
    sequence = read.query_sequence[:WINDOW].encode("ascii")
    quality = bytes(read.query_qualities[:WINDOW])
    if offset > 0:
        sequence, quality = sequence[offset:], quality[offset:]
    elif offset < 0:
        sequence, quality = b"~" * -offset + sequence, b"\0" * -offset + quality
    bases = np.frombuffer(_padded(sequence, local, b"*", beginning=1)[:WINDOW], dtype=np.uint8)
    qualities = np.frombuffer(_padded(quality, local, b"\0", beginning=1)[:WINDOW], dtype=np.uint8)
    row[:len(bases), :5] = _READ_BASE[qualities, bases]
    nonempty = np.flatnonzero(bases != ord("~"))
    if len(nonempty) > 1:
        covered = slice(nonempty[0], nonempty[-1])
        row[covered, 10:14] = (read.is_reverse, read.mate_is_reverse, read.is_read1, read.is_read2)
        row[covered, 14] = read.mapping_quality / 60


def variant_annotations(record):
    labels = set()
    for allele in record.alts or ():
        if allele == record.ref:
            continue
        labels.add(1 if len(record.ref) != len(allele) else 0 if len(allele) == 1 else -1)
    label = next(iter(labels)) if len(labels) == 1 else -1
    features = np.asarray([record.info.get(key, 0.0) for key in ANNOTATIONS], dtype=np.float32)
    return features, label


class ReadTensorEncoder:
    """Read the pileup and keep reservoir state in VCF order for each input shard."""

    def __init__(self, alignments, reference):
        self.alignments = alignments
        self.reference = reference
        self.seed = (47_382_911 ^ _MULTIPLIER) & _MASK

    def _sample_index(self, count):
        while True:
            self.seed = (self.seed * _MULTIPLIER + 11) & _MASK
            bits = self.seed >> 17
            if count & (count - 1) == 0:
                return (count * bits) >> 31
            value = bits % count
            if bits - value + count - 1 < 1 << 31:
                return value

    def __call__(self, variant):
        start = variant.start - WINDOW // 2
        end = variant.start + WINDOW // 2 + min(max(-start, 0), len(variant.ref) - 1)
        samples = []
        seen = 0
        for read in self.alignments.fetch(variant.contig, variant.start, variant.stop):
            if not read.query_sequence or read.query_qualities is None or "N" in (read.cigarstring or ""):
                continue
            if read.has_tag("RG") and "artificial" in read.get_tag("RG").lower():
                continue
            seen += 1
            if seen <= READS:
                samples.append(read)
            else:
                index = self._sample_index(seen)
                if index < READS:
                    samples[index] = read
        insertions = _insertions(samples, start)
        snv = (len(variant.ref) == 1 and bool(variant.alts)
               and all(alt in {"A", "C", "G", "T", "N", "*"} for alt in variant.alts))
        samples.sort(key=lambda read: (_sort_base(read, variant, snv), _read_start(read)))
        tensor = np.zeros((READS, WINDOW, FEATURES), dtype=np.float32)
        ref = self.reference.fetch(variant.contig, max(0, start), end + int(start < 0)).upper().encode("ascii")
        bases = np.frombuffer(_padded(ref, insertions, b"*", beginning=0, reference=True)[:WINDOW], dtype=np.uint8)
        tensor[:, :len(bases), 5:10] = _REFERENCE_BASE[bases]
        for i, aligned in enumerate(samples):
            _read_row(tensor[i], aligned, start, insertions)
        return tensor
