"""Test whether chimeric evidence can be explained by either annotated partner."""

from collections import defaultdict
from functools import lru_cache

from .coding_sequence import COMPLEMENT

try:
    import numpy as np

    from ._fusion_seed_array import has_seeded_match, index_seed_positions
except ImportError:
    has_seeded_match = None


_SEED = 8
_ENCODING = dict(zip(b"ACGT", range(4), strict=True))
_BASE_CODES = bytes(_ENCODING.get(base, 4) for base in range(256))


def _seeds(sequence):
    for i in range(len(sequence) - _SEED + 1):
        seed = sequence[i:i + _SEED]
        if "N" not in seed:
            yield i, seed


class FusionRealigner:
    def __init__(self, fasta, by_gene, padding):
        self.fasta = fasta
        self.by_gene = by_gene
        self.padding = padding
        self.references = dict(zip(fasta.references, fasta.lengths, strict=True))
        self.targets = lru_cache(maxsize=48)(self._targets)
        if has_seeded_match is not None:
            self.seed_positions = lru_cache(maxsize=192)(self._indexed_sequence)

    @staticmethod
    def _indexed_sequence(sequence):
        encoded = np.frombuffer(sequence.encode("ascii").translate(_BASE_CODES), dtype=np.uint8)
        return encoded, index_seed_positions(encoded)

    def _targets(self, gene, chrom):
        transcripts = [tx for tx in self.by_gene.get(gene, ()) if tx.chrom == chrom]
        if not transcripts or chrom not in self.references:
            return None
        start = max(0, min(tx.bounds[0] for tx in transcripts) - self.padding)
        stop = min(self.references[chrom], max(tx.bounds[1] for tx in transcripts) + self.padding)
        reference = self.fasta.fetch(chrom, start, stop).upper()
        sequences = {reference}
        exon_paths = {tuple(sorted(tx.exons)) for tx in transcripts if len(tx.exons) > 1}
        for exons in exon_paths:
            sequences.add("".join(reference[lo - start:hi - start] for lo, hi in exons))
        return start, stop, sequences

    def matches(self, read, original_segment, gene, chrom, *, fraction=0.8):
        if not _SEED <= len(read) < 300:
            return False
        target = self.targets(gene, chrom)
        if target is None:
            return False
        start, stop, sequences = target
        if original_segment.chrom == chrom and original_segment.start < stop and original_segment.end > start:
            return False
        minimum = int(fraction * len(read) + 0.5)
        for oriented in dict.fromkeys((read, read.translate(COMPLEMENT)[::-1])):
            if "N" not in oriented and any(oriented in sequence for sequence in sequences):
                return True
            if has_seeded_match is not None and not oriented.strip("ACGTN"):
                query = np.frombuffer(oriented.encode("ascii").translate(_BASE_CODES), dtype=np.uint8)
                if any(has_seeded_match(query, *self.seed_positions(sequence), minimum) for sequence in sequences):
                    return True
                continue
            seeds = defaultdict(list)
            for i, seed in _seeds(oriented):
                seeds[seed].append(i)
            for sequence in sequences:
                offsets = set()
                for seed, read_starts in seeds.items():
                    position = sequence.find(seed)
                    while position != -1:
                        for read_start in read_starts:
                            offset = position - read_start
                            if offset in offsets:
                                continue
                            offsets.add(offset)
                            begin, end = max(0, -offset), min(len(oriented), len(sequence) - offset)
                            covered = end - begin
                            if 2 * covered - len(oriented) < minimum:
                                continue
                            mismatches = sum(a != b or a == "N" for a, b in zip(
                                oriented[begin:end], sequence[begin + offset:end + offset], strict=True
                            ))
                            if 2 * (covered - mismatches) - len(oriented) >= minimum:
                                return True
                        position = sequence.find(seed, position + 1)
        return False
