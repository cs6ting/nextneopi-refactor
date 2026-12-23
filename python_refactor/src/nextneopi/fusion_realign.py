"""Local realignment of fusion fragments against their annotated partners."""

from ctypes import c_float
from bisect import bisect_right
from collections import defaultdict
from functools import lru_cache
import re

from .fusion_reference import COMPLEMENT
from .fusion_multimappers import original_qname

try:
    import numpy as np

    from ._fusion_seed_array import index_seed_positions
except ImportError:
    index_seed_positions = None


_SEED = 8
_ENCODING = dict(zip(b"ACGT", range(4), strict=True))
_BASE_CODES = bytes(_ENCODING.get(base, 0) for base in range(256))


class SeedWindows:
    """Union of genomic seed starts indexed before the homology pass."""

    def __init__(self, genes, by_gene, lengths, padding):
        raw = defaultdict(list)
        for gene in genes:
            extents = {}
            for model in by_gene.get(gene, ()):
                if model.chrom not in lengths:
                    continue
                lo, hi = model.bounds
                start, stop = extents.get(model.chrom, (lo, hi))
                extents[model.chrom] = min(start, lo), max(stop, hi)
            for chrom, (start, stop) in extents.items():
                low = max(0, start - padding)
                high = min(stop + padding, lengths[chrom]) - 1 - _SEED
                if high > low:
                    raw[chrom].append((low, high))
        self.regions = {}
        for chrom, regions in raw.items():
            merged = []
            for start, stop in sorted(regions):
                if merged and start <= merged[-1][1]:
                    merged[-1] = merged[-1][0], max(stop, merged[-1][1])
                else:
                    merged.append((start, stop))
            self.regions[chrom] = [hi for _, hi in merged], merged

    def ranges(self, chrom, start, stop):
        ends, spans = self.regions.get(chrom, ((), ()))
        for i in range(bisect_right(ends, start), len(spans)):
            lo, hi = spans[i]
            if lo >= stop:
                break
            yield max(lo, start) - start, min(hi, stop) - start


class _GeneWindow:
    """Index seeds in the genomic sequence, including introns and both flanks."""

    def __init__(self, sequence, splice_sites, *, ranges=None, length=None):
        self.sequence = sequence if length is None else sequence[:length]
        self.splice_sites = splice_sites
        self.normalized = re.sub("[^ACGT]", "A", sequence)
        self.ranges = ((0, len(sequence) - _SEED - 1),) if ranges is None else ranges
        # Arriba indexes pos + k < inclusive_gene_end. The final base
        # remains available for extensions beyond the indexed seeds.
        self.positions = None
        if index_seed_positions is not None:
            encoded = self.normalized.encode("ascii").translate(_BASE_CODES)
            self.positions = index_seed_positions(np.frombuffer(encoded, dtype=np.uint8))

    def hits(self, word, lower):
        for start, stop in self.ranges:
            if stop > max(start, lower):
                yield from self._range_hits(word, max(start, lower), stop)

    def _range_hits(self, word, lower, upper):
        if self.positions is None:
            hit = self.normalized.find(word, lower, upper + _SEED - 1)
            while hit != -1:
                if self.sequence[hit] != "N":
                    yield hit
                hit = self.normalized.find(word, hit + 1, upper + _SEED - 1)
            return
        code = 0
        for nucleotide in word.encode("ascii"):
            code = (code << 2) | _BASE_CODES[nucleotide]
        first = self.positions.searchsorted((code << 32) + lower)
        last = self.positions.searchsorted((code << 32) + upper)
        for packed in self.positions[first:last]:
            hit = int(packed) & 0xffffffff
            if self.sequence[hit] != "N":
                yield hit


def _align(read, target, minimum):
    reference = target.sequence
    normalized = re.sub("[^ACGT]", "A", read)
    length = len(read)
    # All branches consume a seed before recursing. Once a branch fails,
    # the same suffix with no better score cannot produce a passing hit.
    best = {}

    def search(query_start, ref_start, score, deletion_available):
        key = query_start, ref_start, deletion_available
        if key in best and best[key] >= score:
            return False
        best[key] = score
        for q in range(query_start, length - _SEED):
            skipped = q - query_start
            penalized = score - skipped
            if q + minimum > length + penalized + 2 * _SEED:
                break
            for hit in target.hits(normalized[q:q + _SEED], ref_start):
                # Leading skipped bases are free. Recover twice the score for
                # internal matches since those bases paid a skip penalty.
                points = (score if query_start == 0 else penalized) + _SEED
                if points >= minimum:
                    return True
                missed = False
                for back in range(1, min(skipped, hit) + 1):
                    if read[q - back] == reference[hit - back]:
                        points += 1 if query_start == 0 else 2
                        if points >= minimum:
                            return True
                    elif missed:
                        break
                    else:
                        missed = True

                # A splice boundary permits a fresh downstream seed without
                # spending the single unannotated deletion allowance.
                misses = consecutive = 0
                end = min(length, q + len(reference) - hit)
                for i in range(q + _SEED, end):
                    j = hit + i - q
                    if j - 1 in target.splice_sites and search(i, j, points, deletion_available):
                        return True
                    if read[i] == reference[j]:
                        points += 1
                        if points >= minimum:
                            return True
                        consecutive = 0
                    else:
                        misses += 1
                        if misses == 1 and deletion_available and length >= 30 and search(i, j, points, False):
                            return True
                        points -= 1
                        consecutive += 1
                        if consecutive >= 4:
                            break
        return False

    return search(0, 0, 0, True)


class FusionRealigner:
    def __init__(self, fasta, by_gene, padding, *, seed_windows=None):
        self.fasta = fasta
        self.by_gene = by_gene
        self.padding = padding
        self.seed_windows = seed_windows
        self.references = dict(zip(fasta.references, fasta.lengths, strict=True))
        self.targets = lru_cache(maxsize=48)(self._targets)
        self._match = lru_cache(maxsize=8192)(self._matches)

    def _targets(self, gene, chrom, read_length):
        models = [tx for tx in self.by_gene.get(gene, ()) if tx.chrom == chrom]
        if not models or chrom not in self.references:
            return None
        margin = self.padding + read_length
        start = max(0, min(tx.bounds[0] for tx in models) - margin)
        stop = min(self.references[chrom], max(tx.bounds[1] for tx in models) + margin)
        if start >= stop:
            return None
        ranges = None
        if self.seed_windows is not None:
            ranges = tuple(self.seed_windows.ranges(chrom, start, stop - 1))
            if not ranges:
                return None
        reference = self.fasta.fetch(chrom, start, min(self.references[chrom], stop + _SEED - 2)).upper()
        downstream = set()
        for tx in models:
            if not tx.exons:
                continue
            terminal = max(tx.exons, key=lambda exon: exon[1])
            for lo, hi in tx.exons:
                if (lo, hi) != terminal or any(
                    left <= hi - 1 < right or len(tx.exons) == 1 and left < hi and right > lo
                    for left, right, _ in tx.cds
                ):
                    downstream.add(hi - 1 - start)
        if ranges is None:
            reference = reference[:stop - start]
        return start, stop, _GeneWindow(reference, downstream, ranges=ranges, length=stop - start)

    def matches(self, read, original_segment, gene, chrom, *, fraction=0.8, read_length=None):
        if len(read) <= _SEED:
            return False
        return self._match(read, original_segment.chrom, original_segment.start, original_segment.end,
                           gene, chrom, fraction, read_length or len(read))

    def matches_mate(self, read, segment, gene, chrom):
        if not read:
            return False
        operations = segment.operations
        clipped = sum(size for size, op in (operations[0], operations[-1]) if op in "SH") if operations else 0
        ratio = c_float(clipped / len(read)).value
        fraction = c_float(0.8).value * c_float(1 - ratio).value
        return self.matches(read, segment, gene, chrom, fraction=fraction)

    def _matches(self, read, source_chrom, source_start, source_end, gene, chrom, fraction, read_length):
        window = self.targets(gene, chrom, read_length)
        if window is None:
            return False
        start, stop, target = window
        if source_chrom == chrom and (start <= source_start < stop or start < source_end <= stop):
            return False
        minimum = int(c_float(c_float(fraction).value * len(read)).value + 0.5)
        return _align(read, target, minimum) or _align(read.translate(COMPLEMENT)[::-1], target, minimum)


class PendingRealignments:
    """Store physical queries once. Decide their fate after homolog filtering."""

    def __init__(self):
        self.splits = {}
        self.mates = {}

    def split(self, name, hi, tandem, extends, first, second):
        self.splits[name, hi, tandem] = extends, first, second

    def mate(self, name, hi, first, second):
        self.mates[name, hi] = first, second

    def _members(self, evidence):
        hits = evidence.selected_hits or {}
        tandem = evidence.tandem_hits or {}
        if evidence.itd_lists is not None:
            members = ((name, side) for side, group in enumerate(evidence.itd_lists)
                       for name in group if name in evidence.split_reads)
        else:
            members = ((name, values[2]) for name, values in evidence.split_reads.items())
        for name, side in members:
            # Ordinary neighboring breakpoints transferred a count, not a
            # split-list element. ITDs transfer the physical elements too.
            if evidence.count_only_splits and name in evidence.count_only_splits:
                continue
            yield side, name, (original_qname(name), hits.get((side, name), 1), (side, name) in tandem)
        for name in evidence.discordant_mates:
            if name not in evidence.split_reads:
                yield 2, name, (original_qname(name), hits.get((2, name), 1))

    def _explained(self, key, aligner, indexed):
        if len(key) == 3:
            query = self.splits.get(key)
            if not query:
                return False
            extends, first, second = query
            if extends:
                return True
            return any(aligner.matches(bases, source, target, chrom, read_length=length)
                       for bases, source, targets, chrom, length in (first, second)
                       for target in targets if aligner.seed_windows is not None or target in indexed)
        return any(aligner.matches_mate(bases, source, target, chrom)
                   for bases, source, targets, chrom in self.mates.get(key, ())
                   for target in targets if aligner.seed_windows is not None or target in indexed)

    def apply(self, rows, rejected, aligner, fraction, indexed):
        # Use the same hit-level disposition for every fusion that shares
        # a fragment. A rejected fusion does not initiate a realignment.
        eligible = {key for row in rows if row["reason"] == "."
                    for _, _, key in self._members(row["evidence"])}
        failed = {key for key in eligible if self._explained(key, aligner, indexed)}
        self.splits.clear()
        self.mates.clear()
        if not failed:
            return
        for row in rows:
            self._account(row, failed, fraction, row["reason"] == ".")
        for row in rejected:
            self._account(row, failed, fraction, False)

    def _account(self, row, failed, fraction, active):
        evidence = row["evidence"]
        votes = [*row["split"], row["discordant"]]
        total = count = 0
        for side, name, key in tuple(self._members(evidence)):
            total += 1
            if key not in failed:
                continue
            count += 1
            evidence.discard("mismappers", name, side)
            # A previously filtered fusion keeps its original supporting
            # counts, but output still sees labels on shared read objects.
            if not active:
                continue
            votes[side] = max(0, votes[side] - 1)
            if side == 2:
                evidence.discordant_mates.discard(name)
            else:
                evidence.split_reads.pop(name, None)
                evidence.anchor_spans.pop(name, None)
        if count and active:
            row["split"] = tuple(votes[:2])
            row["discordant"] = votes[2]
            row["support"] = sum(votes)
            if count >= int(c_float(c_float(fraction).value * total).value):
                row["reason"] = "mismappers"
