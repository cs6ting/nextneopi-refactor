"""Statistics for the default paired-end read trimming report."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt

import numpy as np


BASES = "ATCG"
KMER_NAMES = tuple("".join(letters) for letters in product(BASES, repeat=5))
BASE_CODES = np.array([BASES.find(chr(base)) % 256 for base in range(256)], dtype=np.uint8)
DUPLICATE_CODES = np.full(256, 13, dtype=np.uint8)
DUPLICATE_CODES[list(BASES.encode())] = [7, 222, 74, 31]
BATCH_SIZE = 8192
PACK_SIZE = 256
MAX_INSERT = 512


def report_number(value: float) -> float:
    return float(f"{value:.6g}")


def ratio(numerator: int, denominator: int) -> float:
    return report_number(numerator / denominator) if denominator else 0.0


def _matrix(rows: list[bytes], length: int) -> np.ndarray:
    return np.frombuffer(b"".join(rows), dtype=np.uint8).reshape(len(rows), length)


class ReadStatistics:
    def __init__(self):
        self.counts = np.zeros((8, 0), dtype=np.int64)
        self.quality = np.zeros_like(self.counts)
        self.kmers = np.zeros(len(KMER_NAMES), dtype=np.int64)
        self.reads = self.q20 = self.q30 = 0
        self.pending = defaultdict(list)

    def add(self, seq: bytes, quality: bytes) -> None:
        self.pending[len(seq)].append((seq, quality))
        self.reads += 1

    def flush(self) -> None:
        cycles = max(self.counts.shape[1], max(self.pending, default=0))
        if cycles > self.counts.shape[1]:
            padding = ((0, 0), (0, cycles - self.counts.shape[1]))
            self.counts = np.pad(self.counts, padding)
            self.quality = np.pad(self.quality, padding)
        for length, reads in self.pending.items():
            if not length:
                continue
            seqs, quals = zip(*reads, strict=True)
            sequence = _matrix(seqs, length)
            quality = _matrix(quals, length).astype(np.int16) - 33
            bins = ((sequence & 7) + np.arange(length, dtype=np.int64) * 8).ravel()
            self.counts[:, :length] += np.bincount(bins, minlength=length * 8).reshape(length, 8).T
            # Bin sums of integral quality scores are exact within each batch.
            sums = np.bincount(bins, weights=quality.ravel(), minlength=length * 8)
            self.quality[:, :length] += sums.reshape(length, 8).T.astype(np.int64)
            self.q20 += int(np.count_nonzero(quality >= 20))
            self.q30 += int(np.count_nonzero(quality >= 30))
            if length >= 5:
                code = BASE_CODES[sequence].astype(np.uint16)
                ends = length - 4
                kmer = code[:, :ends].copy()
                invalid = kmer > 3
                for offset in range(1, 5):
                    segment = code[:, offset:offset + ends]
                    kmer = (kmer << 2) | segment
                    invalid |= segment > 3
                self.kmers += np.bincount(kmer[~invalid], minlength=len(KMER_NAMES))
        self.pending.clear()

    def merge(self, other: "ReadStatistics") -> None:
        cycles = other.counts.shape[1]
        missing = cycles - self.counts.shape[1]
        if missing > 0:
            padding = ((0, 0), (0, missing))
            self.counts = np.pad(self.counts, padding)
            self.quality = np.pad(self.quality, padding)
        self.counts[:, :cycles] += other.counts
        self.quality[:, :cycles] += other.quality
        self.kmers += other.kmers
        self.reads += other.reads
        self.q20 += other.q20
        self.q30 += other.q30

    def report(self) -> dict:
        counts, quality = self.counts, self.quality
        total = counts.sum(axis=0)
        mean = quality.sum(axis=0) / total
        qualities, content = {}, {}
        for letter in BASES + "N":
            base = ord(letter) & 7
            content[letter] = [report_number(value) for value in counts[base] / total]
            if letter in BASES:
                curve = np.divide(quality[base], counts[base], out=mean.copy(), where=counts[base] > 0)
                qualities[letter] = [report_number(value) for value in curve]
        qualities["mean"] = [report_number(value) for value in mean]
        content["GC"] = [report_number(value) for value in self.gc_by_cycle / total]
        return dict(total_reads=self.reads, total_bases=int(total.sum()), q20_bases=self.q20, q30_bases=self.q30,
                    total_cycles=len(total), quality_curves=qualities, content_curves=content,
                    kmer_count=dict(zip(KMER_NAMES, map(int, self.kmers), strict=True)), overrepresented_sequences={})

    @property
    def gc_by_cycle(self) -> np.ndarray:
        return self.counts[ord("G") & 7] + self.counts[ord("C") & 7]


@lru_cache(maxsize=1)
def _last_hash_weights() -> np.ndarray:
    primes = []
    candidate = 10_000
    while len(primes) < 1024:
        candidate += 1
        if all(candidate % divisor != 0 for divisor in range(2, isqrt(candidate) + 1)):
            primes.append(candidate)
            candidate += 10_000
    return np.asarray(primes[1::2], dtype=np.uint64)


class DuplicateStatistics:
    def __init__(self):
        self.seen = np.zeros(1 << 29, dtype=np.uint8)
        self.count = 0

    def count_batch(self, pairs: list[tuple[bytes, bytes]]) -> None:
        self.count_hashes(duplicate_hashes(pairs))

    def count_hashes(self, values: np.ndarray) -> None:
        # The default estimator reports whether the final hash bit was already set.
        unique = np.unique(values)
        byte = unique >> 3
        bit = (1 << (unique & 7)).astype(np.uint8)
        self.count += len(values) - len(unique) + int(np.count_nonzero(self.seen[byte] & bit))
        np.bitwise_or.at(self.seen, byte, bit)


def duplicate_hashes(pairs: list[tuple[bytes, bytes]]) -> np.ndarray:
    by_length = defaultdict(list)
    for first, second in pairs:
        by_length[len(first) + len(second)].append(first + second)
    parts = []
    primes = _last_hash_weights()
    for length, sequences in by_length.items():
        positions = np.arange(length, dtype=np.uint64)
        weights = primes[positions % len(primes)]
        codes = DUPLICATE_CODES[_matrix(sequences, length)]
        hashes = np.einsum("ij,j->i", codes, weights, dtype=np.uint64)
        parts.append((hashes + np.dot(positions, weights)).astype(np.uint32))
    return np.concatenate(parts) if parts else np.empty(0, dtype=np.uint32)


def _adapter_report(counts: Counter) -> dict:
    total = counts.total()
    report = {adapter.decode("ascii"): count for adapter, count in counts.items() if count * 100 >= total}
    others = total - sum(report.values())
    if others:
        report["others"] = others
    return report


class PairedReadQC:
    def __init__(self, threads: int, *, track_duplicates: bool = True, collect_batch_hashes: bool = False):
        if threads < 1:
            raise ValueError("The read trimming report requires at least one thread")
        self.threads = min(threads, 16)
        self.before = (ReadStatistics(), ReadStatistics())
        self.after = (ReadStatistics(), ReadStatistics())
        self.duplicates = DuplicateStatistics() if track_duplicates else None
        self.collect_batch_hashes = collect_batch_hashes
        self.raw_pairs = []
        self.buffered = 0
        self.adapters = (Counter(), Counter())
        self.inserts = [0] * (MAX_INSERT + 1)

    def add_raw(self, sequences: tuple[bytes, bytes], qualities: tuple[bytes, bytes]) -> None:
        for counter, sequence, quality in zip(self.before, sequences, qualities, strict=True):
            counter.add(sequence, quality)
        if self.duplicates is not None or self.collect_batch_hashes:
            self.raw_pairs.append(sequences)
        self.buffered += 1
        if self.buffered == BATCH_SIZE:
            self.flush()

    def add_filtered(self, sequences: tuple[bytes, bytes], qualities: tuple[bytes, bytes]) -> None:
        for counter, sequence, quality in zip(self.after, sequences, qualities, strict=True):
            counter.add(sequence, quality)

    def add_overlap(self, sequences: tuple[bytes, bytes], overlap: tuple[int, int] | None, pair_index: int, *,
                    trimming: bool = True) -> None:
        if pair_index // PACK_SIZE % self.threads == 0:
            size = MAX_INSERT
            if overlap is not None:
                offset, length = overlap
                size = sum(map(len, sequences)) - length if offset > 0 else length
            self.inserts[min(size, MAX_INSERT)] += 1
        if trimming and overlap is not None and overlap[0] < 0:
            for counter, sequence in zip(self.adapters, sequences, strict=True):
                adapter = sequence[overlap[1]:]
                if adapter:
                    counter[adapter] += 1

    def flush(self) -> None:
        if self.duplicates is not None:
            self.duplicates.count_batch(self.raw_pairs)
            self.raw_pairs.clear()
        for reads in (*self.before, *self.after):
            reads.flush()
        self.buffered = 0

    def complete_batch(self) -> np.ndarray:
        hashes = duplicate_hashes(self.raw_pairs) if self.collect_batch_hashes else np.empty(0, dtype=np.uint32)
        self.raw_pairs.clear()
        self.flush()
        return hashes

    def merge_batch(self, batch: "PairedReadQC", hashes: np.ndarray) -> None:
        if self.duplicates is not None:
            self.duplicates.count_hashes(hashes)
        for total, part in zip((*self.before, *self.after), (*batch.before, *batch.after), strict=True):
            total.merge(part)
        for total, part in zip(self.adapters, batch.adapters, strict=True):
            total.update(part)
        self.inserts = [total + part for total, part in zip(self.inserts, batch.inserts, strict=True)]

    @staticmethod
    def _summary(counters: tuple[ReadStatistics, ReadStatistics], reports: tuple[dict, dict]) -> dict:
        result = {field: sum(report[field] for report in reports)
                  for field in ("total_reads", "total_bases", "q20_bases", "q30_bases")}
        total = result["total_bases"]
        result.update(q20_rate=ratio(result["q20_bases"], total), q30_rate=ratio(result["q30_bases"], total),
                      gc_content=ratio(sum(int(stats.gc_by_cycle.sum()) for stats in counters), total))
        for index, stat in enumerate(reports, 1):
            result[f"read{index}_mean_length"] = stat["total_bases"] // max(1, stat["total_reads"])
        return result

    def report(self, decisions: Counter, command: str) -> dict:
        self.flush()
        before = tuple(stats.report() for stats in self.before)
        after = tuple(stats.report() for stats in self.after)
        cycles = [report["total_cycles"] for report in before]
        histogram = self.inserts[:-1]
        adapter = {key: decisions[key] for key in ("adapter_trimmed_reads", "adapter_trimmed_bases")}
        for index, counts in enumerate(self.adapters, 1):
            adapter[f"read{index}_adapter_sequence"] = "unspecified"
            adapter[f"read{index}_adapter_counts"] = _adapter_report(counts)
        report = {
            "summary": {"fastp_version": "0.24.0", "sequencing": f"paired end ({cycles[0]} cycles + {cycles[1]} cycles)",
                        "before_filtering": self._summary(self.before, before),
                        "after_filtering": self._summary(self.after, after)},
            "filtering_result": {key: decisions[key] for key in
                                 ("passed_filter_reads", "low_quality_reads", "too_many_N_reads", "too_short_reads",
                                  "too_long_reads")},
            "insert_size": {"peak": max(range(MAX_INSERT), key=histogram.__getitem__),
                            "unknown": self.inserts[-1], "histogram": histogram},
            "adapter_cutting": adapter,
            "read1_before_filtering": before[0], "read2_before_filtering": before[1],
            "read1_after_filtering": after[0], "read2_after_filtering": after[1], "command": command,
        }
        if self.duplicates is not None:
            report["duplication"] = {"rate": ratio(self.duplicates.count, before[0]["total_reads"])}
        for reason in ("duplicate_reads", "low_complexity_reads"):
            if reason in decisions:
                report["filtering_result"][reason] = decisions[reason]
        return report
