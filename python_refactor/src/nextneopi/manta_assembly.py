"""Manta's iterative read-supported de Bruijn contig assembly."""

from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import dataclass


_MANTA_BUCKET_COUNTS = (13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229,
                        172933, 351061, 712697, 1447153, 2938679, 5967347, 12117689)
_HASH_FACTOR = 0xC6A4A7935BD1E995
_HASH_MASK = (1 << 64) - 1


@dataclass(frozen=True)
class AssemblyOptions:
    minimum_word: int = 41
    maximum_word: int = 76
    word_step: int = 5
    minimum_coverage: int = 1
    conservative_coverage: int = 2
    minimum_support_reads: int = 2
    minimum_unused_reads: int = 3
    maximum_contigs: int = 10
    alphabet: str = "ACGT"


@dataclass(frozen=True)
class Contig:
    sequence: str
    support_reads: frozenset[int]
    rejected_reads: frozenset[int]
    conservative: tuple[int, int]


def _words(reads, original_count, word_length, minimum_coverage):
    counts = Counter()
    support = defaultdict(set)
    by_sequence = {}
    for index, seq in enumerate(reads):
        words = by_sequence.get(seq)
        if words is None:
            words = sorted({seq[i:i + word_length] for i in range(len(seq) - word_length + 1)})
            by_sequence[seq] = words
        weight = 1 if index < original_count else minimum_coverage
        for word in words:
            if "N" not in word:
                counts[word] += weight
                support[word].add(index)
    return counts, support


def _manta_string_hash(word: str) -> int:
    """Hash a string as in the Manta 1.6.0 Linux x86-64 release."""
    data = word.encode()
    result = (0xC70F6907 ^ (len(data) * _HASH_FACTOR)) & _HASH_MASK
    full_blocks = len(data) - len(data) % 8
    for start in range(0, full_blocks, 8):
        value = (int.from_bytes(data[start:start + 8], "little") * _HASH_FACTOR) & _HASH_MASK
        mixed = ((value ^ (value >> 47)) * _HASH_FACTOR) & _HASH_MASK
        result = ((result ^ mixed) * _HASH_FACTOR) & _HASH_MASK
    if full_blocks < len(data):
        tail = int.from_bytes(data[full_blocks:], "little")
        result = ((result ^ tail) * _HASH_FACTOR) & _HASH_MASK
    result = ((result ^ (result >> 47)) * _HASH_FACTOR) & _HASH_MASK
    return result ^ (result >> 47)


def _word_hashes(words):
    """Batch the same little-endian uint64 operations for fixed-width ASCII words."""
    if len(words) >= 128:
        width = len(next(iter(words)))
        if width and all(len(word) == width and word.isascii() for word in words):
            try:
                import numpy as np
            except ImportError:
                pass
            else:
                data = np.frombuffer("".join(words).encode("ascii"), dtype=np.uint8).reshape(-1, width)
                factor = np.uint64(_HASH_FACTOR)
                seed = (0xC70F6907 ^ (width * _HASH_FACTOR)) & _HASH_MASK
                result = np.full(len(words), seed, dtype=np.uint64)
                end = width - width % 8
                for start in range(0, end, 8):
                    value = data[:, start:start + 8].view("<u8").ravel() * factor
                    result ^= (value ^ (value >> 47)) * factor
                    result *= factor
                if end != width:
                    tail = np.zeros((len(words), 8), dtype=np.uint8)
                    tail[:, :width - end] = data[:, end:]
                    result ^= tail.view("<u8").ravel()
                    result *= factor
                result = (result ^ (result >> 47)) * factor
                return zip(words, (result ^ (result >> 47)).tolist())
    return ((word, _manta_string_hash(word)) for word in words)


def _bucket_iteration(words):
    for bucket in reversed(words.values()):
        yield from reversed(bucket)


def _manta_hash_order(entries):
    """Reproduce the release's bucket iteration for its two k-mer maps."""
    buckets = {}
    sizes = iter(_MANTA_BUCKET_COUNTS)
    bucket_count = 0
    for index, entry in enumerate(entries):
        if index == bucket_count:
            bucket_count = next(sizes)
            rebuilt = {}
            for item in _bucket_iteration(buckets):
                rebuilt.setdefault(item[1] % bucket_count, []).append(item)
            buckets = rebuilt
        buckets.setdefault(entry[1] % bucket_count, []).append(entry)
    return _bucket_iteration(buckets)


def _repeats(words: Counter, alphabet: str) -> set[str]:
    """Find short strongly connected components without recursion over read length."""
    seen = {}
    low = {}
    path = []
    on_path = set()
    repeats = set()

    def successors(word):
        stem = word[1:]
        for base in alphabet:
            candidate = stem + base
            if candidate in words:
                yield candidate

    hashes = _word_hashes(words)
    # The cutoff measures a traversal-index span, so root order affects which cycles are marked.
    for root, _ in _manta_hash_order(_manta_hash_order(hashes)):
        if root in seen:
            continue
        stack = [(root, successors(root))]
        seen[root] = low[root] = len(seen)
        path.append(root)
        on_path.add(root)
        while stack:
            word, transitions = stack[-1]
            following = next(transitions, None)
            if following is not None:
                if following == word:
                    repeats.add(word)
                elif following not in seen:
                    seen[following] = low[following] = len(seen)
                    path.append(following)
                    on_path.add(following)
                    stack.append((following, successors(following)))
                elif following in on_path:
                    low[word] = min(low[word], seen[following])
                continue
            stack.pop()
            if low[word] == seen[word]:
                short_cycle = path[-1] != word and seen[path[-1]] - seen[word] <= 50
                while True:
                    member = path.pop()
                    on_path.remove(member)
                    if short_cycle:
                        repeats.add(member)
                    if member == word:
                        break
            if stack:
                parent = stack[-1][0]
                low[parent] = min(low[parent], low[word])
    return repeats


def _extension(trunk, right, alphabet, read_support, supporting):
    best_word = ""
    best_all, best_shared = set(), set()
    remove, reject = set(), set()
    for base in alphabet:
        word = trunk + base if right else base + trunk
        current = read_support.get(word)
        if not current:
            continue
        shared = supporting & current
        if not shared:
            continue
        ambiguous = best_shared & current
        if len(shared) > len(best_shared):
            remove.update(best_shared - ambiguous)
            reject.update(best_all - ambiguous)
            best_word, best_all, best_shared = word, current, shared
        else:
            remove.update(shared - ambiguous)
            reject.update(current - ambiguous)
    return best_word, best_all, best_shared, remove, reject


def _walk(seed, k, counts, support, repetitive, unused, options):
    sequence = seed
    reads = support[seed].copy()
    unused.discard(seed)
    if seed in repetitive:
        return Contig(seed, frozenset(reads), frozenset(), (0, k)), True
    used_words = {seed}
    rejected = set()
    for base in options.alphabet:
        if base != seed[-1]:
            rejected.update(support.get(seed[:-1] + base, ()))

    repeated = False
    conservative = []
    for right in (True, False):
        overhang = 0
        while True:
            previous = sequence[-k:] if right else sequence[:k]
            trunk = previous[1:] if right else previous[:-1]
            word, all_reads, shared, remove, reject = _extension(trunk, right, options.alphabet, support, reads)
            if counts[word] < options.minimum_coverage:
                break
            if word in used_words:
                repeated = True
                break
            sequence = sequence + word[-1] if right else word[0] + sequence
            if overhang or counts[word] < options.conservative_coverage:
                overhang += 1
            old_base = previous[0] if right else previous[-1]
            for base in options.alphabet:
                if base == old_base:
                    continue
                alternative = base + trunk if right else trunk + base
                if alternative != word and alternative in support:
                    conflicting = support[alternative] - shared
                    reject.update(conflicting)
                    remove.update(conflicting)
            rejected.update(reject)
            reads.update(all_reads - rejected)
            reads.difference_update(remove)
            unused.discard(word)
            used_words.add(word)
        conservative.append(overhang)
    return Contig(sequence, frozenset(reads), frozenset(rejected),
                  (conservative[1], len(sequence) - conservative[0])), repeated


def _build(reads, original_count, k, options):
    counts, support = _words(reads, original_count, k, options.minimum_coverage)
    repetitive = _repeats(counts, options.alphabet)
    unused = {word for word, count in counts.items() if count >= options.minimum_coverage}
    contigs = []
    repeat_found = False
    for word in sorted(unused, key=lambda seed: (-counts[seed], seed)):
        if word not in unused:
            continue
        contig, repeated = _walk(word, k, counts, support, repetitive, unused, options)
        contigs.append(contig)
        repeat_found |= repeated
        if len(contigs) >= 2 * options.maximum_contigs:
            break
    return contigs, repeat_found


def assemble_contigs(reads: Sequence[str], options: AssemblyOptions = AssemblyOptions()) -> tuple[Contig, ...]:
    """Assemble reads as given, with support indexed into the supplied read order."""
    if not 2 <= options.minimum_word <= options.maximum_word or options.word_step <= 0:
        raise ValueError("Expected valid k-mer lengths and a positive step")
    if options.minimum_coverage <= 0 or options.maximum_contigs <= 0:
        raise ValueError("Expected positive assembly limits")
    sequences = tuple(reads)
    original_count = len(sequences)
    for k in range(options.minimum_word, options.maximum_word + 1, options.word_step):
        candidates, repeated = _build(sequences, original_count, k, options)
        if not repeated:
            break
        sequences = (*reads, *(contig.sequence for contig in candidates if len(contig.sequence) > k + options.word_step))

    selected, used = [], set()
    for _ in range(options.maximum_contigs):
        if original_count - sum(read < original_count for read in used) < options.minimum_unused_reads:
            break
        surviving = []
        for contig in candidates:
            new_reads = contig.support_reads - used
            if sum(read < original_count for read in new_reads) >= options.minimum_support_reads:
                surviving.append((len(new_reads), len(contig.sequence), contig))
        if not surviving:
            break
        _, _, chosen = max(surviving, key=lambda item: item[:2])
        selected.append(chosen)
        used.update(chosen.support_reads)
        candidates = [contig for _, _, contig in surviving if contig is not chosen]
    return tuple(selected)
