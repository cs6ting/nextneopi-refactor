"""Align reads to an HLA panel and retain alleles in the best edit-distance stratum."""

from array import array
from collections.abc import Iterable
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from itertools import islice
from multiprocessing import get_context
from pathlib import Path
from struct import unpack_from

import numpy as np
from pysam import FastxFile

from .hla_pairing import Library, Placement, estimate_library, pair_placements, recover_mate
from .hla_seed_screen import candidate_reads, seed_table
from .optitype_reference import reference_id

try:
    from numba import njit
except ImportError:
    njit = None


_RC = bytes.maketrans(b"ACGT", b"TGCA")
_BASES = b"ACGT"
_BASE_CODES = tuple(_BASES)
_POSITION_BITS = 16
_MAX_REFERENCE_LENGTH = 1 << _POSITION_BITS
_POSITION_MASK = _MAX_REFERENCE_LENGTH - 1
_YARA_BASES = np.frombuffer(b"ACGTN", dtype=np.uint8)
_PAIR_BATCH_SIZE = 1024
YARA_LIBRARY_BATCH = 100_000
_pair_worker = None


def _template_name(name: str) -> str:
    return name[:-2] if name.endswith(("/1", "/2")) else name


class CoverageReads:
    """Retain a bounded subset for RNA plotting, without changing the hit map."""

    def __init__(self, max_pairs=32_000_000, max_bytes=512 << 20):
        self.max_pairs = max_pairs
        self.remaining = max_bytes
        self.keys = array("Q")
        self.records = []

    def _discard(self):
        self.keys = None
        self.records = None

    def add(self, block, mapped):
        if self.records is None:
            return
        if len(self.keys) + len(block) > self.max_pairs:
            self._discard()
            return
        offset = len(self.keys)
        for index, (name, first, second) in enumerate(block, offset):
            self.keys.append(hash(name) & 0xFFFFFFFFFFFFFFFF)
            if name in mapped:
                self.remaining -= len(first) + len(second) + len(name) + 320
                if self.remaining < 0:
                    self._discard()
                    return
                self.records.append((index, name, (first, second)))

    def finish(self):
        if self.records is None:
            return None
        # Original hits are unioned by template name. Repeated names might
        # include an earlier unmapped template. Even hash collisions take the
        # safe path and reread all input, never a lossy subset.
        keys = np.frombuffer(self.keys, dtype=np.uint64)
        keys.sort()
        self.keys = None
        if np.any(keys[1:] == keys[:-1]):
            self._discard()
        return self.records


def _paired_templates(first: Path, second: Path):
    with FastxFile(str(first)) as left, FastxFile(str(second)) as right:
        for mate1, mate2 in zip(left, right, strict=True):
            name = _template_name(mate1.name)
            if name != _template_name(mate2.name):
                raise ValueError("HLA paired FASTQ read names differ")
            yield name, mate1.sequence.encode("ascii"), mate2.sequence.encode("ascii")


def _init_pair_worker(panel, error_rate):
    global _pair_worker
    _pair_worker = panel, error_rate


def _align_pairs(panel, error_rate, batch, library):
    if library is None:
        return [(name, (panel.best_alleles(first, error_rate=error_rate)[1],
                        panel.best_alleles(second, error_rate=error_rate)[1])) for name, first, second in batch]
    return [(name, panel.paired_read_alleles(first, second, library, error_rate=error_rate))
            for name, first, second in batch]


def _align_pair_batch(job):
    panel, error_rate = _pair_worker
    batch, library = job
    return _align_pairs(panel, error_rate, batch, library)


def _screen_pair_batch(batch):
    panel, error_rate = _pair_worker
    return panel._screen_yara_pairs(batch, error_rate)


def _finish_screened_pairs(panel, error_rate, batch, library, rescue_library):
    if rescue_library is None:
        return [(name, (best[0][1], best[1][1])) for name, _, _, best in batch]
    return [(name, panel._pair_selected_alleles(
        first, second, rescue_library, best, error_rate, rank_primaries=library is not None))
            for name, first, second, best in batch]


def _finish_yara_batch(job):
    panel, error_rate = _pair_worker
    return _finish_screened_pairs(panel, error_rate, *job)


def _yara_limits(path: Path, size: int, width: int) -> list[int]:
    payload = path.read_bytes()
    if len(payload) < width * 2 or len(payload) % width:
        raise ValueError(f"Invalid Yara index limits: {path}")
    offsets = np.frombuffer(payload, dtype=f"<u{width}")
    if offsets[0] != 0 or offsets[-1] != size or np.any(offsets[1:] <= offsets[:-1]):
        raise ValueError(f"Inconsistent Yara index limits: {path}")
    return offsets.tolist()


def _yara_index_records(prefix: Path):
    """Read the text and reference names retained in Yara 1.0.3 indexes."""
    text_path = Path(f"{prefix}.txt.concat")
    payload = text_path.read_bytes()
    if len(payload) < 16 or len(payload) % 8:
        raise ValueError(f"Invalid Yara packed reference: {text_path}")
    size, = unpack_from("<Q", payload)
    words = np.frombuffer(payload, dtype="<u8", offset=8)
    if len(words) != (size + 20) // 21:
        raise ValueError(f"Inconsistent Yara packed reference size: {text_path}")
    shifts = np.arange(20, -1, -1).astype(np.uint64) * 3
    symbols = ((words[:, None] >> shifts) & 7).astype(np.uint8).ravel()[:size]
    if np.any(symbols >= len(_YARA_BASES)):
        raise ValueError(f"Invalid DNA alphabet code in Yara reference: {text_path}")
    bases = _YARA_BASES[symbols].tobytes()
    ids = Path(f"{prefix}.rid.concat").read_bytes()
    limits = _yara_limits(Path(f"{prefix}.txt.limits"), len(bases), 8)
    id_limits = _yara_limits(Path(f"{prefix}.rid.limits"), len(ids), 4)
    if len(limits) != len(id_limits):
        raise ValueError(f"Yara reference names and sequences differ in count: {prefix}")
    for start, stop, id_start, id_stop in zip(limits[:-1], limits[1:], id_limits[:-1], id_limits[1:], strict=True):
        yield ids[id_start:id_stop].decode("ascii"), bases[start:stop]


def _query_masks(query: bytes) -> dict[int, int]:
    masks = dict.fromkeys(_BASES, 0)
    for offset, base in enumerate(query):
        if base in masks:
            masks[base] |= 1 << offset
    return masks


def _banded_distance(query, reference, limit):
    rows, columns = len(query), len(reference)
    infinity = limit + 1
    extra = columns - rows + 2 * limit
    previous = np.full(columns + 1, infinity, dtype=np.int32)
    current = np.full(columns + 1, infinity, dtype=np.int32)
    previous[:max(0, extra - limit + 1)] = 0
    first, last = 0, columns
    for i in range(1, rows + 1):
        first, last = max(0, i - limit), min(columns, i + extra)
        if first > last:
            return infinity
        if first == 0:
            current[0] = i
        else:
            current[first - 1] = infinity
        if last < columns:
            current[last + 1] = infinity
        base = query[i - 1]
        unambiguous = base in _BASE_CODES
        for j in range(max(1, first), last + 1):
            substitution = not (unambiguous and base == reference[j - 1])
            current[j] = min(previous[j - 1] + substitution, previous[j] + 1, current[j - 1] + 1)
        previous, current = current, previous
    return min(infinity, np.min(previous[first:last + 1]))


_compiled_banded_distance = njit(cache=False)(_banded_distance) if njit is not None else None


def _extension_prefix_scores(query: bytes, reference: bytes, limit: int) -> list[int]:
    """Score a query against reference prefixes within the edit band."""
    outside = limit + 1
    previous = [min(offset, outside) for offset in range(len(reference) + 1)]
    for row, base in enumerate(query, 1):
        current = [outside] * (len(reference) + 1)
        current[0] = min(row, outside)
        for column in range(max(1, row - limit), min(len(reference), row + limit) + 1):
            mismatch = base != reference[column - 1] or base not in _BASE_CODES
            current[column] = min(outside, previous[column - 1] + mismatch, previous[column] + 1,
                                  current[column - 1] + 1)
        previous = current
    return previous


_flank_prefix_scores = njit(cache=False)(_extension_prefix_scores) if njit is not None else _extension_prefix_scores


def _extend_seed_flank(query: bytes, reference: bytes, limit: int, *, right: bool) -> tuple[int, int] | None:
    if reference.startswith(query):
        return len(query), 0
    if query.startswith(reference):
        # The unused query bases form an insertion at the reference boundary.
        remaining = len(query) - len(reference)
        return (len(reference), remaining) if remaining <= limit else None
    exact = 0
    for base, expected in zip(query, reference):
        if base != expected:
            break
        exact += 1
    if limit == 0:
        return None
    query, reference = query[exact:], reference[exact:]
    if right:
        # Yara holds the final query base against a reference base after an inexact flank.
        prefixes = _flank_prefix_scores(query[:-1], reference[:-1], limit)
        first = int(len(query) > 1 and len(reference) > 1)
        lengths = range(first, len(prefixes))
        choices = ((prefixes[i] + (query[-1] != reference[i]), -i - 1) for i in lengths)
    else:
        prefixes = _flank_prefix_scores(query, reference, limit)
        choices = ((score, -i) for i, score in enumerate(prefixes) if i)
    score, end = min(choices, default=(limit + 1, 0))
    return (exact - end, score) if score <= limit else None


def extend_yara_seed(query: bytes, reference: bytes, query_start: int, reference_start: int,
                     seed_length: int, limit: int) -> tuple[int, int, int] | None:
    """Verify a Hamming seed by extending toward both ends as in Yara."""
    query_end, reference_end = query_start + seed_length, reference_start + seed_length
    if seed_length <= 0 or not (0 <= query_start < query_end <= len(query)
                                and 0 <= reference_start < reference_end <= len(reference)):
        return None
    errors = sum(a != b for a, b in zip(query[query_start:query_end], reference[reference_start:reference_end]))
    if errors > limit:
        return None
    left_start = max(0, reference_start - query_start - (limit - errors))
    left = _extend_seed_flank(query[:query_start][::-1], reference[left_start:reference_start][::-1],
                              limit - errors, right=False)
    if left is None:
        return None
    left_size, left_errors = left
    errors += left_errors
    right_end = reference_end + len(query) - query_end + (limit - errors)
    right = _extend_seed_flank(query[query_end:], reference[reference_end:right_end], limit - errors, right=True)
    if right is None:
        return None
    right_size, right_errors = right
    return reference_start - left_size, reference_end + right_size, errors + right_errors


def _best_edit_distance(query: bytes, reference: bytes, masks: dict[int, int] | None, limit: int) -> int:
    """Use bit-parallel unit-cost edits with a free reference prefix and suffix."""
    if query in reference and not query.translate(None, _BASES):
        return 0
    if limit == 0 or len(reference) + limit < len(query):
        return limit + 1
    if _compiled_banded_distance is not None:
        return _compiled_banded_distance(np.frombuffer(query, dtype=np.uint8),
                                         np.frombuffer(reference, dtype=np.uint8), limit)
    if masks is None:
        masks = _query_masks(query)
    length = len(query)
    last_bit = 1 << (length - 1)
    bitmask = (last_bit << 1) - 1
    positive, negative = bitmask, 0
    score, best = length, limit + 1
    for char in reference:
        equal = masks.get(char, 0)
        vertical = equal | negative
        horizontal = (((equal & positive) + positive) ^ positive) | equal
        pos_horizontal = negative | ~(horizontal | positive)
        neg_horizontal = positive & horizontal
        score += bool(pos_horizontal & last_bit) - bool(neg_horizontal & last_bit)
        if score < best:
            best = score
            if best == 0:
                break
        pos_horizontal <<= 1
        neg_horizontal <<= 1
        positive = (neg_horizontal | ~(vertical | pos_horizontal)) & bitmask
        negative = pos_horizontal & vertical & bitmask
    return best


class HlaPanel:
    def __init__(self, records: Iterable[tuple[str, bytes]], *, yara_boundaries: bool = False):
        panel = {}
        for identifier, bases in records:
            identifier = reference_id(identifier)
            if identifier in panel:
                raise ValueError(f"Repeated HLA reference sequence name: {identifier}")
            panel[identifier] = bases.upper()
        if not 0 < len(panel) < _MAX_REFERENCE_LENGTH or any(
            not 0 < len(bases) < _MAX_REFERENCE_LENGTH for bases in panel.values()
        ):
            raise ValueError("HLA requires nonempty reference sequences shorter than 65,536 bases")
        self.names = tuple(panel)
        collapsed = {}
        for name, bases in panel.items():
            collapsed.setdefault(bases, []).append(name)
        self.references = tuple(collapsed)
        self.reference_lengths = tuple(map(len, self.references))
        self.names_by_sequence = tuple(tuple(alleles) for alleles in collapsed.values())
        self.sequence_by_name = {name: index for index, alleles in enumerate(self.names_by_sequence)
                                 for name in alleles}
        self.indices = {}
        self._seed_table = None
        self.yara_boundaries = yara_boundaries

    @classmethod
    def from_fasta(cls, fasta: Path):
        with FastxFile(str(fasta)) as records:
            return cls((record.name, record.sequence.encode("ascii")) for record in records)

    @classmethod
    def from_yara_index(cls, prefix: Path):
        return cls(_yara_index_records(prefix), yara_boundaries=True)

    def _index(self, width: int) -> dict[bytes, array]:
        if width not in self.indices:
            index = {}
            for number, bases in enumerate(self.references):
                reference = number << _POSITION_BITS
                for offset in range(len(bases) - width + 1):
                    seed = bases[offset:offset + width]
                    hits = index.get(seed)
                    if hits is None:
                        index[seed] = array("I", (reference | offset,))
                    else:
                        hits.append(reference | offset)
            self.indices[width] = index
        return self.indices[width]

    def _windows(self, query: bytes, budget: int):
        pieces = budget + 1
        stride = len(query) // pieces
        width = 17 if stride >= 17 else 8 if stride >= 8 else 0
        if not width:
            yield from ((allele, reference, True) for allele, reference in enumerate(self.references))
            return
        index = self._index(width)
        starts = set()
        for offset in range(0, stride * pieces, stride):
            seed = query[offset:offset + width]
            if seed.translate(None, _BASES):
                continue
            for occurrence in index.get(seed, ()):
                allele, position = occurrence >> _POSITION_BITS, occurrence & _POSITION_MASK
                expected = position - offset
                if (allele, expected) in starts:
                    continue
                starts.add((allele, expected))
                sequence = self.references[allele]
                lo, hi = max(0, expected - budget), min(len(sequence), expected + len(query) + budget)
                if hi - lo >= len(query) - budget:
                    yield allele, sequence[lo:hi], hi == len(sequence)

    def _exact_positions(self, sequence: bytes):
        width = 17
        index = self._index(width)
        anchor, occurrences = 0, index.get(sequence[:width])
        if not occurrences:
            return
        tail = len(sequence) - width
        for offset in (tail // 3, tail * 2 // 3, tail):
            hits = index.get(sequence[offset:offset + width])
            if not hits:
                return
            if len(hits) < len(occurrences):
                anchor, occurrences = offset, hits
        for packed in occurrences:
            reference = packed >> _POSITION_BITS
            position = (packed & _POSITION_MASK) - anchor
            if position >= 0 and self.references[reference].startswith(sequence, position):
                yield reference, position

    def _yara_exact_seed_placements(self, read: bytes, *, error_rate: int, initial_only: bool = False,
                                    reference_subset=None, pair_ranked: bool = False):
        query = read.upper()
        limit = len(query) * error_rate // 100
        if not query:
            return set()
        orientations = query, query.translate(_RC)[::-1]

        def schedule(pieces, *, max_hits=None):
            width = len(query) // pieces
            ranked = []
            total = 0
            for oriented in orientations:
                seeds = []
                for offset in range(width * (pieces - 1), -1, -width):
                    seed = oriented[offset:offset + width]
                    if seed.translate(None, _BASES):
                        seeds.append((0, offset, ()))
                        continue
                    if reference_subset is not None:
                        anchors = []
                        for allele in sorted(reference_subset):
                            sequence = self.references[allele]
                            start = sequence.find(seed)
                            while start >= 0:
                                anchors.append((allele, start))
                                start = sequence.find(seed, start + 1)
                    elif width >= 17:
                        anchors = self._exact_positions(seed)
                    else:
                        anchors = ((allele, i) for allele, reference in enumerate(self.references)
                                   for i in range(len(reference) - width + 1) if reference.startswith(seed, i))
                    anchors = tuple(anchors)
                    count = sum(len(self.names_by_sequence[allele]) for allele, _ in anchors)
                    total += count
                    if max_hits is not None and total > max_hits:
                        return None, width, total
                    seeds.append((count, offset, anchors))
                ranked.append(sorted(seeds, key=lambda entry: entry[0]))
            return ranked, width, total

        def extend(ranked, width, *, stop_at_best):
            placements = set()
            best = limit + 1
            for rank, strands in enumerate(zip(*ranked, strict=True)):
                for reverse, (_, offset, anchors) in enumerate(strands):
                    for allele, position in anchors:
                        extension = extend_yara_seed(orientations[reverse], self.references[allele],
                                                     offset, position, width, limit)
                        if extension is not None:
                            start, end, edits = extension
                            best = min(best, edits)
                            placements.add(Placement(allele, start, end, bool(reverse), edits))
                if stop_at_best and best <= rank:
                    return placements, True
            return placements, False

        ranked, width, total = schedule(limit + 1, max_hits=300 if initial_only else None)
        if ranked is None:
            return None
        if pair_ranked:
            if total <= 300:
                return extend(ranked, width, stop_at_best=True)[0]
            seed_errors = 1 if total < 120_000 else 2
            longer, longer_width, _ = schedule((limit + seed_errors + 1) // (seed_errors + 1))
            placements, complete = extend(longer, longer_width, stop_at_best=True)
            if complete:
                return placements
            # The original next tries approximate seeds. Retain the broader exact search
            # for reads which cannot be settled by its longer exact-seed pass.
        return extend(ranked, width, stop_at_best=initial_only)[0]

    def best_alleles(self, read: bytes, *, error_rate: int = 3) -> tuple[int, frozenset[str]]:
        if not 0 <= error_rate <= 10:
            raise ValueError("HLA alignment error rate must be an integer percentage between 0 and 10")
        query = read.upper()
        budget = len(query) * error_rate // 100
        best = budget + 1
        hits = set()
        terminal_hits, interior_hits = set(), set()
        ambiguous = len(query.translate(None, _BASES))
        if not query or ambiguous > budget:
            return best, frozenset()
        reverse = query.translate(_RC)[::-1]
        stride = len(query) // (budget + 1)
        if self.yara_boundaries and stride >= 17:
            # Every window below must start from one of these exact seeds.
            index = self._index(17)
            if not any(query[offset:offset + 17] in index or reverse[offset:offset + 17] in index
                       for offset in range(0, stride * (budget + 1), stride)):
                return best, frozenset()
        strands = (query,) if query == reverse else (query, reverse)
        if not ambiguous and len(query) >= 17:
            exact = {reference for sequence in strands for reference, _ in self._exact_positions(sequence)}
            if exact:
                return 0, frozenset(name for reference in exact for name in self.names_by_sequence[reference])
        for sequence in strands:
            masks = None
            scores = {}
            checked = {}
            for allele, window, at_right in self._windows(sequence, budget):
                limit = min(best, budget)
                if allele in checked and checked[allele] == 0:
                    continue
                if window not in scores:
                    if masks is None and _compiled_banded_distance is None:
                        masks = _query_masks(sequence)
                    scores[window] = _best_edit_distance(sequence, window, masks, limit)
                distance = scores[window]
                checked[allele] = min(checked.get(allele, budget + 1), distance)
                if distance <= limit:
                    if distance < best:
                        best = distance
                        hits.clear()
                        terminal_hits.clear()
                        interior_hits.clear()
                    hits.add(allele)
                    if self.yara_boundaries:
                        (terminal_hits if at_right else interior_hits).add(allele)
        if self.yara_boundaries and terminal_hits and best and not ambiguous and stride >= 17:
            placements = self._yara_exact_seed_placements(query, error_rate=error_rate, initial_only=True)
            if placements is not None:
                best = min((placement.edits for placement in placements), default=budget + 1)
                hits = {placement.contig for placement in placements if placement.edits == best}
            elif boundary_only := terminal_hits - interior_hits:
                placements = self._yara_exact_seed_placements(query, error_rate=error_rate)
                verified = {placement.contig for placement in placements if placement.edits == best}
                if hits & verified:
                    unverified = boundary_only - verified
                    hits.difference_update(allele for allele in unverified
                                           if not self._long_terminal_seed(strands, allele, best, budget))
        if self.yara_boundaries and hits and best == budget and best and not ambiguous and stride >= 17:
            if not self._has_yara_seed_extension(strands, hits, budget):
                return budget + 1, frozenset()
        return best, frozenset(name for allele in hits for name in self.names_by_sequence[allele])

    def _has_yara_seed_extension(self, strands, alleles, budget):
        read_length = len(strands[0])
        short_width = read_length // (budget + 1)
        seed_hits = sum(len(self.names_by_sequence[allele])
                        for query in strands for offset in range(0, short_width * (budget + 1), short_width)
                        for allele, _ in self._exact_positions(query[offset:offset + short_width]))
        seed_errors = 0 if seed_hits <= 300 else 1 if seed_hits < 120_000 else 2
        pieces = (budget + seed_errors + 1) // (seed_errors + 1)
        width = read_length // pieces
        for query in strands:
            for offset in range(0, pieces * width, width):
                seed = query[offset:offset + width]
                for allele in alleles:
                    reference = self.references[allele]
                    # Split a seed to find every position within its substitution budget.
                    seen = set()
                    part_count = seed_errors + 1
                    for part in range(part_count):
                        start = part * width // part_count
                        word = seed[start:(part + 1) * width // part_count]
                        position = reference.find(word, start)
                        while position >= 0:
                            anchor = position - start
                            position = reference.find(word, position + 1)
                            if anchor in seen or anchor + width > len(reference):
                                continue
                            seen.add(anchor)
                            target = reference[anchor:anchor + width]
                            if sum(a != b for a, b in zip(seed, target, strict=True)) > seed_errors:
                                continue
                            if extend_yara_seed(query, reference, offset, anchor, width, budget) is not None:
                                return True
        return False

    def _long_terminal_seed(self, strands, allele, best, budget):
        """Check saturated reads against the longer seeds used by Yara's fallback."""
        reference = self.references[allele]
        size = len(strands[0])
        start = max(0, len(reference) - size - 2 * best)
        for seed_errors in (1, 2):
            pieces = (budget + seed_errors + 1) // (seed_errors + 1)
            width = size // pieces
            for query in strands:
                for offset in range(0, pieces * width, width):
                    seed = query[offset:offset + width]
                    position = reference.find(seed, start)
                    while position >= 0:
                        match = extend_yara_seed(query, reference, offset, position, width, budget)
                        if match is not None and match[2] == best:
                            return True
                        position = reference.find(seed, position + 1)
        return False

    def read_hits(self, fastq: Path, *, error_rate: int = 3, paired: bool = False) -> dict[str, frozenset[str]]:
        mapped = {}
        with FastxFile(str(fastq)) as reads:
            for record in reads:
                _, alleles = self.best_alleles(record.sequence.encode("ascii"), error_rate=error_rate)
                if alleles:
                    name = _template_name(record.name) if paired else record.name
                    mapped[name] = mapped.get(name, frozenset()) | alleles
        return mapped

    def coverage_placements(self, read: bytes, alleles: set[str], *, error_rate: int = 3):
        """Return one coordinate per selected allele for a coverage profile."""
        if not alleles:
            return {}
        query = read.upper()
        if not query:
            return {}
        strands = query, query.translate(_RC)[::-1]
        candidates = {}
        for ref in {self.sequence_by_name[name] for name in alleles if name in self.sequence_by_name}:
            names = self.names_by_sequence[ref]
            targets = alleles.intersection(names)
            if not targets:
                continue
            reference = self.references[ref]
            starts = [(reference.find(bases), bool(reverse)) for reverse, bases in enumerate(strands)
                      if not bases.translate(None, _BASES)]
            exact = [(start, reverse) for start, reverse in starts if start >= 0]
            if exact:
                start, reverse = min(exact)
                candidates.update((name, Placement(ref, start, start + len(query), reverse, 0)) for name in targets)
        missing = alleles - candidates.keys()
        if missing:
            subset = {self.sequence_by_name[name] for name in missing if name in self.sequence_by_name}
            hits = self._yara_exact_seed_placements(query, error_rate=error_rate, reference_subset=subset)
            for hit in hits:
                for name in missing.intersection(self.names_by_sequence[hit.contig]):
                    previous = candidates.get(name)
                    if previous is None or (hit.edits, hit.start, hit.reverse) < (
                            previous.edits, previous.start, previous.reverse):
                        candidates[name] = hit
        return candidates

    def estimate_paired_library(self, first: Path, second: Path, sample_size: int = 30_000) -> Library | None:
        """Collect unambiguous physical insert sizes from exact paired placements."""
        def placements(query):
            if len(query) < 17 or query.translate(None, _BASES):
                return ()
            strands = query, query.translate(_RC)[::-1]
            return tuple(Placement(ref, pos, pos + len(query), bool(reverse), 0)
                         for reverse, bases in enumerate(strands) for ref, pos in self._exact_positions(bases))

        with FastxFile(str(first)) as left, FastxFile(str(second)) as right:
            selected = islice(zip(left, right, strict=True), sample_size)
            candidates = ((placements(mate1.sequence.encode("ascii").upper()),
                           placements(mate2.sequence.encode("ascii").upper())) for mate1, mate2 in selected)
            return estimate_library(candidates)

    def _single_best_placements(self, query, result, error_rate):
        distance, hits = result
        if len(hits) != 1:
            return ()
        if not distance and len(query) >= 17 and not query.translate(None, _BASES):
            return tuple(Placement(ref, pos, pos + len(query), bool(reverse), 0)
                         for reverse, bases in enumerate((query, query.translate(_RC)[::-1]))
                         for ref, pos in self._exact_positions(bases))
        return tuple(hit for hit in self._yara_exact_seed_placements(query, error_rate=error_rate)
                     if hit.edits == distance)

    def _screen_yara_pairs(self, batch, error_rate):
        mapped, library_pairs = [], []
        if njit is not None and self._seed_table is None:
            self._seed_table = seed_table(self._index(17))
        queries = tuple(bases for _, first, second in batch for bases in (first, second))
        candidates = candidate_reads(queries, self._seed_table, error_rate)
        for (name, first, second), first_candidate, second_candidate in zip(
            batch, candidates[::2], candidates[1::2], strict=True
        ):
            best = tuple(self.best_alleles(query, error_rate=error_rate) if search else
                         (len(query) * error_rate // 100 + 1, frozenset())
                         for query, search in ((first, first_candidate), (second, second_candidate)))
            if not best[0][1] and not best[1][1]:
                continue
            mapped.append((name, first, second, best))
            if len(best[0][1]) != 1 or len(best[1][1]) != 1:
                continue
            left = self._single_best_placements(first.upper(), best[0], error_rate)
            if len(left) == 1:
                right = self._single_best_placements(second.upper(), best[1], error_rate)
                if len(right) == 1:
                    library_pairs.append((left, right))
        return mapped, library_pairs

    def paired_read_alleles(self, first: bytes, second: bytes, library: Library, *,
                            error_rate: int = 3) -> tuple[frozenset[str], frozenset[str]]:
        """Return each end's co-optimal alleles and any pair-selected primary."""
        best = tuple(self.best_alleles(bases, error_rate=error_rate) for bases in (first, second))
        return self._pair_selected_alleles(first, second, library, best, error_rate)

    def _pair_selected_alleles(self, first, second, library, best, error_rate, *, rank_primaries=True):
        sequences = first, second
        alleles = [hits for _, hits in best]

        if all(alleles):
            if not rank_primaries:
                return alleles[0], alleles[1]
            candidates = [
                self._yara_exact_seed_placements(bases, error_rate=error_rate, pair_ranked=self.yara_boundaries)
                for bases in sequences
            ]
            # The seed extension can miss a stratum that the independent search found.
            # In that case keep the verified evidence for both ends.
            if all(matches and min(match.edits for match in matches) == distance
                   for matches, (distance, _) in zip(candidates, best, strict=True)):
                primaries = pair_placements(candidates[0], candidates[1], len(first), len(second),
                                            self.reference_lengths, library)
                for side, (primary, _) in enumerate(primaries):
                    if primary is not None:
                        primary_name = self.names_by_sequence[primary.contig][0]
                        alleles[side] = alleles[side] | {primary_name}
        elif any(alleles):
            side = 0 if alleles[0] else 1
            distance, anchor_alleles = best[side]
            query = sequences[side].upper()
            if (rank_primaries and self.yara_boundaries and len(anchor_alleles) > 1 and distance
                    and distance == len(query) * error_rate // 100
                    and not self._yara_exact_seed_placements(query, error_rate=error_rate, pair_ranked=True)):
                alleles[side] = frozenset()
            if len(anchor_alleles) == 1 and len(query) >= 17:
                if distance:
                    placements = self._yara_exact_seed_placements(query, error_rate=error_rate)
                else:
                    strands = query, query.translate(_RC)[::-1]
                    placements = (
                        Placement(ref, pos, pos + len(query), bool(reverse), 0)
                        for reverse, bases in enumerate(strands)
                        for ref, pos in self._exact_positions(bases)
                    )
                anchors = [match for match in placements if match.edits == distance
                           and anchor_alleles.intersection(self.names_by_sequence[match.contig])]
                if len(anchors) == 1 and recover_mate(
                    anchors[0], sequences[1 - side], self.references[anchors[0].contig], library,
                    error_rate=error_rate,
                ) is not None:
                    alleles[1 - side] = anchor_alleles
        return alleles[0], alleles[1]

    def _paired_results(self, templates, library, error_rate, workers):
        if workers == 1:
            for batch in iter(lambda: list(islice(templates, _PAIR_BATCH_SIZE)), []):
                yield from _align_pairs(self, error_rate, batch, library)
            return
        batches = iter(lambda: list(islice(templates, _PAIR_BATCH_SIZE)), [])
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                                 initializer=_init_pair_worker, initargs=(self, error_rate)) as pool:
            while window := list(islice(batches, workers * 2)):
                for result in pool.map(_align_pair_batch, ((batch, library) for batch in window)):
                    yield from result

    def _yara_paired_results(self, templates, error_rate, workers, library_blocks, coverage_reads=None):
        executor = (ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                                        initializer=_init_pair_worker, initargs=(self, error_rate))
                    if workers > 1 else nullcontext())
        rescue_library = None
        with executor as pool:
            while block := list(islice(templates, YARA_LIBRARY_BATCH)):
                batches = [block[i:i + _PAIR_BATCH_SIZE] for i in range(0, len(block), _PAIR_BATCH_SIZE)]
                screened = (pool.map(_screen_pair_batch, batches) if pool is not None
                            else (self._screen_yara_pairs(batch, error_rate) for batch in batches))
                mapped, estimates = zip(*screened, strict=True)
                if coverage_reads is not None:
                    coverage_reads.add(block, {row[0] for batch in mapped for row in batch})
                library = estimate_library(pair for group in estimates for pair in group)
                library_blocks.append(library)
                # Verification retains the latest insert distribution even when this batch cannot re-estimate it.
                rescue_library = library or rescue_library
                jobs = ((batch, library, rescue_library) for batch in mapped)
                results = (pool.map(_finish_yara_batch, jobs) if pool is not None
                           else (_finish_screened_pairs(self, error_rate, *job) for job in jobs))
                for result in results:
                    yield from result

    def read_paired_hits(self, first: Path, second: Path, library: Library | None, *, error_rate: int = 3,
                         workers: int = 1, library_blocks: list[Library | None] | None = None,
                         coverage_reads=None):
        if workers < 1:
            raise ValueError("HLA alignment workers must be positive")
        if not 0 <= error_rate <= 10:
            raise ValueError("HLA alignment error rate must be an integer percentage between 0 and 10")
        mapped = ({}, {})
        templates = _paired_templates(first, second)
        if library is None and self.yara_boundaries:
            library_blocks = [] if library_blocks is None else library_blocks
            results = self._yara_paired_results(templates, error_rate, workers, library_blocks, coverage_reads)
        else:
            if coverage_reads is not None:
                coverage_reads._discard()
            results = self._paired_results(templates, library, error_rate, workers)
        for name, hits in results:
            for side, alleles in enumerate(hits):
                if alleles:
                    mapped[side][name] = mapped[side].get(name, frozenset()) | alleles
        return mapped
