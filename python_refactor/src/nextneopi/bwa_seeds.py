"""Small-reference FM index and first-pass SMEM discovery for BWA comparison."""

from bisect import bisect_right
from codecs import charmap_decode
from collections import Counter
from contextlib import ExitStack
from dataclasses import dataclass
from mmap import ACCESS_READ, mmap
from pathlib import Path
from struct import unpack_from

try:
    import numpy as np
    from numba import njit, types
    from numba.extending import intrinsic, overload, register_jitable
except ImportError:
    njit = register_jitable = None


_ALPHABET = "ACGT"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_BASE_INDEX = {base: i for i, base in enumerate(_ALPHABET)}
_OCC_MASK = tuple(sum(1 << (32 * (pos // 16) + 30 - 2 * (pos % 16)) for pos in range(prefix))
                  for prefix in range(129))
_CODE_WORDS = tuple(sum(base << (2 * position) for position in range(128)) for base in range(4))
_PACKED_BASES = tuple("".join(_ALPHABET[(value >> shift) & 3] for shift in (6, 4, 2, 0))
                      for value in range(256))
_PACKED_DECODE = dict(enumerate(_PACKED_BASES))


def _bit_count(value):
    return int(value).bit_count()


if njit is not None:
    @intrinsic
    def _compiled_bit_count(typing_context, value_type):
        signature = types.int64(types.int64)

        def emit(context, builder, signature, operands):
            return builder.ctpop(operands[0])

        return signature, emit

    @overload(_bit_count, inline="always")
    def _overload_bit_count(value):
        return lambda value: _compiled_bit_count(value)


def _packed_word_count(word, base, start, width):
    delta = np.int64(word) ^ (base * 0x55555555)
    matches = ~(delta | (delta >> 1)) & 0x55555555
    matches >>= 32 - 2 * (start + width)
    matches &= (1 << (2 * width)) - 1
    return _bit_count(matches)


def _packed_rank(words, size: int, primary: int, totals, prefix: int, base: int) -> int:
    if prefix >= size + 1:
        return totals[base]
    physical = prefix - (prefix > primary)
    if physical == size:
        return totals[base]
    block, width = divmod(physical, 128)
    offset = block * 16
    checkpoint = np.int64(words[offset + 2 * base]) | (np.int64(words[offset + 2 * base + 1]) << 32)
    for step in range(0, width, 16):
        checkpoint += _packed_word_count(words[offset + 8 + step // 16], base, 0, min(16, width - step))
    return checkpoint


def _packed_extend(words, size, primary, totals, first, start, stop, code):
    base_offset = 1 + first[code]
    if start == 0 and stop == size + 1:
        return base_offset, base_offset + totals[code]
    lo = base_offset + _packed_rank(words, size, primary, totals, start, code)
    physical = start - (start > primary)
    width = stop - (stop > primary) - physical
    if width == 0:
        return lo, lo
    within = physical & 15
    if within + width <= 16:
        block, word = divmod(physical >> 4, 8)
        count = _packed_word_count(words[block * 16 + 8 + word], code, within, width)
        return lo, lo + count
    block, offset = divmod(physical, 128)
    if offset + width <= 128:
        # Both ends share one checkpoint. Count only the span between them.
        word = block * 16 + 8 + (offset >> 4)
        first_width = 16 - within
        count = _packed_word_count(words[word], code, within, first_width)
        remaining = width - first_width
        for step in range(0, remaining, 16):
            count += _packed_word_count(words[word + 1 + (step >> 4)], code, 0, min(16, remaining - step))
        return lo, lo + count
    return lo, base_offset + _packed_rank(words, size, primary, totals, stop, code)


def _packed_count(words, size, primary, totals, start, stop, code):
    physical = start - (start > primary)
    width = stop - (stop > primary) - physical
    if width == 0:
        return 0
    block, offset = divmod(physical, 128)
    if offset + width > 128:
        return (_packed_rank(words, size, primary, totals, stop, code) -
                _packed_rank(words, size, primary, totals, start, code))
    word = block * 16 + 8 + (offset >> 4)
    from_bit = offset & 15
    count = _packed_word_count(words[word], code, from_bit, min(16 - from_bit, width))
    for step in range(16 - from_bit, width, 16):
        word += 1
        count += _packed_word_count(words[word], code, 0, min(16, width - step))
    return count


def _packed_position(words, samples, size, primary, first, stride, row):
    walked = 0
    while row & (stride - 1):
        if row == primary:
            row = 0
        else:
            # The inverse LF step already knows the block and current packed word.
            physical = row - (row > primary)
            block, within = divmod(physical, 128)
            offset, word_index = block * 16, within >> 4
            word = words[offset + 8 + word_index]
            base = (word >> (30 - 2 * (within % 16))) & 3
            checkpoint = np.int64(words[offset + 2 * base]) | (np.int64(words[offset + 2 * base + 1]) << 32)
            for prior in range(word_index):
                checkpoint += _packed_word_count(words[offset + 8 + prior], base, 0, 16)
            row = first[base] + checkpoint + _packed_word_count(word, base, 0, (within & 15) + 1)
        walked += 1
    if row == 0:
        return walked - 1 if walked else size
    return walked + np.int64(samples[row // stride])


def _packed_positions(words, samples, size, primary, first, stride, begin, end, step):
    return [_packed_position(words, samples, size, primary, first, stride, row)
            for row in range(begin, end, step)]


if njit is not None:
    _packed_word_count = register_jitable(_packed_word_count)
    _packed_count = register_jitable(_packed_count)
    _packed_rank = register_jitable(_packed_rank)
    _packed_extend = njit(cache=True, nogil=True)(_packed_extend)
    _packed_position = register_jitable(_packed_position)
    _packed_positions = njit(cache=True, nogil=True)(_packed_positions)
    _packed_position_fast = njit(cache=True, nogil=True)(_packed_position)


def _suffix_array(text: str) -> list[int]:
    order = list(range(len(text)))
    rank = list(map(ord, text))
    width = 1
    while width < len(text):
        def key(i):
            return rank[i], rank[i + width] if i + width < len(text) else -1

        order.sort(key=key)
        next_rank = [0] * len(text)
        for previous, current in zip(order, order[1:]):
            next_rank[current] = next_rank[previous] + (key(previous) != key(current))
        rank = next_rank
        if rank[order[-1]] == len(text) - 1:
            break
        width *= 2
    return order


@dataclass(frozen=True)
class Seed:
    start: int
    end: int
    hits: tuple[tuple[str, str, int], ...]


class FmIndex:
    """Index a small A/C/G/T reference. Hit positions are 1-based like bwa fastmap."""

    def __init__(self, contigs: list[tuple[str, str]]):
        self.names = []
        self.offsets = []
        offset = 0
        for name, sequence in contigs:
            if not sequence or set(sequence.upper()) - set(_ALPHABET):
                raise ValueError(f"{name}: expected a nonempty A/C/G/T reference")
            self.names.append(name)
            self.offsets.append(offset)
            offset += len(sequence)
        if not offset:
            raise ValueError("empty reference")
        self.length = offset
        forward = "".join(sequence.upper() for _, sequence in contigs)
        self._reference = forward
        text = forward + forward.translate(_COMPLEMENT)[::-1] + "$"
        self.suffix_array = _suffix_array(text)
        self.bwt = "".join(text[i - 1] for i in self.suffix_array)
        self._primary = self.bwt.index("$")
        counts = Counter(text)
        self.first = {}
        total = counts["$"]
        self.occurrences = {base: [] for base in _ALPHABET}
        for base in _ALPHABET:
            self.first[base] = total
            total += counts[base]
        for position, base in enumerate(self.bwt):
            if base != "$":
                self.occurrences[base].append(position)

    def _extend(self, interval, base):
        locations = self.occurrences.get(base)
        if locations is None:
            return 0, 0
        left, right = interval
        first = self.first[base]
        return first + bisect_right(locations, left - 1), first + bisect_right(locations, right - 1)

    def interval(self, pattern: str) -> tuple[int, int]:
        """Return the half-open suffix-array interval for an exact match."""
        interval = (0, self.length * 2 + 1)
        for base in reversed(pattern.upper()):
            interval = self._extend(interval, base)
            if interval[0] == interval[1]:
                break
        return interval

    def position(self, row: int) -> int:
        return self.suffix_array[row]

    def positions(self, rows: range):
        return map(self.position, rows)

    def _forward_slice(self, begin: int, end: int) -> str:
        return self._reference[begin:end]

    def contig_bounds(self, contig: int, reverse: bool) -> tuple[int, int]:
        start = self.offsets[contig]
        stop = self.offsets[contig + 1] if contig + 1 < len(self.offsets) else self.length
        return (2 * self.length - stop, 2 * self.length - start) if reverse else (start, stop)

    def reference_slice(self, begin: int, end: int) -> str:
        if begin < self.length < end or not 0 <= begin <= end <= self.length * 2:
            raise ValueError("Reference slice must stay inside one packed strand")
        if begin >= self.length:
            return self._forward_slice(2 * self.length - end, 2 * self.length - begin).translate(_COMPLEMENT)[::-1]
        return self._forward_slice(begin, end)

    def _hits(self, interval, length):
        left, right = interval
        for position in self.positions(range(left, right)):
            strand = "+"
            if position >= self.length:
                position = 2 * self.length - position - length
                strand = "-"
            if position < 0:
                raise ValueError("seed crosses the packed reference boundary")
            contig = bisect_right(self.offsets, position) - 1
            yield self.names[contig], strand, position - self.offsets[contig] + 1

    def smems(self, query: str, minimum_length: int = 19) -> list[Seed]:
        """Find exact intervals not strictly contained in any other query interval."""
        if minimum_length < 1:
            raise ValueError("minimum seed length must be positive")
        query = query.upper()
        seeds = []
        earliest_start = len(query)
        # The longest exact suffix ending at each position dominates every
        # shorter suffix there. A later end can dominate that suffix in turn.
        for end in range(len(query), minimum_length - 1, -1):
            start = end
            interval = (0, len(self.suffix_array))
            while start:
                extension = self._extend(interval, query[start - 1])
                if extension[0] == extension[1]:
                    break
                interval = extension
                start -= 1
            if end - start >= minimum_length and start < earliest_start:
                seeds.append(Seed(start, end, tuple(self._hits(interval, end - start))))
                earliest_start = start
        return seeds[::-1]


def packed_index_prefix(hint: Path) -> Path:
    wide = Path(f"{hint}.64")
    return wide if Path(f"{wide}.bwt").is_file() else hint


def _alternate_contigs(path: Path, names: list[str]) -> frozenset[str]:
    if not path.is_file():
        return frozenset()
    known = set(names)
    result = set()
    with path.open("rb") as records:
        for record in records:
            # BWA uses the first tab-terminated SAM field, or a name on its own line.
            if record.startswith(b"@") or (b"\t" not in record and not record.endswith((b"\r", b"\n"))):
                continue
            name = record.split(b"\t", 1)[0].rstrip(b"\r\n").decode("utf-8", errors="surrogateescape")
            if name in known:
                result.add(name)
    return frozenset(result)


class PackedFmIndex(FmIndex):
    """Read the x86-64 BWA 0.7.x packed BWT, rank checkpoints, and sampled suffix array."""

    def __init__(self, prefix: Path):
        prefix = str(packed_index_prefix(prefix))
        self.names, self.offsets = [], []
        with Path(prefix + ".ann").open(encoding="utf-8") as annotation:
            length, contigs, _ = map(int, annotation.readline().split())
            for _ in range(contigs):
                _, name, *_ = annotation.readline().split()
                position, _, _ = map(int, annotation.readline().split())
                self.names.append(name)
                self.offsets.append(position)
        self.length = length
        self.alt_contigs = _alternate_contigs(Path(prefix + ".alt"), self.names)
        with ExitStack() as handles:
            bwt = handles.enter_context(Path(prefix + ".bwt").open("rb"))
            sa = handles.enter_context(Path(prefix + ".sa").open("rb"))
            pac = handles.enter_context(Path(prefix + ".pac").open("rb"))
            self._bwt = handles.enter_context(mmap(bwt.fileno(), 0, access=ACCESS_READ))
            self._sa = handles.enter_context(mmap(sa.fileno(), 0, access=ACCESS_READ))
            self._pac = handles.enter_context(mmap(pac.fileno(), 0, access=ACCESS_READ))
            self._primary, *totals = unpack_from("<5Q", self._bwt)
            sa_primary, *sa_totals, stride, size = unpack_from("<7Q", self._sa)
            if (sa_primary, sa_totals, size) != (self._primary, totals, length * 2) or size != totals[-1]:
                raise ValueError("BWA's packed BWT, suffix array and reference metadata do not agree")
            if not stride or stride & (stride - 1):
                raise ValueError("BWA suffix-array sampling requires a power-of-two stride")
            self._first = (0, *totals[:-1])
            self._total = tuple(end - start for end, start in zip(totals, self._first, strict=True))
            self._stride = stride
            self._size = size
            self._words = np.frombuffer(self._bwt, dtype="<u4", offset=40) if njit is not None else None
            self._samples = np.frombuffer(self._sa, dtype="<u8", offset=48) if njit is not None else None
            self._reference_words = np.frombuffer(self._pac, dtype=np.uint8) if njit is not None else None
            self._compiled_offsets = np.asarray(self.offsets, dtype=np.int64) if njit is not None else None
            self._handles = handles.pop_all()

    def __enter__(self):
        return self

    def __exit__(self, *exception):
        self._words = self._samples = self._reference_words = None
        self._handles.close()

    def rank_arguments(self):
        if self._words is not None:
            return self._words, self._size, self._primary, self._total, self._first
        return None

    def seed_buffers(self):
        """Expose borrowed packed buffers without requiring a JIT compiler."""
        words = self._words if self._words is not None else np.frombuffer(self._bwt, dtype="<u4", offset=40)
        samples = self._samples if self._samples is not None else np.frombuffer(self._sa, dtype="<u8", offset=48)
        reference = self._reference_words if self._reference_words is not None else np.frombuffer(self._pac, dtype=np.uint8)
        offsets = self._compiled_offsets if self._compiled_offsets is not None else np.asarray(self.offsets, dtype=np.int64)
        return words, samples, reference, offsets, self._size, self._primary, self._stride, self._first, self._total

    def _rank(self, prefix: int, base: int) -> int:
        if prefix >= self._size + 1:
            return self._total[base]
        physical = prefix - (prefix > self._primary)
        if physical == self._size:
            return self._total[base]
        block, width = divmod(physical, 128)
        offset = 40 + block * 64
        checkpoint, = unpack_from("<Q", self._bwt, offset + 8 * base)
        if not width:
            return checkpoint
        packed = int.from_bytes(self._bwt[offset + 32:offset + 64], "little")
        delta = packed ^ _CODE_WORDS[base]
        return checkpoint + ((~(delta | (delta >> 1))) & _OCC_MASK[width]).bit_count()

    def _extend(self, interval, base):
        code = _BASE_INDEX.get(base)
        if code is None:
            return 0, 0
        start, stop = interval
        if self._words is not None:
            return _packed_extend(self._words, self._size, self._primary, self._total, self._first, start, stop, code)
        first = 1 + self._first[code]
        return first + self._rank(start, code), first + self._rank(stop, code)

    def _previous(self, row: int) -> int:
        if row == self._primary:
            return 0
        index = row - (row > self._primary)
        block, within = divmod(index, 128)
        packed, = unpack_from("<I", self._bwt, 72 + 64 * block + 4 * (within // 16))
        base = (packed >> (30 - 2 * (within % 16))) & 3
        return self._first[base] + self._rank(row + 1, base)

    def position(self, row: int) -> int:
        if not 0 <= row <= self._size:
            raise IndexError(row)
        if self._words is not None:
            return _packed_position_fast(self._words, self._samples, self._size, self._primary,
                                         self._first, self._stride, row)
        offset = 0
        while row % self._stride:
            row = self._previous(row)
            offset += 1
        if row == 0:
            return offset - 1 if offset else self._size
        sample, = unpack_from("<Q", self._sa, 48 + 8 * (row // self._stride))
        return offset + sample

    def positions(self, rows: range):
        if self._words is None or len(rows) < 4:
            return super().positions(rows)
        return _packed_positions(self._words, self._samples, self._size, self._primary,
                                 self._first, self._stride, rows.start, rows.stop, rows.step)

    def _forward_slice(self, begin: int, end: int) -> str:
        sequence, _ = charmap_decode(self._pac[begin // 4:(end + 3) // 4], "strict", _PACKED_DECODE)
        offset = begin % 4
        return sequence[offset:offset + end - begin]
