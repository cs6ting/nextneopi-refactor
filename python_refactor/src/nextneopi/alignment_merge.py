"""Merge query-name aligned records back onto their original reads.

This is the first, deliberately bounded, Python port of Picard's
``MergeBamAlignment``.  It covers absent and single primary alignments for
fragments or pairs, with an experimental MostDistant mode for multiple hits.
"""

from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import chain, groupby, zip_longest
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam


_COMPLEMENT = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")
_MATCH = (0, 7, 8)
_QUERY = (*_MATCH, 1, 4)
_REFERENCE = (*_MATCH, 2, 3)


class UnsupportedMergeError(ValueError):
    """Raised before output when an unvalidated Picard merger branch is used."""


def _range_records(reads, bounds):
    if bounds is None:
        yield from reads.fetch(until_eof=True)
        return
    start, stop = bounds
    reads.seek(start)
    if stop is None:
        yield from reads.fetch(until_eof=True)
        return
    while reads.tell() < stop:
        yield next(reads)


def _groups(reads: pysam.AlignmentFile, bounds=None) -> Iterator[tuple[str, list[pysam.AlignedSegment]]]:
    previous: str | None = None
    for name, records in groupby(_range_records(reads, bounds), key=lambda read: read.query_name):
        if previous is not None and name < previous:
            raise ValueError("input records are not in lexicographic query-name order")
        previous = name
        yield name, list(records)


def _reverse_read(read: pysam.AlignedSegment) -> None:
    sequence = read.query_sequence
    qualities = read.query_qualities
    if sequence is not None:
        read.query_sequence = sequence.translate(_COMPLEMENT)[::-1]
    if qualities is not None:
        read.query_qualities = qualities[::-1]
    for tag in ("OQ", "U2", "E2", "SQ"):
        if read.has_tag(tag):
            value = read.get_tag(tag)
            if tag in ("E2", "SQ"):
                if not isinstance(value, str):
                    raise UnsupportedMergeError(f"{read.query_name}: unsupported {tag} tag encoding")
                value = value.translate(_COMPLEMENT)
            read.set_tag(tag, value[::-1])


def _copy_alignment(
    original: pysam.AlignedSegment,
    alignment: pysam.AlignedSegment | None,
    retained_tags: frozenset[str],
    output_header: pysam.AlignmentHeader,
    program_id: str | None,
) -> pysam.AlignedSegment:
    read = pysam.AlignedSegment.fromstring(original.to_string(), output_header)
    if program_id is not None:
        read.set_tag("PG", program_id)
    if alignment is None:
        return read
    for tag, value, value_type in alignment.get_tags(with_value_type=True):
        if (tag[0] not in "XYZ" and not tag[0].islower()) or tag in retained_tags:
            read.set_tag(tag, value, value_type=None if value_type == "B" else value_type)

    read.is_unmapped = alignment.is_unmapped
    read.reference_id = alignment.reference_id
    read.reference_start = alignment.reference_start
    read.is_reverse = alignment.is_reverse
    read.is_secondary = alignment.is_secondary
    read.is_supplementary = alignment.is_supplementary
    read.is_proper_pair = alignment.is_proper_pair
    if not alignment.is_unmapped:
        read.cigartuples = alignment.cigartuples
        read.mapping_quality = alignment.mapping_quality
    if read.is_reverse:
        _reverse_read(read)
    return read


def _five_prime(read: pysam.AlignedSegment) -> int:
    if not read.is_reverse:
        return read.reference_start
    end = read.reference_end
    # BAM fetch gives an insertion-only alignment one indexable base. Picard's
    # insert size uses its zero-length reference span instead.
    if end == read.reference_start + 1 and not any(op in (0, 2, 3, 7, 8) for op, _ in read.cigartuples):
        end -= 1
    return end - 1


def _set_mates(first: pysam.AlignedSegment, second: pysam.AlignedSegment, add_mate_cigar: bool) -> None:
    first.mate_is_unmapped = second.is_unmapped
    second.mate_is_unmapped = first.is_unmapped
    first.mate_is_reverse = second.is_reverse
    second.mate_is_reverse = first.is_reverse

    for read, mate in ((first, second), (second, first)):
        if mate.is_unmapped:
            if read.is_unmapped:
                read.reference_id = read.reference_start = -1
            read.next_reference_id = read.reference_id
            read.next_reference_start = read.reference_start
            read.set_tag("MC", None)
            read.set_tag("MQ", None)
        else:
            read.next_reference_id = mate.reference_id
            read.next_reference_start = mate.reference_start
            if read.is_unmapped:
                read.reference_id = mate.reference_id
                read.reference_start = mate.reference_start
            if add_mate_cigar:
                read.set_tag("MC", mate.cigarstring)
            else:
                read.set_tag("MC", None)
            read.set_tag("MQ", mate.mapping_quality)

    first.template_length = second.template_length = 0
    if not first.is_unmapped and not second.is_unmapped and first.reference_id == second.reference_id:
        first_five_prime = _five_prime(first)
        second_five_prime = _five_prime(second)
        length = abs(second_five_prime - first_five_prime) + 1
        # Picard calls setMateInfo with mate two first, so it receives the positive length on a tie.
        if first_five_prime < second_five_prime:
            first.template_length, second.template_length = length, -length
        else:
            first.template_length, second.template_length = -length, length


def _validate_original(name: str, records: list[pysam.AlignedSegment]) -> None:
    if len(records) == 1 and not records[0].is_paired:
        return
    if (len(records) == 2 and all(read.is_paired for read in records)
            and records[0].is_read1 and records[1].is_read2):
        return
    raise ValueError(f"{name}: unaligned records must be one fragment or an ordered read pair")


def _alignment_ends(name: str, records: list[pysam.AlignedSegment], paired: bool) -> tuple:
    if any(read.is_secondary or read.is_supplementary for read in records):
        raise UnsupportedMergeError(f"{name}: multi-hit or supplementary alignment")
    if not paired:
        if len(records) > 1:
            raise UnsupportedMergeError(f"{name}: multiple fragment alignments")
        return (records[0] if records else None,)
    first = [read for read in records if read.is_read1]
    second = [read for read in records if read.is_read2]
    if len(first) > 1 or len(second) > 1 or len(first) + len(second) != len(records):
        raise UnsupportedMergeError(f"{name}: multiple or unlabelled paired alignments")
    return (first[0] if first else None, second[0] if second else None)


class _MostDistant:
    """Select primary hits using Picard's per-stream Java Random seed."""

    def __init__(self):
        self.seed = 1 ^ 0x5DEECE66D

    def _bits(self, width):
        self.seed = (self.seed * 0x5DEECE66D + 11) & ((1 << 48) - 1)
        return self.seed >> (48 - width)

    def _pick(self, candidates, score):
        best = []
        best_score = None
        for candidate in candidates:
            rank = score(candidate)
            if best_score is None or rank > best_score:
                best, best_score = [candidate], rank
            elif rank == best_score:
                best.append(candidate)
        size = len(best)
        if not size:
            return None
        bits = self._bits(31)
        if size & (size - 1) == 0:
            return best[(size * bits) >> 31]
        while bits - bits % size + size - 1 >= 1 << 31:
            bits = self._bits(31)
        return best[bits % size]

    @staticmethod
    def _mapq(read):
        return 1 if read.mapping_quality == 255 else 100 * read.mapping_quality

    def _pair_score(self, pair):
        first, second = pair
        distance = max(first.reference_end, second.reference_end) - min(first.reference_start, second.reference_start)
        return distance, self._mapq(first) + self._mapq(second)

    def arrange(self, ends):
        if max(map(len, ends)) <= 1:
            for reads in ends:
                if reads:
                    reads[0].is_secondary = False
                    reads[0].set_tag("HI", None)
            return
        chosen = None
        if len(ends) == 2:
            first_by_ref = {}
            for read in ends[0]:
                first_by_ref.setdefault(read.reference_id, []).append(read)
            chosen = self._pick(((first, second) for second in ends[1]
                                 for first in first_by_ref.get(second.reference_id, ())), self._pair_score)
        if chosen is None:
            chosen = [self._pick(reads, self._mapq) for reads in ends]
        for reads, primary in zip(ends, chosen, strict=True):
            for index, read in enumerate(reads):
                read.is_secondary = read is not primary
                if read is primary:
                    primary_index = index
            if primary is not None:
                reads.insert(0, reads.pop(primary_index))


def _most_distant_hits(name, records, paired, strategy):
    ends = [[] for _ in range(2 if paired else 1)]
    supplementary = [[] for _ in ends]
    for read in records:
        if read.is_unmapped or not any(op in _MATCH for op, _ in read.cigartuples or ()):
            continue
        if read.is_paired != paired or (paired and read.is_read1 == read.is_read2):
            raise ValueError(f"{name}: alignment has incompatible pair flags")
        index = int(paired and read.is_read2)
        read.cigartuples = [(4 if op == 5 else op, size) for op, size in read.cigartuples]
        (supplementary if read.is_supplementary else ends)[index].append(read)
    if not any(ends):
        return [tuple(None for _ in ends)], [[] for _ in ends]
    strategy.arrange(ends)
    if paired and all(len(end) > 1 for end in ends):
        ends[1][1:1] = [None] * (len(ends[0]) - 1)
    return zip_longest(*ends), supplementary


def _overclipped(read):
    cigar = read.cigartuples
    clips = sum(op == 4 for op, _ in groupby(op for op, _ in cigar))
    return clips >= 2 and sum(size for op, size in cigar if op in (*_MATCH, 1)) < 32


def _add_soft_clip(cigar, size, left):
    if not size:
        return
    index = 0 if left else -1
    if cigar[index][0] == 4:
        cigar[index] = (4, cigar[index][1] + size)
    else:
        cigar.insert(0 if left else len(cigar), (4, size))


def _soft_clip_after(cigar, keep):
    """Keep a prefix of query bases and turn the remainder into a soft clip."""
    clipped = sum(size for op, size in cigar if op in _QUERY) - keep
    result = []
    for op, size in cigar:
        consumed = size if op in _QUERY else 0
        if consumed < keep:
            result.append((op, size))
            keep -= consumed
            continue
        if op in _MATCH and keep:
            result.append((op, keep))
        elif op in _QUERY:
            clipped += keep
        if result:
            _add_soft_clip(result, clipped, False)
        else:
            result.append((4, clipped))
        break
    return result


def _unmap(read, *, reset):
    read.is_unmapped = True
    read.mapping_quality = 0
    read.cigartuples = None
    if reset:
        read.reference_id = read.reference_start = -1
        read.is_proper_pair = read.is_reverse = read.is_secondary = read.is_supplementary = False
        for tag in ("NM", "MD", "UQ"):
            read.set_tag(tag, None)


def _prepare_cigar(read, alignment):
    cigar = read.cigartuples
    ref_length = read.header.get_reference_length(read.reference_name)
    if read.reference_start >= ref_length:
        _unmap(read, reset=True)
        return
    overhang = read.reference_end - ref_length
    if overhang > 0:
        keep = sum(size for op, size in cigar if op in _QUERY) - overhang
        if cigar[-1][0] == 4:
            keep -= cigar[-1][1]
        cigar = _soft_clip_after(cigar, max(0, keep))
    missing = read.query_length - sum(size for op, size in alignment.cigartuples if op in _QUERY)
    if missing < 0:
        raise ValueError(f"{read.query_name}: alignment CIGAR exceeds original read length")
    _add_soft_clip(cigar, missing, read.is_reverse)
    read.cigartuples = cigar
    if not any(op in _MATCH for op, _ in cigar):
        _unmap(read, reset=True)


def _query_position(read, position):
    cigar = read.cigartuples
    ref = read.reference_start - (cigar[0][1] if cigar[0][0] == 4 else 0)
    query = 0
    if position < ref:
        return 0
    for op, size in cigar:
        if op in _REFERENCE or op == 4:
            if position < ref + size:
                return query + (position - ref + 1 if op in _QUERY else 0)
            ref += size
        if op in _QUERY:
            query += size
    return 0


def _clip_overlapping(first, second):
    if (first.is_unmapped or second.is_unmapped or first.is_reverse == second.is_reverse
            or first.reference_id != second.reference_id
            or max(first.reference_start, second.reference_start) >= min(first.reference_end, second.reference_end)):
        return
    positive, negative = (second, first) if first.is_reverse else (first, second)
    positive_keep = _query_position(positive, negative.reference_end - 1)
    negative_clip = _query_position(negative, positive.reference_start - 1)
    for read, keep in ((positive, positive_keep), (negative, negative.query_length - negative_clip)):
        if 0 < keep < read.query_length:
            old = read.cigartuples
            oriented = old[::-1] if read.is_reverse else old
            new = _soft_clip_after(oriented, keep)
            removed = (sum(size for op, size in old if op in _REFERENCE)
                       - sum(size for op, size in new if op in _REFERENCE))
            read.cigartuples = new[::-1] if read.is_reverse else new
            if read.is_reverse:
                read.reference_start += removed
            if removed:
                for tag in ("NM", "MD", "UQ"):
                    read.set_tag(tag, None)
            if not any(op in _MATCH for op, _ in new):
                _unmap(read, reset=True)


def _merge_hits(originals, hits, supplementary, copy, add_mate_cigar, most_distant, clip_overlaps):
    def transfer(original, alignment):
        read = copy(original, alignment)
        if most_distant and alignment is not None:
            _prepare_cigar(read, alignment)
            if contaminated and not read.is_unmapped:
                nm = alignment.get_tag("NM") if alignment.has_tag("NM") else ""
                read.set_tag("OA", f"{alignment.reference_name},{alignment.reference_start + 1},"
                                    f"{alignment.cigarstring},{alignment.mapping_quality},{nm};")
                comment = read.get_tag("CO") + " | " if read.has_tag("CO") else ""
                read.set_tag("CO", comment + "Cross-species contamination")
                _unmap(read, reset=False)
        return read

    for index, hit in enumerate(hits):
        if index == 0:
            contaminated = most_distant and any(read is not None and _overclipped(read) for read in hit)
        merged = [transfer(original, read) for original, read in zip(originals, hit, strict=True)]
        if len(merged) == 2:
            if most_distant and clip_overlaps:
                _clip_overlapping(*merged)
            _set_mates(*merged, add_mate_cigar)
        if index == 0:
            primary = merged
        yield from (read for read in merged if index == 0 or not read.is_unmapped)
    for index, records in enumerate(supplementary):
        for alignment in records:
            read = transfer(originals[index], alignment)
            if read.is_unmapped:
                continue
            if len(originals) == 2:
                mate = primary[1 - index]
                read.next_reference_id = mate.reference_id
                read.next_reference_start = mate.reference_start
                read.mate_is_reverse = mate.is_reverse
                read.mate_is_unmapped = mate.is_unmapped
                read.template_length = -mate.template_length
                read.set_tag("MC", mate.cigarstring if add_mate_cigar and not mate.is_unmapped else None)
            yield read


def merge_single_alignments(
    unaligned_bam: Path,
    aligned_bam: Path,
    output: Path,
    *,
    attributes_to_retain: tuple[str, ...] = ("X0",),
    add_mate_cigar: bool = True,
    threads: int = 1,
    most_distant: bool = False,
    clip_overlaps: bool = True,
    reference_dictionary: Path | None = None,
    _offsets=None,
    _seed: int | None = None,
) -> None:
    """Stream a query-name BAM merge with optional MostDistant selection."""
    with (pysam.AlignmentFile(str(unaligned_bam), check_sq=False) as originals,
          pysam.AlignmentFile(str(aligned_bam), check_sq=False) as alignments):
        # Picard takes the reference dictionary and aligner metadata from the aligned
        # file, but the read groups from the unaligned BAM.
        header = alignments.header.to_dict()
        header.setdefault("HD", {})["SO"] = "queryname"
        if reference_dictionary is not None:
            reference_sequences = pysam.AlignmentHeader.from_text(reference_dictionary.read_text()).to_dict()["SQ"]
            aligned_sequences = header.get("SQ", [])
            if [(sq["SN"], sq["LN"]) for sq in reference_sequences] != [
                    (sq["SN"], sq["LN"]) for sq in aligned_sequences]:
                raise ValueError("aligned BAM and reference dictionary disagree on sequence names, order or lengths")
            for aligned_sq, reference_sq in zip(aligned_sequences, reference_sequences, strict=True):
                if "M5" in aligned_sq and "M5" in reference_sq and aligned_sq["M5"] != reference_sq["M5"]:
                    raise ValueError(f"{aligned_sq['SN']}: aligned BAM and reference dictionary MD5 disagree")
            header["SQ"] = [reference_sq | aligned_sq for aligned_sq, reference_sq
                            in zip(aligned_sequences, reference_sequences, strict=True)]
        read_groups = originals.header.to_dict().get("RG")
        if read_groups is not None:
            header["RG"] = read_groups
        output_header = pysam.AlignmentHeader.from_dict(header)
        programs = header.get("PG", [])
        program_id = programs[0]["ID"] if len(programs) == 1 else None

        retained = frozenset(attributes_to_retain)
        strategy = _MostDistant()
        if _seed is not None:
            strategy.seed = _seed
        original_bounds, aligned_bounds = _offsets if _offsets is not None else (None, None)

        def copy(original, alignment):
            return _copy_alignment(original, alignment, retained, output_header, program_id)

        with TemporaryDirectory(prefix=".merge-alignment-", dir=output.parent) as temporary:
            staged = Path(temporary) / output.name
            with pysam.AlignmentFile(str(staged), "wb", header=output_header, threads=threads) as target:
                aligned_groups = iter(_groups(alignments, aligned_bounds))
                next_aligned = next(aligned_groups, None)
                for name, source_records in _groups(originals, original_bounds):
                    _validate_original(name, source_records)
                    if next_aligned is not None and next_aligned[0] < name:
                        raise ValueError(f"aligned input has no original record for {next_aligned[0]}")
                    if next_aligned is not None and next_aligned[0] == name:
                        aligned_records = next_aligned[1]
                        next_aligned = next(aligned_groups, None)
                    else:
                        aligned_records = []
                    paired = source_records[0].is_paired
                    if most_distant:
                        hits, supplementary = _most_distant_hits(name, aligned_records, paired, strategy)
                    else:
                        hits = [_alignment_ends(name, aligned_records, paired)]
                        supplementary = []
                    for read in _merge_hits(source_records, hits, supplementary, copy, add_mate_cigar,
                                            most_distant, clip_overlaps):
                        target.write(read)
                if next_aligned is not None:
                    raise ValueError(f"aligned input has no original record for {next_aligned[0]}")
            staged.replace(output)


def _record_offsets(bam):
    """Yield positions before decoding each record."""
    while True:
        offset = bam.tell()
        record = next(bam, None)
        if record is None:
            return
        yield offset, record


def _original_shards(bam, records_per_shard):
    """Yield the next template boundary without asking htslib for every offset."""
    count, previous = 0, None
    while True:
        offset = bam.tell() if count >= records_per_shard else None
        read = next(bam, None)
        if read is None:
            return
        count += 1
        if offset is not None and read.query_name != previous:
            yield read.query_name, offset
            count = 1
        if count >= records_per_shard:
            previous = read.query_name


def _alignment_shards(bam, boundaries):
    """Pause at each cut so earlier shards can merge during the remaining scan."""
    strategy = _MostDistant()
    boundary, original_end = next(boundaries)
    for name, records in groupby(_record_offsets(bam), key=lambda item: item[1].query_name):
        offset, read = next(records)
        while boundary <= name:
            yield original_end, offset, strategy.seed
            cut = next(boundaries, None)
            if cut is None:
                # No later shard needs the RNG state. Its worker reads to EOF.
                return
            boundary, original_end = cut
        other = next(records, None)
        if other is None:
            continue
        third = next(records, None)
        # A single alignment per end cannot consume a MostDistant tie break.
        if third is None and read.is_read2 != other[1].is_read2:
            continue
        group = [read, other[1]]
        if third is not None:
            group.append(third[1])
            group.extend(item[1] for item in records)
        eligible = [item for item in group if not item.is_unmapped and not item.is_supplementary]
        if len({item.is_read2 for item in eligible}) < len(eligible):
            _most_distant_hits(name, group, read.is_paired, strategy)
    # Some (or all) final shards may contain no mapped templates.
    end = bam.tell()
    yield original_end, end, strategy.seed
    for _, original_end in boundaries:
        yield original_end, end, strategy.seed


def _merge_shard(job, originals, alignments, dictionary):
    target, ranges, seed = job
    merge_single_alignments(originals, alignments, target, most_distant=True, reference_dictionary=dictionary,
                            _offsets=ranges, _seed=seed)


def merge_parallel_alignments(originals: Path, alignments: Path, output: Path, *, workers: int,
                              reference_dictionary: Path, records_per_shard: int = 4_600_000) -> None:
    """Merge independent BAM regions without resetting MostDistant's random state."""
    if min(workers, records_per_shard) < 1:
        raise ValueError("BAM merge workers and records per shard must be positive")
    if workers == 1:
        merge_single_alignments(originals, alignments, output, most_distant=True,
                                reference_dictionary=reference_dictionary)
        return
    merge = partial(_merge_shard, originals=originals, alignments=alignments, dictionary=reference_dictionary)
    with TemporaryDirectory(prefix=".parallel-merge-", dir=output.parent) as scratch:
        root = Path(scratch)
        parts, pending = [], []
        with (pysam.AlignmentFile(originals, "rb", check_sq=False, threads=2) as source,
              pysam.AlignmentFile(alignments, "rb", check_sq=False, threads=2) as aligned):
            original_start, aligned_start = source.tell(), aligned.tell()
            boundaries = _original_shards(source, records_per_shard)
            first_cut = next(boundaries, None)
            if first_cut is None:
                merge_single_alignments(originals, alignments, output, most_distant=True,
                                        reference_dictionary=reference_dictionary)
                return
            seed = _MostDistant().seed
            cuts = _alignment_shards(aligned, chain((first_cut,), boundaries))
            with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
                for original_end, aligned_end, next_seed in chain(cuts, ((None, None, None),)):
                    part = root / f"{len(parts)}.bam"
                    parts.append(part)
                    ranges = (original_start, original_end), (aligned_start, aligned_end)
                    pending.append(pool.submit(merge, (part, ranges, seed)))
                    original_start, aligned_start, seed = original_end, aligned_end, next_seed
                    if len(pending) >= 2 * workers:
                        pending.pop(0).result()
                for task in pending:
                    task.result()
        staged = root / "merged.bam"
        pysam.samtools.cat("--no-PG", "-o", str(staged), *map(str, parts), catch_stdout=False)
        staged.replace(output)
