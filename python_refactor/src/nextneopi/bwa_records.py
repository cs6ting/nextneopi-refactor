"""Convert BWA-MEM alignment regions into genomic coordinates and SAM records."""

from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass, replace
import re
from struct import pack, unpack

from pysam import AlignedSegment, AlignmentHeader

from .bwa_extension import fixed_window_alignment
from .bwa_pairing import PairDecision
from .bwa_primary import RankedRegion, mapping_quality, rank_regions
from .bwa_regions import ChainRegion
from .bwa_seeds import FmIndex


_CIGAR = re.compile(r"(\d+)([MID])")
_NON_DNA = re.compile(r"[^ACGT]")
_BASES = str.maketrans("ACGT", "TGCA")
_ASCII = "".join(map(chr, range(128)))
_ASCII_BASES = "".join(base.upper() if base.upper() in "ACGT" else "N" for base in _ASCII)
_NORMAL_BASES = str.maketrans(_ASCII, _ASCII_BASES)
_REVERSE_NORMAL_BASES = str.maketrans(_ASCII, _ASCII_BASES.translate(_BASES))
# BWA stores this cutoff in a float field and promotes it to double in get_pri_idx.
_XA_DROP_RATIO = unpack("f", pack("f", 0.80))[0]


@dataclass(frozen=True, slots=True)
class Alignment:
    contig: int
    position: int
    reverse: bool
    cigar: tuple[tuple[int, int], ...]
    edit_distance: int
    md: str
    score: int
    suboptimal: int
    mapq: int
    alternate: bool = False
    alternate_score: int = 0

    @property
    def reference_length(self) -> int:
        if len(self.cigar) == 1:
            operation, length = self.cigar[0]
            return length if operation in (0, 2) else 0
        return sum(length for operation, length in self.cigar if operation in (0, 2))

    @property
    def five_prime(self) -> int:
        return self.position + (self.reference_length - 1 if self.reverse else 0)

    @property
    def cigar_text(self) -> str:
        if len(self.cigar) == 1:
            operation, length = self.cigar[0]
            return f"{length}{'MIDNSH'[operation]}"
        return "".join(f"{length}{'MIDNSH'[operation]}" for operation, length in self.cigar)


def _normalize(sequence: str) -> str:
    if sequence.isascii():
        return sequence.translate(_NORMAL_BASES)
    return _NON_DNA.sub("N", sequence.upper())


def _edit_tags(query: str, reference: str, cigar: list[tuple[int, int]]) -> tuple[int, str]:
    query_start = reference_start = matches = distance = 0
    parts = []
    for i, (operation, length) in enumerate(cigar):
        if operation == 0:
            q = query[query_start:query_start + length]
            r = reference[reference_start:reference_start + length]
            if len(q) == length and q == r:
                matches += length
            else:
                for left, right in zip(q, r, strict=True):
                    if left == right:
                        matches += 1
                    else:
                        parts.extend((str(matches), right))
                        matches = 0
                        distance += 1
            query_start += length
            reference_start += length
        elif operation == 1:
            query_start += length
            distance += length
        else:
            if 0 < i < len(cigar) - 1:
                parts.extend((str(matches), "^", reference[reference_start:reference_start + length]))
                matches = 0
                distance += length
            reference_start += length
    parts.append(str(matches))
    return distance, "".join(parts)


def _alignment_cigar(query: str, reference: str, expected_score: int, region_band: int,
                     max_band: int) -> list[tuple[int, int]]:
    query_length, reference_length = len(query), len(reference)
    difference = abs(query_length - reference_length)
    diagonal = difference == 0 and query_length - expected_score < 12
    # An equal-length alignment with a zero-width band is fixed to the diagonal.
    if diagonal and max_band >= 0:
        return [(0, query_length)]
    estimated = min(query_length, reference_length) - expected_score - 4
    width = 0 if diagonal else max(estimated, difference)
    if width > max_band:
        width = min(width, region_band)
    previous = None
    for _ in range(3):
        width = min(width, max_band * 4)
        score, cigar = fixed_window_alignment(query, reference, width)
        if score == previous or score >= expected_score - 1 or width == max_band * 4:
            break
        previous = score
        width *= 2
    return [("MID".index(code), int(length)) for length, code in _CIGAR.findall(cigar)]


def align_region(index: FmIndex, sequence: str, item: ChainRegion, mapq: int, suboptimal: int = 0,
                 *, band: int = 100, alternate_score: int = 0) -> Alignment:
    region = item.region
    query = _normalize(sequence[region.query_start:region.query_end])
    reference = index.reference_slice(region.reference_start, region.reference_end)
    reverse = region.reference_start >= index.length
    position = region.reference_start if not reverse else 2 * index.length - region.reference_end
    if query and query == reference and "N" not in query:
        operations = [(0, len(query))]
        distance, md = 0, str(len(query))
    else:
        if reverse:
            query = query.translate(_BASES)[::-1]
            reference = reference.translate(_BASES)[::-1]
        operations = _alignment_cigar(query, reference, item.true_score, item.bandwidth, band)
        distance, md = _edit_tags(query, reference, operations)
    if operations[0][0] == 2:
        position += operations.pop(0)[1]
    elif operations[-1][0] == 2:
        operations.pop()

    clip_first, clip_last = region.query_start, len(sequence) - region.query_end
    if reverse:
        clip_first, clip_last = clip_last, clip_first
    if clip_first:
        operations.insert(0, (4, clip_first))
    if clip_last:
        operations.append((4, clip_last))
    return Alignment(item.contig, position - index.offsets[item.contig], reverse, tuple(operations), distance,
                     md, region.score, max(suboptimal, region.tandem_score), mapq, item.alternate, alternate_score)


def primary_record(header: AlignmentHeader, name: str, sequence: str, quality: str | None, read_group: str,
                   alignment: Alignment | None, *, mate: Alignment | None = None, read_num: int | None = None,
                   proper: bool = False) -> AlignedSegment:
    """Build a primary record using BWA's coordinate and flag rules at unmapped mates."""
    return _sam_record(header, name, sequence, quality, read_group, alignment, mate=mate, read_num=read_num, proper=proper)


def _sam_record(header: AlignmentHeader, name: str, sequence: str, quality: str | None, read_group: str,
                alignment: Alignment | None, *, mate: Alignment | None, read_num: int | None, proper: bool,
                extra_flag: int = 0, omit_sequence: bool = False, hard_clip: bool = False,
                clip_mate: bool = False, sa_tag: str = "", xa_tag: str = "") -> AlignedSegment:
    record = AlignedSegment(header)
    record.query_name = name
    tags = []
    if read_num is None:
        flag = 0
    else:
        if read_num not in (1, 2):
            raise ValueError("Paired SAM read number must be 1 or 2")
        flag = 1 | (64 if read_num == 1 else 128)
        if mate is None:
            flag |= 8
        if proper and alignment is not None and mate is not None:
            flag |= 2
    coordinate = alignment or mate
    reverse = bool(coordinate and coordinate.reverse)
    mate_coordinate = (mate or alignment) if read_num is not None else None
    flag |= (4 if alignment is None else 0) | (16 if reverse else 0)
    if mate_coordinate is not None and mate_coordinate.reverse:
        flag |= 32
    record.flag = flag | extra_flag
    if coordinate is not None:
        record.reference_id = coordinate.contig
        record.reference_start = coordinate.position
    if mate_coordinate is not None:
        record.next_reference_id = mate_coordinate.contig
        record.next_reference_start = mate_coordinate.position

    if not omit_sequence:
        if reverse:
            normalized = (sequence.translate(_REVERSE_NORMAL_BASES) if sequence.isascii()
                          else _normalize(sequence).translate(_BASES))[::-1]
            quality = quality[::-1] if quality is not None else None
        else:
            normalized = _normalize(sequence)
        if alignment is not None and hard_clip:
            lead = alignment.cigar[0][1] if alignment.cigar[0][0] == 4 else 0
            tail = alignment.cigar[-1][1] if alignment.cigar[-1][0] == 4 else 0
            end = len(normalized) - tail
            normalized = normalized[lead:end]
            quality = quality[lead:end] if quality is not None else None
        record.query_sequence = normalized
        if quality is not None:
            record.qual = quality

    if alignment is not None:
        record.mapping_quality = alignment.mapq
        record.cigartuples = [(5 if hard_clip and op == 4 else op, length) for op, length in alignment.cigar]
        tags.extend((("NM", int(alignment.edit_distance)), ("MD", alignment.md)))
    if mate is not None:
        tags.append(("MC", mate.cigar_text.replace("S", "H") if clip_mate else mate.cigar_text))
        if alignment is not None and alignment.contig == mate.contig:
            offset = mate.five_prime - alignment.five_prime
            record.template_length = offset + (1 if offset > 0 else -1 if offset < 0 else 0)
    if read_num is not None:
        tags.append(("MQ", int(mate.mapq) if mate is not None else 0))
    tags.append(("AS", int(alignment.score) if alignment is not None else 0))
    if alignment is None or alignment.suboptimal >= 0:
        tags.append(("XS", int(alignment.suboptimal) if alignment is not None else 0))
    if read_group:
        tags.append(("RG", read_group))
    if sa_tag:
        tags.append(("SA", sa_tag))
    if alignment is not None and alignment.alternate_score and not omit_sequence:
        tags.append(("pa", float(f"{alignment.score / alignment.alternate_score:.3f}")))
    if xa_tag:
        tags.append(("XA", xa_tag))
    record.set_tags(tags)
    return record


@dataclass(frozen=True, slots=True)
class RecordOptions:
    mark_shorter_split: bool = True
    soft_clip_splits: bool = True
    all_alignments: bool = False
    minimum_score: int = 30
    max_alternatives: int = 5
    max_alt_alternatives: int = 200


@dataclass(frozen=True, slots=True)
class _OutputHit:
    alignment: Alignment
    secondary: bool
    xa: str
    paired_alternate: bool = False


def _sa_entry(header: AlignmentHeader, hit: Alignment) -> str:
    strand = "-" if hit.reverse else "+"
    return f"{header.get_reference_name(hit.contig)},{hit.position + 1},{strand},{hit.cigar_text},{hit.mapq},{hit.edit_distance};"


def _xa_entry(header: AlignmentHeader, hit: Alignment) -> str:
    strand = "-" if hit.reverse else "+"
    return f"{header.get_reference_name(hit.contig)},{strand}{hit.position + 1},{hit.cigar_text},{hit.edit_distance};"


def _output_hits(index: FmIndex, header: AlignmentHeader, sequence: str, regions: Sequence[ChainRegion],
                 read_index: int, options: RecordOptions, *, selected: int | None = None,
                 paired_mapq: int | None = None, ranking: Sequence[RankedRegion] | None = None) -> list[_OutputHit]:
    if len(regions) == 1:
        entry = regions[0]
        region = entry.region
        if region.score < options.minimum_score and selected != 0:
            return []
        quality = paired_mapq if selected == 0 and paired_mapq is not None else mapping_quality(
            region, 0, region.close_hit_count)
        return [_OutputHit(align_region(index, sequence, entry, quality), False, "")]
    if ranking is None:
        ranking = _rank_candidates(regions, read_index)
    entries = [regions[entry.input_index] for entry in ranking]
    chosen = next((i for i, rank in enumerate(ranking) if rank.input_index == selected), None)
    parents = [entry.secondary_all for entry in ranking]
    if chosen is not None and parents[chosen] is not None and not entries[parents[chosen]].alternate:
        old = parents[chosen]
        parents = [chosen if i == old or parent == old else parent for i, parent in enumerate(parents)]
        parents[chosen] = None

    alternative_indices = defaultdict(list)
    if not options.all_alignments:
        for i, parent in enumerate(parents):
            if parent is not None and entries[i].region.score >= _XA_DROP_RATIO * entries[parent].region.score:
                alternative_indices[parent].append(i)
    paired_alt = None
    if chosen is None:
        output_indices = range(len(ranking))
    else:
        output_indices = [chosen]
        first_alt = next((i for i, item in enumerate(entries) if item.alternate), None)
        if (first_alt is not None and first_alt != chosen and ranking[first_alt].secondary_to is None
                and entries[first_alt].region.score >= options.minimum_score):
            paired_alt = first_alt
            output_indices.append(first_alt)
    hits = []
    for i in output_indices:
        entry, rank = entries[i], ranking[i]
        secondary = chosen is None and rank.secondary_to is not None
        if chosen is None and entry.region.score < options.minimum_score:
            continue
        if secondary:
            top = entries[rank.secondary_to].region.score
            if entry.alternate or not options.all_alignments or entry.region.score < 0.5 * top:
                continue

        quality = paired_mapq if i == chosen and paired_mapq is not None else rank.mapq
        if hits and not entry.alternate:
            quality = min(quality, hits[0].alignment.mapq)
        sub = rank.suboptimal_score
        if i == chosen and rank.secondary_to is not None:
            sub = entries[rank.secondary_to].region.score
        alignment = align_region(index, sequence, entry, quality, sub, alternate_score=rank.alternate_score)
        if secondary:
            alignment = replace(alignment, suboptimal=-1)
        alternatives = alternative_indices[i]
        xa = ""
        limit = options.max_alt_alternatives if any(entries[j].alternate for j in alternatives) else options.max_alternatives
        if len(alternatives) <= min(limit, options.max_alt_alternatives):
            xa = "".join(_xa_entry(header, align_region(index, sequence, entries[j], 0)) for j in alternatives)
        hits.append(_OutputHit(alignment, secondary, xa, i == paired_alt))
    return hits


def _records(header: AlignmentHeader, name: str, sequence: str, quality: str | None, read_group: str,
             hits: list[_OutputHit], options: RecordOptions, *, mate: Alignment | None = None,
             read_num: int | None = None, proper: bool = False) -> list[AlignedSegment]:
    if not hits:
        return [primary_record(header, name, sequence, quality, read_group, None, mate=mate, read_num=read_num, proper=proper)]
    records = []
    for i, hit in enumerate(hits):
        sa = ""
        if hit.secondary:
            flag = 0x100
        else:
            flag = ((0x800 if hit.paired_alternate or not options.mark_shorter_split else 0x100) if i else 0)
            if len(hits) > 1:
                sa = "".join(_sa_entry(header, other.alignment)
                             for j, other in enumerate(hits) if j != i and not other.secondary)
        records.append(_sam_record(header, name, sequence, quality, read_group, hit.alignment,
                                   mate=mate, read_num=read_num, proper=proper, extra_flag=flag,
                                   omit_sequence=hit.secondary,
                                   hard_clip=bool(i and not options.soft_clip_splits and not hit.alignment.alternate),
                                   clip_mate=bool(i and not options.soft_clip_splits and mate is not None and not mate.alternate),
                                   sa_tag=sa, xa_tag=hit.xa))
    return records


def _rank_candidates(regions, read_index):
    return rank_regions([entry.region for entry in regions], read_index, alternate=tuple(entry.alternate for entry in regions))


def single_end_records(index: FmIndex, header: AlignmentHeader, name: str, sequence: str, quality: str | None,
                       read_group: str, regions: Sequence[ChainRegion], read_index: int,
                       options: RecordOptions = RecordOptions()) -> list[AlignedSegment]:
    hits = _output_hits(index, header, sequence, regions, read_index, options)
    return _records(header, name, sequence, quality, read_group, hits, options)


def paired_end_records(index: FmIndex, header: AlignmentHeader, name: str, sequences: tuple[str, str],
                       qualities: tuple[str | None, str | None], read_group: str,
                       regions: tuple[Sequence[ChainRegion], Sequence[ChainRegion]], pair_index: int,
                       decision: PairDecision, options: RecordOptions = RecordOptions()) -> list[AlignedSegment]:
    single = decision.single_hit_path
    if single and decision.indices == (0, 0) and len(regions[0]) == len(regions[1]) == 1:
        first, second = regions[0][0], regions[1][0]
        if not (first.alternate or second.alternate):
            left = align_region(index, sequences[0], first, decision.mapping_qualities[0])
            right = align_region(index, sequences[1], second, decision.mapping_qualities[1])
            return [
                _sam_record(header, name, sequences[0], qualities[0], read_group, left,
                            mate=right, read_num=1, proper=decision.proper),
                _sam_record(header, name, sequences[1], qualities[1], read_group, right,
                            mate=left, read_num=2, proper=decision.proper),
            ]
    rankings = decision.rankings
    alternate = any(item.alternate for end in regions for item in end)
    if alternate and rankings is None:
        rankings = tuple(_rank_candidates(end, 2 * pair_index + i) for i, end in enumerate(regions))
    hits = tuple(_output_hits(index, header, sequence, candidates, 2 * pair_index + end, options,
                              selected=decision.indices[end] if single else None,
                              paired_mapq=decision.mapping_qualities[end] if single else None,
                              ranking=rankings[end] if rankings is not None else None)
                 for end, (sequence, candidates) in enumerate(zip(sequences, regions, strict=True)))
    mates = [end[0].alignment if end else None for end in hits]
    if alternate and not single:
        for i, selected in enumerate(decision.indices):
            if selected is None:
                mates[i] = None
            else:
                rank = next(entry for entry in rankings[i] if entry.input_index == selected)
                mates[i] = align_region(index, sequences[i], regions[i][selected], rank.mapq, rank.suboptimal_score)
    output = []
    for i, (sequence, quality) in enumerate(zip(sequences, qualities, strict=True)):
        output.extend(_records(header, name, sequence, quality, read_group, hits[i], options,
                               mate=mates[1 - i], read_num=i + 1, proper=decision.proper))
    return output
