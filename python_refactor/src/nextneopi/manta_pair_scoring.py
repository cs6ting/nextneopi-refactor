"""Fragment-length and reference depth evidence for paired-WES Manta scoring."""

from dataclasses import replace

import numpy as np

from .manta_alignment import AlignmentScores, align_contig
from .manta_fragment_distribution import FragmentDistribution
from .manta_genotyping import BreakendEvidence, FragmentEvidence, ReadEvidence, _pair_probability
from .manta_read_evidence import _inward_pair


_SHADOW_SCORES = AlignmentScores(opening=-12)
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_SHADOW_BASE_SCORE = {"=": _SHADOW_SCORES.match, "X": _SHADOW_SCORES.mismatch,
                      "I": _SHADOW_SCORES.extension, "D": _SHADOW_SCORES.extension}


def _center(breakend):
    return breakend.start + (max(1, breakend.stop - breakend.start) - 1) // 2


def _tail(distribution, length):
    cdf = np.float32(distribution.cdf(length))
    return float(min(cdf, np.float32(1.) - cdf))


def normal_breakend_depth(sources, breakend, *, cutoff: float | None = None) -> tuple[int, float]:
    """Return the maximum mapped depth and normal MAPQ-zero fraction around a breakend."""
    center = _center(breakend)
    start, stop = max(0, center - 50), center + 50
    if stop <= start:
        return 0, 0.
    depth = [0] * (stop - start)
    total = mapq_zero = 0
    for source in sources:
        for read in source.fetch(breakend.contig, start, stop):
            split = read.has_tag("SA") and isinstance(read.get_tag("SA"), str)
            if read.flag & 0x604 or (read.flag & 0x900 and not split):
                continue
            for first, last in read.get_blocks():
                for offset in range(max(first, start) - start, min(last, stop) - start):
                    depth[offset] += 1
            total += 1
            mapq_zero += not read.mapping_quality
            position = read.reference_start - start
            if cutoff is not None and position >= 0 and depth[position] > cutoff:
                return max(depth), float(np.float32(mapq_zero) / np.float32(total)) if total >= 10 else 0.
    return max(depth), float(np.float32(mapq_zero) / np.float32(total)) if total >= 10 else 0.


def _empty_fragment():
    return FragmentEvidence((ReadEvidence(), ReadEvidence()), (BreakendEvidence(), BreakendEvidence()),
                            (BreakendEvidence(), BreakendEvidence()))


def _update_fragment(fragment, read, end, ref_probability, alt_probability, minimum_mapq, tier2_mapq, *, mapq=None):
    reads, ref, alt = map(list, (fragment.reads, fragment.ref, fragment.alt))
    index = 0 if read.is_read1 else 1
    if not reads[index].scanned:
        quality = read.mapping_quality if mapq is None else mapq
        reads[index] = ReadEvidence(True, quality >= minimum_mapq, quality >= tier2_mapq)
    if ref_probability is not None:
        ref[end] = replace(ref[end], pair_probability=ref_probability)
    if alt_probability is not None:
        alt[end] = replace(alt[end], pair_probability=alt_probability)
    return FragmentEvidence(tuple(reads), tuple(ref), tuple(alt))


def _shadow_fragment_size(read, breakends, target, first_end, minimum_overlap, partial_insertion=None):
    sequence = read.query_sequence or ""
    grades = read.query_qualities
    if len(sequence) < 40 or (grades is not None and sum(grades) < 25 * len(sequence)):
        return None
    anchor = read.next_reference_start
    upstream, downstream = breakends
    before, after = upstream.start + 1, downstream.start
    if first_end:
        if anchor >= before:
            return None
        sequence = sequence.translate(_COMPLEMENT)[::-1]
    elif anchor + len(sequence) <= after:
        return None

    contig, (offset, _) = target
    if partial_insertion is not None:
        left, right = partial_insertion
        if first_end:
            contig = contig[:offset + len(left)]
        else:
            start = offset - len(right)
            contig = contig[start:]
            offset -= start
    if not contig:
        return None
    alignment = align_contig(sequence, contig, _SHADOW_SCORES)
    score = sum(length * _SHADOW_BASE_SCORE.get(op, 0) + (_SHADOW_SCORES.opening if op in ("I", "D") else 0)
                for op, length in alignment.cigar)
    length = len(sequence)
    if partial_insertion is not None and alignment.cigar:
        side, clipped = alignment.cigar[-1 if first_end else 0]
        if side == "S":
            length -= clipped
    if length < 40 or 100 * score < 85 * length * _SHADOW_SCORES.match:
        return None
    if first_end:
        end = alignment.start + sum(length for op, length in alignment.cigar if op in ("=", "X", "D"))
        if end < offset:
            return None
        start, stop = anchor, before + end - offset
    else:
        if alignment.start > offset:
            return None
        start, stop = after + alignment.start - offset, anchor + len(sequence)
    if min(1 + _center(upstream) - start, stop - _center(downstream)) < minimum_overlap:
        return None
    return stop - start


def collect_pair_evidence(source, breakends, distribution: FragmentDistribution, *,
                          insert_size: int = 0, scan_alternate: bool = False, minimum_mapq: int = 15,
                          tier2_mapq: int = 5, minimum_overlap: int = 50, alternate_targets=None,
                          partial_insertion=None, evidence=None):
    """Rescan reference-supporting pairs and the alternate template for ordinary indels."""
    if len(breakends) != 2:
        raise ValueError("Two breakends are required for pair scoring")
    first, second = breakends
    if scan_alternate and first.contig != second.contig:
        raise ValueError("Alternate template rescanning requires one contig")
    low, high = distribution.quantile(.15), distribution.quantile(float(np.float32(1.) - np.float32(.15)))
    radius = high - minimum_overlap
    if evidence is None:
        evidence = {}
    if radius < 0:
        return evidence
    left, right = sorted(map(_center, breakends))
    shift = right - left - insert_size
    for index, bp in enumerate(breakends):
        center = _center(bp)
        start, stop = max(0, center - radius), center + radius + 1
        anchor = None
        for read in source.fetch(bp.contig, start, stop):
            position = read.reference_start
            if position < start or read.flag & 0xF00:
                continue
            if scan_alternate and alternate_targets is not None:
                previous, anchor = anchor, None
                if read.is_paired and read.is_unmapped and not read.mate_is_unmapped:
                    if (previous is not None and previous.query_name == read.query_name
                            and read.mate_is_reverse == bool(index)):
                        size = _shadow_fragment_size(read, breakends, alternate_targets[index], index == 0,
                                                     minimum_overlap, partial_insertion)
                        if size is not None and low <= size <= high:
                            evidence[read.query_name] = _update_fragment(
                                evidence[read.query_name], read, index, None, _tail(distribution, size),
                                minimum_mapq, tier2_mapq, mapq=previous.mapping_quality)
                elif (read.is_paired and read.mate_is_unmapped and read.is_reverse == bool(index)
                      and read.mapping_quality >= minimum_mapq):
                    anchor = read
                    key = read.query_name
                    evidence[key] = _update_fragment(evidence.get(key) or _empty_fragment(), read, index,
                                                     None, None, minimum_mapq, tier2_mapq)
            if read.flag & 0xC or not read.is_paired or not _inward_pair(read):
                continue
            template_size = abs(read.template_length)
            fragment_start = min(position, read.next_reference_start)
            fragment_stop = fragment_start + template_size
            ref_span = min(1 + center - fragment_start, fragment_stop - center)
            ref_size_ok = low <= template_size <= high
            ref = _tail(distribution, template_size) if ref_size_ok and ref_span >= minimum_overlap else None
            alt = None
            if scan_alternate:
                alt_span = min(1 + left - fragment_start, fragment_stop - right)
                alt_size = template_size - shift
                if (ref_size_ok or low <= alt_size <= high) and alt_span >= minimum_overlap:
                    alt = _tail(distribution, alt_size)
                    # An alternate observation also tests the unmodified fragment length.
                    ref = _tail(distribution, template_size)
            if ref is not None or alt is not None:
                key = read.query_name
                evidence[key] = _update_fragment(evidence.get(key) or _empty_fragment(), read, index, ref, alt,
                                                 minimum_mapq, tier2_mapq)
    return evidence


def _terminal(contig, start, stop, reverse):
    return contig, (stop if reverse else start), reverse


def _linked_terminals(fragment):
    read = fragment.read1 if fragment.read1 is not None else fragment.read2
    local = _terminal(read.reference_name, read.reference_start, read.reference_end, read.is_reverse)
    mate_start = read.next_reference_start
    mate_stop = fragment.read2.reference_end if fragment.read1 is not None and fragment.read2 is not None else (
        mate_start + read.query_length)
    mate = _terminal(read.next_reference_name, mate_start, mate_stop, read.mate_is_reverse)
    return (local, mate) if fragment.read1 is not None else (mate, local)


def _spanning_pair_probability(fragment, breakends, distribution, minimum_overlap):
    one, two = _linked_terminals(fragment)
    first, second = breakends
    same_contig = one[0] == two[0]
    if same_contig != (first.contig == second.contig):
        return None
    start, stop = _center(first), _center(second)
    same_strand = one[2] == two[2]
    opposite_order = one[1] != two[1] and ((one[1] < two[1]) != (start < stop))
    if (one[0] != first.contig or one[2] != (first.side == "left")
            or (same_contig and same_strand and opposite_order)):
        one, two = two, one
    if (one[0] != first.contig or two[0] != second.contig
            or (same_contig and not same_strand
                and (one[2] != (first.side == "left") or two[2] != (second.side == "left")))
            or (same_contig and same_strand and one[1] != two[1] and ((one[1] < two[1]) != (start < stop)))):
        return None
    one_length = one[1] - start if one[2] else start - one[1]
    two_length = two[1] - stop if two[2] else stop - two[1]
    if min(one_length, two_length) < minimum_overlap:
        return None
    probability = _tail(distribution, one_length + two_length)
    return probability if probability >= np.float32(.0001) else None


def collect_spanning_pair_evidence(source, breakends, distribution, fragments, sample, *,
                                   minimum_mapq=15, tier2_mapq=5, minimum_overlap=50):
    """Score the candidate's linked alternate fragments and rescan reference pairs."""
    evidence = {}
    for (sample_index, name), fragment in fragments.items():
        if sample_index != sample:
            continue
        current = _empty_fragment()
        for read in (fragment.read1, fragment.read2):
            if read is not None:
                current = _update_fragment(current, read, 0, None, None, minimum_mapq, tier2_mapq)
        probability = _spanning_pair_probability(fragment, breakends, distribution, minimum_overlap)
        if probability is not None:
            current = replace(current, alt=(BreakendEvidence(probability), BreakendEvidence(probability)))
        evidence[name] = current
    return collect_pair_evidence(source, breakends, distribution, minimum_mapq=minimum_mapq, tier2_mapq=tier2_mapq,
                                 minimum_overlap=minimum_overlap, evidence=evidence)


def resolve_pair_split_conflicts(fragment: FragmentEvidence, *, search_alternate: bool) -> FragmentEvidence:
    """Discard pair support if an available split alignment favors the other allele."""
    ref, alt = _pair_probability(fragment.ref), _pair_probability(fragment.alt)
    if ref == alt or (alt > ref and not search_alternate):
        return fragment
    for read_index in range(2):
        ref_reads = tuple(bp.reads[read_index] for bp in fragment.ref)
        alt_reads = tuple(bp.reads[read_index] for bp in fragment.alt)
        support_both = all(r.strict or a.strict for r, a in zip(ref_reads, alt_reads, strict=True))
        alt_index = int(alt_reads[1].log_likelihood > alt_reads[0].log_likelihood)
        ref_index = int(ref_reads[1].log_likelihood > ref_reads[0].log_likelihood) if support_both else alt_index
        ref_split = ref_reads[ref_index].log_likelihood
        alt_split = alt_reads[alt_index].log_likelihood
        if (ref > alt and alt_split > ref_split) or (alt > ref and ref_split > alt_split):
            return replace(fragment, ref=tuple(replace(bp, pair_probability=None) for bp in fragment.ref),
                           alt=tuple(replace(bp, pair_probability=None) for bp in fragment.alt))
    return fragment
