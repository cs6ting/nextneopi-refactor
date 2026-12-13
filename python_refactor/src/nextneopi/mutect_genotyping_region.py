"""Trim assembled haplotypes to the evidence interval and phase coherent local calls."""

from collections.abc import Sequence
from dataclasses import replace
from math import inf
import re

from .haplotype_alignment import compact, format_cigar, project_read
from .local_assembly import AssemblyRead, Candidate
from .somatic_region import haplotype_events
from .somatic_vcf import trim_alleles


_CIGAR = re.compile(r"(\d+)([MID=X])")


def tandem_repeat(ref: str, alternates: tuple[str, ...], reference_after_anchor: str):
    if not alternates or all(len(alt) == len(ref) for alt in alternates):
        return None
    if any(not set(alt) <= set("ACGT") for alt in alternates):
        return None
    ref = ref[1:]
    alleles = []
    unit = None
    for alternate in alternates:
        alt = alternate[1:]
        longest = max((ref, alt), key=len)
        if not longest:
            return None
        unit = next(longest[:n] for n in range(1, len(longest) + 1)
                    if len(longest) % n == 0 and longest[:n] * (len(longest) // n) == longest)

        def repeats(sequence: str):
            count = 0
            while sequence.startswith(unit, count * len(unit)):
                count += 1
            return count

        shared = repeats(ref)
        ref_count = repeats(ref + reference_after_anchor) - shared
        alt_count = repeats(alt + reference_after_anchor) - shared
        if ref_count < 1 or alt_count < 1:
            return None
        if not alleles:
            alleles.append(ref_count)
        alleles.append(alt_count)
    return unit, tuple(alleles)


def _slice_haplotype(candidate: Candidate, start: int, stop: int, *, require_aligned_ends: bool = False):
    sequence = []
    operations = []
    ref = alt = 0
    for length, operation in _CIGAR.findall(candidate.cigar):
        length = int(length)
        if operation == "I":
            if start < ref <= stop and (not require_aligned_ends or ref < stop):
                sequence.append(candidate.bases[alt:alt + length])
                operations.append((operation, length))
            alt += length
            continue
        if require_aligned_ends and operation == "D":
            if ref <= start < ref + length or ref <= stop - 1 < ref + length:
                return None
        lo, hi = max(ref, start), min(ref + length, stop)
        if lo < hi:
            operations.append((operation, hi - lo))
            if operation != "D":
                sequence.append(candidate.bases[alt + lo - ref:alt + hi - ref])
        if operation != "D":
            alt += length
        ref += length
    return Candidate("".join(sequence), candidate.reference, candidate.graph_score, format_cigar(compact(operations)))


def genotyping_region(reference, candidates, first: int, last: int, *, max_mnp_distance: int = 1,
                      repeat_reference_limit: int | None = 101, require_aligned_haplotype_ends: bool = False):
    active = set()
    for haplotype in candidates:
        events = haplotype_events(reference, haplotype.bases, haplotype.cigar, max_mnp_distance=max_mnp_distance)
        for event in events.values():
            if event.offset < last and event.offset + len(event.reference) > first:
                active.add(event)
    if not active:
        return None
    padded = []
    for event in active:
        padding = 20
        if len(event.reference) != len(event.alternate):
            context_start = event.offset + 1
            context_end = None if repeat_reference_limit is None else context_start + repeat_reference_limit
            repeat = tandem_repeat(event.reference, (event.alternate,), reference[context_start:context_end])
            padding = 75 if repeat is None else 75 + len(repeat[0]) * max(repeat[1])
        padded.append((event.offset - padding, event.offset + len(event.reference) + padding))
    start = max(0, min(a for a, _ in padded))
    stop = min(len(reference), max(b for _, b in padded))
    trimmed = {}
    for haplotype in candidates:
        candidate = _slice_haplotype(haplotype, start, stop, require_aligned_ends=require_aligned_haplotype_ends)
        if candidate is not None and candidate.bases and not candidate.cigar.startswith("0"):
            trimmed.setdefault(candidate.bases, candidate)
    if len(trimmed) <= 1:
        return None
    callable_span = (max(first, min(event.offset for event in active)),
                     min(last, max(event.offset + len(event.reference) for event in active)))
    return start, stop, tuple(trimmed.values()), callable_span


def subset_read(read, start, stop, *, keep_edge_insertions: bool = False):
    positions = read.features.positions
    if isinstance(positions, range) and positions.step == 1:
        mapped_left = max(0, start - positions.start)
        mapped_right = min(len(positions), stop - positions.start)
        if mapped_left >= mapped_right:
            return None
        left, right = mapped_left, mapped_right
    else:
        mapped = [i for i, pos in enumerate(positions) if pos is not None and start <= pos < stop]
        if not mapped:
            return None
        mapped_left, mapped_right = mapped[0], mapped[-1] + 1
        left, right = mapped_left, mapped_right
        if keep_edge_insertions:
            # Cutting on reference coordinates keeps the inserted bases adjacent to the cut.
            while left > 0 and positions[left - 1] is None:
                left -= 1
            while right < len(positions) and positions[right] is None:
                right += 1
    if right - left < 10:
        return None
    indels = None if read.indel_qualities is None else tuple(quality[left:right] for quality in read.indel_qualities)
    features = replace(read.features, leading_hard_clips=read.features.leading_hard_clips + left,
                       trailing_hard_clips=read.features.trailing_hard_clips + len(read.bases) - right)
    if keep_edge_insertions:
        features = replace(features, positions=positions[left:right],
                           alignment_qualities=read.features.alignment_qualities[left:right])
    return replace(read, bases=read.bases[left:right], qualities=read.qualities[left:right],
                   start=positions[mapped_left], stop=positions[mapped_right - 1] + 1, features=features, indel_qualities=indels)


def project_assembly_read(read: AssemblyRead, reference: bytes, haplotype: bytes, cigar,
                          origin: int, *, preserve_deletion_offsets: bool = False,
                          keep_insertion_only: bool = False) -> AssemblyRead:
    """Update a trimmed read's span and base locations using its best haplotype."""
    offset, projected = project_read(read.bases, haplotype, cigar, reference)
    start = cursor = origin + offset
    if isinstance(read.features.positions, range) and projected == (("M", len(read.bases)),):
        stop = start + len(read.bases)
        features = replace(read.features, positions=range(start, stop), alignment_qualities=read.qualities,
                           deletion_offsets=())
        return replace(read, start=start, stop=stop, features=features)
    positions = []
    deletion_offsets = []
    for index, (operation, count) in enumerate(projected):
        if operation == "M":
            positions.extend(range(cursor, cursor + count))
        elif operation == "I":
            positions.extend([None] * count)
        elif (preserve_deletion_offsets and operation == "D" and index + 1 < len(projected)
              and projected[index + 1][0] == "I"):
            deletion_offsets.append((cursor, cursor + count, len(positions)))
        if operation != "I":
            cursor += count
    if not positions or len(positions) != len(read.bases) or (start == cursor and not keep_insertion_only):
        return read
    features = replace(read.features, positions=tuple(positions), alignment_qualities=read.qualities,
                       deletion_offsets=tuple(deletion_offsets))
    return replace(read, start=start, stop=cursor, features=features)


def best_haplotype_in_order(scores, priorities: Sequence[int], threshold: float) -> int:
    """Apply GATK's ordered priority scan when the two highest likelihoods are close."""
    best = 0
    highest = scores[0]
    second = -inf
    for index in range(1, len(scores)):
        score = scores[index]
        if score > highest:
            best, highest, second = index, score, highest
        elif score > second:
            second = score

    if highest - second < threshold:
        for index, score in enumerate(scores):
            if highest - score <= threshold and priorities[index] > priorities[best]:
                best = index
    return best


def realign_assembly_reads(reads, scores, candidates, reference: bytes, origin: int, *, tie_threshold: float,
                           preserve_deletion_offsets: bool = False, keep_insertion_only: bool = False,
                           select_haplotype=None):
    """Project each read through its highest-scoring haplotype, favoring simpler near ties."""
    haplotypes = tuple(candidate.bases.encode("ascii") for candidate in candidates)
    cigars = tuple(tuple((op, int(length)) for length, op in _CIGAR.findall(candidate.cigar))
                   for candidate in candidates)
    priorities = tuple(int(candidate.reference) + 1 - len(cigar) for candidate, cigar in zip(candidates, cigars, strict=True))
    projected = []
    for read, row in zip(reads, scores, strict=True):
        if select_haplotype is None:
            peak = max(row)
            choice = max((i for i, score in enumerate(row) if peak - score <= tie_threshold),
                         key=lambda i: (priorities[i], row[i]))
        else:
            choice = select_haplotype(row, priorities, tie_threshold)
        projected.append(project_assembly_read(read, reference, haplotypes[choice], cigars[choice], origin,
                                               preserve_deletion_offsets=preserve_deletion_offsets,
                                               keep_insertion_only=keep_insertion_only))
    return tuple(projected)


def phase_region(calls, reference: str, candidates: Sequence[Candidate], start: int):
    if len(calls) < 2:
        return
    called_haplotypes = {
        index
        for locus, evidence in calls
        for allele in (0, *evidence.emitted_alternates)
        for index in locus.haplotypes[allele]
    }
    events = {
        index: haplotype_events(reference, candidates[index].bases, candidates[index].cigar)
        for index in called_haplotypes
    }
    supports = []
    for locus, evidence in calls:
        position, alleles = trim_alleles(
            locus.position, tuple(locus.alleles[i] for i in (0, *evidence.emitted_alternates)),
        )
        alternate = [allele for allele in alleles[1:] if allele != "*"]
        if len(alternate) != 1:
            supports.append(set())
            continue
        # Phase support matches the site and ALT of the original events. Deletions
        # of different lengths can share that pair after the call's alleles are trimmed.
        offset = position - start
        supports.append({
            index for index, mapping in events.items()
            if (event := mapping.get(offset)) is not None and event.alternate == alternate[0]
        })
    all_haplotypes = set().union(*supports)
    groups = {}
    next_group = 0
    for i, left in enumerate(supports):
        if not left:
            continue
        available = left.copy()
        for j in range(i + 1, len(supports)):
            right = supports[j]
            if not right:
                continue
            same = left == right or (left == all_haplotypes and available >= right) or right == all_haplotypes
            if not (same or (left | right == all_haplotypes and not left & right)):
                continue
            if i not in groups:
                if j in groups:
                    return
                groups[i] = next_group, False
                next_group += 1
                if same:
                    available &= right
            if j not in groups:
                group, reverse = groups[i]
                groups[j] = group, reverse ^ (not same)
    anchors = {}
    for i, (group, reverse) in sorted(groups.items()):
        locus, evidence = calls[i]
        position, alleles = trim_alleles(
            locus.position, tuple(locus.alleles[allele] for allele in (0, *evidence.emitted_alternates)),
        )
        anchor, label = anchors.setdefault(group, (position + 1, f"{position + 1}_{alleles[0]}_{alleles[1]}"))
        for values in evidence.annotations.samples.values():
            values.update(PGT="1|0" if reverse else "0|1", PID=label, PS=anchor)
