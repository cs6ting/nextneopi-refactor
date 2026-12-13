"""Score local assembly candidates and their fragment support at somatic loci."""

from dataclasses import dataclass, replace
from math import floor, log
import re
from statistics import median
from typing import TYPE_CHECKING

import numpy as np

from .somatic_likelihoods import CallAnnotations, SomaticEvidence, call_somatic_evidence

if TYPE_CHECKING:
    from .local_assembly import AssemblyRead, Candidate


_OPERATIONS = re.compile(r"([1-9][0-9]*)([MID=X])")
_BASES = frozenset("ACGT")
_LOG10 = log(10)
_READ_INFORMATIVENESS = 0.2


@dataclass(frozen=True)
class Event:
    offset: int
    reference: str
    alternate: str

    def overlaps(self, offset: int) -> bool:
        return self.offset <= offset < self.offset + len(self.reference)


def _compound(old: Event, new: Event) -> Event:
    if len(old.reference) == len(old.alternate) == 1 or len(new.reference) == len(new.alternate) == 1:
        snp, indel = (old, new) if len(old.reference) == len(old.alternate) == 1 else (new, old)
        return Event(old.offset, indel.reference, snp.alternate + indel.alternate[1:])
    insertion, deletion = (old, new) if len(old.reference) < len(old.alternate) else (new, old)
    if not (len(insertion.reference) == len(deletion.alternate) == 1 and len(deletion.reference) > 1):
        raise ValueError(f"Incompatible overlapping assembly events {old} and {new}")
    return Event(old.offset, deletion.reference, insertion.alternate)


def haplotype_events(reference: str, sequence: str, cigar: str, *, max_mnp_distance: int = 1) -> dict[int, Event]:
    """Extract GATK-style padded indels and MNPs from a full reference-anchored alignment."""
    if max_mnp_distance < 0:
        raise ValueError("Maximum MNP distance must be nonnegative")
    operations = _OPERATIONS.findall(cigar)
    if not operations or "".join(n + op for n, op in operations) != cigar:
        raise ValueError(f"Unsupported assembly CIGAR {cigar!r}")
    events = {}

    def emit(offset, ref, alt):
        if not set(ref + alt) <= _BASES:
            return
        event = Event(offset, ref, alt)
        events[offset] = _compound(events[offset], event) if offset in events else event

    ref_pos = seq_pos = 0
    for i, (value, op) in enumerate(operations):
        length = int(value)
        if op in "M=X":
            ref, alt = reference[ref_pos:ref_pos + length], sequence[seq_pos:seq_pos + length]
            if len(ref) != length or len(alt) != length:
                raise ValueError("Assembly CIGAR extends beyond a sequence")
            differences = [position for position, (a, b) in enumerate(zip(ref, alt, strict=True))
                           if a != b and a in _BASES and b in _BASES]
            first = previous = None
            for position in differences:
                if previous is None or position - previous > max_mnp_distance:
                    if first is not None:
                        emit(ref_pos + first, ref[first:previous + 1], alt[first:previous + 1])
                    first = position
                previous = position
            if first is not None:
                emit(ref_pos + first, ref[first:previous + 1], alt[first:previous + 1])
            ref_pos += length
            seq_pos += length
        elif op == "I":
            if ref_pos and 0 < i < len(operations) - 1:
                anchor = reference[ref_pos - 1]
                emit(ref_pos - 1, anchor, anchor + sequence[seq_pos:seq_pos + length])
            seq_pos += length
        else:
            if ref_pos:
                emit(ref_pos - 1, reference[ref_pos - 1:ref_pos + length], reference[ref_pos - 1])
            ref_pos += length
    if (ref_pos, seq_pos) != (len(reference), len(sequence)):
        raise ValueError("Assembly CIGAR does not consume both sequences")
    return events


@dataclass(frozen=True)
class Locus:
    position: int
    alleles: tuple[str, ...]
    haplotypes: tuple[tuple[int, ...], ...]


def event_loci(reference: str, candidates: tuple["Candidate", ...], start: int, *,
               max_mnp_distance: int = 1, order_by_haplotype: bool = False) -> list[Locus]:
    maps = [haplotype_events(reference, candidate.bases, candidate.cigar, max_mnp_distance=max_mnp_distance)
            for candidate in candidates]
    ranks = [(len(candidate.bases), candidate.bases) for candidate in candidates] if order_by_haplotype else []
    positions = sorted({position for events in maps for position in events})
    loci = []
    for position in positions:
        present = [events[position] for events in maps if position in events]
        width = max(len(event.reference) for event in present)
        ref = reference[position:position + width]
        groups = {ref: []}
        for event in present:
            groups.setdefault(event.alternate + ref[len(event.reference):], [])
        for i, events in enumerate(maps):
            event = events.get(position)
            spanning = [past for past in events.values() if past.offset < position and past.overlaps(position)]
            if event is not None and len(event.alternate) > len(event.reference):
                spanning = [past for past in spanning if past.offset + len(past.reference) - 1 != position
                            or len(past.reference) <= len(past.alternate)]
            if spanning:
                groups.setdefault("*", []).append(i)
            elif event is not None:
                groups[event.alternate + ref[len(event.reference):]].append(i)
            else:
                groups[ref].append(i)
        populated = {allele: values for allele, values in groups.items() if values}
        if any(allele not in (ref, "*") for allele in populated):
            alleles = tuple(populated)
            if order_by_haplotype:
                alternates = sorted(alleles[1:], key=lambda alt: min(ranks[i] for i in populated[alt]))
                alleles = (ref, *alternates)
            loci.append(Locus(start + position, alleles, tuple(tuple(populated[allele]) for allele in alleles)))
    return loci


@dataclass
class Fragment:
    start: int
    stop: int
    log_scores: np.ndarray
    read_index: int


def _fragments(reads: tuple["AssemblyRead", ...], scores: np.ndarray, *,
               independent_mates: bool) -> dict[str, list[Fragment]]:
    by_sample = {}
    for index, (read, score) in enumerate(zip(reads, scores, strict=True)):
        if read.start is None or read.stop is None:
            raise ValueError("Somatic region scoring requires the genomic spans of all reads")
        fragments = by_sample.setdefault(read.sample, {})
        name = index if independent_mates or not read.name else read.name
        fragment = fragments.get(name)
        if fragment is None:
            fragments[name] = Fragment(read.start, read.stop, score.copy(), index)
        else:
            fragment.start = min(fragment.start, read.start)
            fragment.stop = max(fragment.stop, read.stop)
            fragment.log_scores += score
    return {sample: list(fragments.values()) for sample, fragments in by_sample.items()}


def _overlapping(fragments: list[Fragment], locus: Locus, overlap_margin: int) -> list[Fragment]:
    stop = locus.position + len(locus.alleles[0]) + overlap_margin
    start = locus.position - overlap_margin
    return [fragment for fragment in fragments if fragment.start < stop and fragment.stop > start]


def _marginalize(fragments: list[Fragment], locus: Locus) -> np.ndarray:
    scores = np.asarray([fragment.log_scores for fragment in fragments])
    if not len(scores):
        return np.empty((len(locus.alleles), 0))
    return np.asarray([scores[:, haplotypes].max(axis=1) for haplotypes in locus.haplotypes])


def _read_assignments(matrix: np.ndarray) -> np.ndarray:
    order = np.argsort(-matrix, axis=0, kind="stable")
    best, second = order[:2]
    columns = np.arange(matrix.shape[1])
    # Near ties favor the reference. If this reverses the ranking, the read
    # carries no informative evidence for either allele.
    with np.errstate(invalid="ignore"):
        gap = matrix[best, columns] - matrix[second, columns]
        ref_gap = matrix[best, columns] - matrix[0]
    tie_margin = _READ_INFORMATIVENESS * _LOG10
    ref_tie = (best != 0) & (gap < tie_margin) & (ref_gap <= tie_margin)
    informative = (gap > _READ_INFORMATIVENESS) & ~ref_tie
    return np.where(informative, best, -1)


def _depths(assignments: np.ndarray, alleles: int) -> tuple[int, ...]:
    return tuple(np.bincount(assignments[assignments >= 0], minlength=alleles).tolist())


def _annotations(by_sample: dict[str, list[list["AssemblyRead"]]], position: int, total_depth: int,
                 fragment_reads: dict[str, list[list["AssemblyRead"]]]) -> CallAnnotations:
    allele_count = len(next(iter(by_sample.values())))
    base_qualities, map_qualities, lengths, positions = [], [], [], []
    combined_strand = np.zeros((allele_count, 2), dtype=int)
    formats = {}
    for sample, alleles in by_sample.items():
        strand = np.zeros((len(alleles), 2), dtype=int)
        orientations = np.zeros((len(alleles), 2), dtype=int)
        for allele, evidence in enumerate(alleles):
            for read in evidence:
                features = read.features
                strand[allele, int(features.reverse)] += 1
        for allele, evidence in enumerate(fragment_reads[sample]):
            for read in evidence:
                features = read.features
                try:
                    offset = features.positions.index(position)
                except ValueError:
                    continue
                if features.orientation is not None and features.alignment_qualities[offset] >= 20:
                    orientations[allele, features.orientation] += 1
        depth = sum(map(len, alleles))
        # The site-level table includes a sample only with at least three informative reads.
        if depth > 2:
            combined_strand += strand
        formats[sample] = {
            "DP": depth, "FAD": tuple(map(len, fragment_reads[sample])),
            "F1R2": tuple(orientations[:, 0].tolist()), "F2R1": tuple(orientations[:, 1].tolist()),
            "SB": tuple(strand[0].tolist() + strand[1:].sum(axis=0).tolist()),
        }
    def rounded_median(values, default):
        return floor(median(values) + .5) if values else default

    for i in range(allele_count):
        evidence = [read for alleles in by_sample.values() for read in alleles[i]]
        bases, offsets = [], []
        for read in evidence:
            features = read.features
            if (mapped := features.reference_offset(position)) is not None:
                offset, has_base = mapped
                if has_base:
                    bases.append(features.alignment_qualities[offset])
                if read.start <= position < read.stop:
                    offsets.append(features.distance_from_end(offset))
        base_qualities.append(rounded_median(bases, 0))
        map_qualities.append(rounded_median([read.features.mapping_quality for read in evidence], 60))
        lengths.append(rounded_median([abs(read.features.template_length) for read in evidence], 0))
        positions.append(rounded_median(offsets, 50))
    info = {
        "DP": total_depth,
        "MBQ": tuple(base_qualities), "MMQ": tuple(map_qualities), "MFRL": tuple(lengths),
        "MPOS": tuple(positions[1:]),
        "AS_SB_TABLE": "|".join(f"{forward},{reverse}" for forward, reverse in combined_strand),
    }
    return CallAnnotations(info, formats)


def score_region(reference: str, candidates: tuple["Candidate", ...], reads: tuple["AssemblyRead", ...],
                 log10_likelihoods, region_start: int, tumor: str, normal: str | None, *,
                 overlap_margin: int = 2, mismatch_cap: float = 45,
                 independent_mates: bool = False, annotate: bool = False,
                 callable_span: tuple[int, int] | None = None) -> list[tuple[Locus, SomaticEvidence]]:
    """Report all scorable sites in one supplied padded region, with zero-based coordinates."""
    if not candidates or not candidates[0].reference or candidates[0].bases != reference:
        raise ValueError("First candidate must be the reference haplotype")
    if overlap_margin < 0 or tumor == normal:
        raise ValueError("Expected a nonnegative overlap margin and distinct sample roles")
    matrix = np.asarray(log10_likelihoods, dtype=float)
    if not reads and matrix.shape == (0,):
        matrix = np.empty((0, len(candidates)))
    if matrix.shape != (len(reads), len(candidates)):
        raise ValueError("Expected one likelihood for each combination of read and candidate")
    if np.isnan(matrix).any() or np.isposinf(matrix).any() or not np.all(np.isfinite(matrix).any(axis=1)):
        raise ValueError("Each read must have a finite likelihood for at least one candidate")
    scores = matrix * _LOG10
    if mismatch_cap > 0:
        scores = np.maximum(scores, scores.max(axis=1, keepdims=True) - (mismatch_cap / 10) * _LOG10)
    fragments = _fragments(reads, scores, independent_mates=independent_mates)
    separate_reads = fragments if independent_mates else _fragments(reads, scores, independent_mates=True)
    results = []
    for locus in event_loci(reference, candidates, region_start, order_by_haplotype=True):
        if callable_span is not None and not callable_span[0] <= locus.position < callable_span[1]:
            continue
        samples = (tumor,) if normal is None else (tumor, normal)
        fragment_sets = {sample: _overlapping(fragments.get(sample, []), locus, overlap_margin) for sample in samples}
        matrices = {sample: _marginalize(subset, locus) for sample, subset in fragment_sets.items()}
        tumor_matrix, normal_matrix = matrices[tumor], matrices.get(normal)
        # A spanning deletion can explain reads at this locus, but originated at an earlier position.
        non_emittable = tuple(i for i, alternate in enumerate(locus.alleles) if alternate == "*")
        evidence = call_somatic_evidence(tumor_matrix, normal_matrix, excluded_alternates=non_emittable)
        if evidence.tumor is not None:
            keep = [0, *evidence.emitted_alternates]
            by_sample, calls, fragment_reads = {}, {}, {}
            total_depth = 0
            for sample, call in zip(samples, (evidence.tumor, evidence.normal)):
                subset = _overlapping(separate_reads.get(sample, []), locus, overlap_margin)
                assignments = _read_assignments(_marginalize(subset, locus)[keep])
                calls[sample] = replace(call, depths=_depths(assignments, len(keep)))
                if annotate:
                    total_depth += len(subset)
                    by_sample[sample] = _assigned_reads(reads, subset, assignments, keep)
                    fragment_reads[sample] = _assigned_reads(
                        reads, fragment_sets[sample], _read_assignments(matrices[sample][keep]), keep,
                    )
            annotations = _annotations(by_sample, locus.position, total_depth, fragment_reads) if annotate else None
            evidence = replace(evidence, tumor=calls[tumor], normal=calls.get(normal), annotations=annotations)
        results.append((locus, evidence))
    return results


def _assigned_reads(reads, fragment_set, assignments, keep):
    assigned = [[] for _ in keep]
    for fragment, allele in zip(fragment_set, assignments, strict=True):
        if allele >= 0:
            assigned[allele].append(reads[fragment.read_index])
    return assigned
