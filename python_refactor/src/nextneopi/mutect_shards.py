"""Call somatic alleles in a DNA shard using the Python assembly and genotyper."""

import argparse
from array import array
from collections import defaultdict
from contextlib import ExitStack
from dataclasses import replace
from functools import partial
from itertools import groupby
from math import ceil
from pathlib import Path

import numpy as np
import pysam

from .genome_intervals import load_targets
from . import pair_hmm_batch
from .germline_pair_hmm import read_prefix_likelihoods as read_likelihoods
from .germline_pair_hmm import read_single_precision_likelihoods
from .java_random import JavaRandom
from .local_assembly import AssemblyRead, ReadFeatures, assemble
from .mutect_activity import scan_activity
from .mutect_downsample import SampledReads, sample_target_groups
from .mutect_evidence import eligible_read, staged_text
from .mutect_genotyping_region import genotyping_region, phase_region, realign_assembly_reads, subset_read, tandem_repeat
from .mutect_orientation_counts import OrientationCounts, orientation_index
from .mutect_orientation_traversal import OrientationTraversal
from .mutect_projection import mutect_haplotype_support, realign_mutect_reads
from .mutect_read_clip import clip_palindromic_end, mate_overlap
from .mutect_wgs import WGS_TILE_SIZE, scan_wgs_contig
from .pair_hmm import ReadLikelihoodInput, conservative_indel_qualities
from .somatic_region import score_region
from .somatic_vcf import trim_alleles, write_somatic_calls


_ASSEMBLY_PADDING = 100
_MINIMUM_READ_LENGTH = 30
_MINIMUM_CLIPPED_LENGTH = 10
_READS_PER_START = 50
_DEFAULT_INDEL_QUALITY = 45
_PCR_FRAGMENT_QUALITY = 20
_HUGE_FRAGMENT_LENGTH = 1_000_000


def _eligible_source_read(read, length, minimum_read_length=_MINIMUM_READ_LENGTH):
    return (eligible_read(read, length, minimum_mapq=20, excluded_flags=0x704, same_chromosome_mate=False)
            and read.query_length >= minimum_read_length)


def _source_reads(source, contig, start, end, length, minimum_read_length):
    at_start = defaultdict(int)
    prechecked = isinstance(source, SampledReads) and source.screening_length >= minimum_read_length
    for read in source.fetch(contig, start, end):
        if not prechecked and not _eligible_source_read(read, length, minimum_read_length):
            continue
        position = read.reference_start
        if at_start[position] >= _READS_PER_START:
            continue
        at_start[position] += 1
        yield read


def _indel_qualities(read, tag):
    if read.has_tag(tag):
        return bytes(pysam.qualitystring_to_array(read.get_tag(tag)))
    return bytes([_DEFAULT_INDEL_QUALITY]) * read.query_length


def _adjust_somatic_mates(reads):
    """Cap shared PCR evidence at the original, unclipped alignment coordinates."""
    pending = {}
    for read in reads:
        if (not read.is_paired or read.mate_is_unmapped
                or not 0 <= read.next_reference_start < read.reference_end):
            continue
        mate = pending.pop(read.query_name, None)
        if mate is None:
            pending[read.query_name] = read
            continue
        overlap = mate_overlap(mate, read)
        if overlap is None:
            continue
        first, second, offset1, offset2, size = overlap
        bases1, bases2 = first.query_sequence, second.query_sequence
        quals1, quals2 = first.query_qualities, second.query_qualities
        for i, j in zip(range(offset1, offset1 + size), range(offset2, offset2 + size), strict=True):
            if bases1[i] == bases2[j]:
                quals1[i] = min(quals1[i], _PCR_FRAGMENT_QUALITY)
                quals2[j] = min(quals2[j], _PCR_FRAGMENT_QUALITY)
        first.query_qualities = quals1
        second.query_qualities = quals2
        for member, offset in ((first, offset1), (second, offset2)):
            for tag in ("BI", "BD"):
                quals = _indel_qualities(member, tag)
                capped = bytes(min(qual, _PCR_FRAGMENT_QUALITY) for qual in quals[offset:offset + size])
                member.set_tag(tag, pysam.array_to_qualitystring(array("B", quals[:offset] + capped + quals[offset + size:])))


def _remove_unmarked_duplicates(reads):
    groups = defaultdict(list)
    for index, read in enumerate(reads):
        if not read.is_paired or read.mate_is_unmapped:
            continue
        if read.reference_id == read.next_reference_id and abs(read.template_length) <= _HUGE_FRAGMENT_LENGTH:
            continue
        unclipped = read.reference_start + 1
        for operator, length in read.cigartuples:
            if operator not in (4, 5):
                break
            unclipped -= length
        key = unclipped if read.is_read1 else -unclipped
        groups[key].append((index, read.next_reference_id))
    removed = set()
    for members in groups.values():
        if len(members) <= 1:
            continue
        by_mate = defaultdict(list)
        for index, mate in members:
            by_mate[mate].append(index)
        for indices in by_mate.values():
            retained = int(2 * len(indices) > len(members))
            removed.update(indices[retained:])
    return (read for index, read in enumerate(reads) if index not in removed)


def _region_reads(source: pysam.AlignmentFile, sample: str, contig: str, start: int, end: int, length: int,
                  *, minimum_read_length: int = _MINIMUM_READ_LENGTH, somatic: bool = False, fetch_reference=None):
    reads = _source_reads(source, contig, start, end, length, minimum_read_length)
    if somatic:
        reads = ([clip_palindromic_end(read, fetch_reference, contig, length) for read in reads]
                 if fetch_reference is not None else list(reads))
        _adjust_somatic_mates(reads)
        reads = _remove_unmarked_duplicates(reads)
    for read in reads:
        position = read.reference_start
        positions = read.get_reference_positions(full_length=True)
        qualities = read.query_qualities
        # Use retained soft clips when the read and mate define the fragment boundary.
        well_defined = (read.template_length and read.is_paired and not read.mate_is_unmapped
                        and read.reference_id == read.next_reference_id and read.is_reverse != read.mate_is_reverse
                        and (read.reference_end > read.next_reference_start + 1 if read.is_reverse else
                             read.reference_start <= read.next_reference_start + read.template_length))
        if well_defined:
            left, right = read.query_alignment_start, read.query_alignment_end
            positions[:left] = range(read.reference_start - left, read.reference_start)
            positions[right:] = range(read.reference_end, read.reference_end + len(positions) - right)
        # Clip low-quality tails before adaptor and interval clipping expose new read ends.
        quality_left = 0 if well_defined else read.query_alignment_start
        quality_right = len(positions) if well_defined else read.query_alignment_end
        while quality_left < quality_right and qualities[quality_left] <= 9:
            quality_left += 1
        while quality_left < quality_right and qualities[quality_right - 1] <= 9:
            quality_right -= 1
        usable_positions = positions[quality_left:quality_right]
        start_bound, end_bound = start, end
        if well_defined:
            if read.is_reverse:
                start_bound = max(start, read.next_reference_start)
            else:
                first_good = next((offset for offset in usable_positions if offset is not None), None)
                if first_good is None:
                    continue
                end_bound = min(end, first_good + abs(read.template_length))
        retained = [index for index, offset in enumerate(usable_positions, quality_left)
                    if offset is not None and start_bound <= offset < end_bound]
        if not retained:
            continue
        left, right = retained[0], retained[-1] + 1
        while left < right and positions[left] is None:
            left += 1
        while left < right and positions[right - 1] is None:
            right -= 1
        if right - left < _MINIMUM_CLIPPED_LENGTH:
            continue
        quals = bytes(qualities[left:right])
        first_op, first_size = read.cigartuples[0]
        last_op, last_size = read.cigartuples[-1]
        features = ReadFeatures(
            read.mapping_quality, read.template_length, read.is_reverse,
            orientation_index(read),
            position, read.next_reference_start, tuple(positions[left:right]), quals,
            read.flag, read.next_reference_id,
            left + (first_size if first_op == 5 else 0),
            len(positions) - right + (last_size if last_op == 5 else 0),
        )
        indels = None
        if read.has_tag("BI") or read.has_tag("BD"):
            indels = tuple(_indel_qualities(read, tag)[left:right] for tag in ("BI", "BD"))
        yield AssemblyRead(read.query_sequence[left:right].upper().encode("ascii"), quals,
                           sample, read.query_name, positions[left], positions[right - 1] + 1, features, indels)


def _reduce_overlapping_mates(reads: tuple[AssemblyRead, ...]) -> tuple[AssemblyRead, ...]:
    by_name = defaultdict(list)
    for index, read in enumerate(reads):
        by_name[read.sample, read.name].append(index)
    adjusted = list(reads)
    for members in by_name.values():
        if len(members) != 2:
            continue
        left, right = (reads[index] for index in members)
        if left.stop <= right.start or right.stop <= left.start or left.features.reverse == right.features.reverse:
            continue
        if left.start > right.start:
            left, right = right, left
            members = members[::-1]
        start = left.features.reference_offset(right.start)
        if start is None:
            continue
        # HaplotypeCaller adjusts already clipped reads, walking both query sequences in parallel.
        shared = zip(range(start[0], len(left.bases)), range(len(right.bases)))
        left_quals, right_quals = bytearray(left.qualities), bytearray(right.qualities)
        for i, j in shared:
            if left.bases[i] == right.bases[j]:
                left_quals[i] = min(left_quals[i], _PCR_FRAGMENT_QUALITY)
                right_quals[j] = min(right_quals[j], _PCR_FRAGMENT_QUALITY)
            else:
                left_quals[i] = right_quals[j] = 0
        for index, quals in zip(members, (left_quals, right_quals), strict=True):
            adjusted[index] = replace(reads[index], qualities=bytes(quals))
    return tuple(adjusted)


def _likelihood_input(read: AssemblyRead) -> ReadLikelihoodInput:
    mapping_quality = read.features.mapping_quality
    qualities = bytes(qual if qual >= 18 else 6 for qual in (min(mapping_quality, q) for q in read.qualities))
    indels = conservative_indel_qualities(read.bases)
    if read.indel_qualities is None:
        return ReadLikelihoodInput(read.bases, qualities, indels, indels)
    insertion, deletion = (
        bytes(min(limit, max(6, qual)) for limit, qual in zip(indels, values, strict=True))
        for values in read.indel_qualities
    )
    return ReadLikelihoodInput(read.bases, qualities, insertion, deletion)


def _assembly_read_order(read: AssemblyRead):
    features = read.features
    return (read.start, features.reverse, read.name, features.flags, features.mapping_quality,
            features.mate_reference_id, features.mate_start, features.template_length)


def _call_window(tumor, normal, reference, contig, lo, hi, length, tumor_name, normal_name, *, single_precision=False):
    start = max(0, lo - _ASSEMBLY_PADDING)
    end = min(length, hi + _ASSEMBLY_PADDING)
    sequence = reference.fetch(contig, start, end).upper()
    if not set(sequence) <= set("ACGTN"):
        sequence = "".join(base if base in "ACGT" else "N" for base in sequence)
    reads = tuple(_region_reads(tumor, tumor_name, contig, start, end, length, somatic=True,
                                fetch_reference=reference.fetch))
    reads += tuple(_region_reads(normal, normal_name, contig, start, end, length, somatic=True,
                                 fetch_reference=reference.fetch))
    reads = tuple(sorted(reads, key=_assembly_read_order))
    assembled = assemble(sequence.encode("ascii"), reads, combine_graphs=True, germline_graph=True)
    if len(assembled.candidates) <= 1:
        return []
    trimmed = genotyping_region(sequence, assembled.candidates, lo - start, hi - start,
                                require_aligned_haplotype_ends=True)
    if trimmed is None:
        return []
    left, right, assembled_candidates, span = trimmed
    # Reads can tie after clipping. Their order determines which mate supplies the orientation annotation.
    reads = sorted((item for read in reads
                    if (item := subset_read(read, start + left, start + right, keep_edge_insertions=True)) is not None),
                   key=_assembly_read_order)
    candidates = tuple(candidate.bases.encode("ascii") for candidate in assembled_candidates)
    if single_precision and pair_hmm_batch.enabled():
        likelihoods = pair_hmm_batch.score_batch(map(_likelihood_input, reads), candidates)
    else:
        scorer = partial(read_single_precision_likelihoods, fused=True) if single_precision else read_likelihoods
        likelihoods = [scorer(_likelihood_input(read), candidates) for read in reads]
    usable = [(read, scores) for read, scores in zip(reads, likelihoods, strict=True)
              if max(scores) >= -4 * min(2, ceil(0.02 * len(read.bases)))]
    if not usable:
        return []
    evidence_reads, scores = zip(*usable, strict=True)
    scores = np.asarray(scores)
    genotyping_reference = sequence[left:right].encode("ascii")
    if single_precision:
        refined_reads = realign_mutect_reads(evidence_reads, scores, assembled_candidates, genotyping_reference,
                                             start + left)
    else:
        refined_reads = realign_assembly_reads(evidence_reads, scores, assembled_candidates, genotyping_reference,
                                               start + left, tie_threshold=.2, keep_insertion_only=True)
    scored = score_region(sequence[left:right], assembled_candidates, refined_reads, scores,
                          start + left, tumor_name, normal_name,
                          annotate=True, callable_span=(start + span[0], start + span[1]))
    emitted = [(locus, evidence) for locus, evidence in scored if evidence.emitted_alternates]
    if not emitted:
        return []
    if single_precision:
        support, ranks = mutect_haplotype_support(scores, assembled_candidates)

        def support_key(index):
            return support[index], -ranks[index]
    else:
        best = scores.argmax(axis=1)
        tied = scores[np.arange(len(best)), best] - scores[:, 0] <= .2
        best[tied] = 0
        support = np.bincount(best, minlength=len(candidates))
        support_key = support.__getitem__
    event_counts = defaultdict(int)
    region_event_count = 0
    for locus, evidence in scored:
        region_event_count += len(evidence.called_alternates)
        for haplotype in {index for allele in evidence.called_alternates for index in locus.haplotypes[allele]}:
            event_counts[haplotype] += 1
    for locus, evidence in emitted:
        info = evidence.annotations.info
        info["ECNT"] = region_event_count
        info["ECNTH"] = tuple(event_counts[max(locus.haplotypes[allele], key=support_key)]
                             for allele in evidence.emitted_alternates)
        alternates = tuple(locus.alleles[i] for i in evidence.emitted_alternates)
        # The repeat annotation sees the trimmed, pure indel and the padded assembly reference.
        if all(len(alt) != len(locus.alleles[0]) for alt in alternates):
            position, alleles = trim_alleles(locus.position, (locus.alleles[0], *alternates))
            if repeat := tandem_repeat(alleles[0], alleles[1:], sequence[position - start + 1:]):
                info.update(STR=True, RU=repeat[0], RPA=repeat[1])
    phase_region(emitted, sequence[left:right], assembled_candidates, start + left)
    return emitted


def _sample_in_bam(source: pysam.AlignmentFile, sample: str) -> None:
    names = {group.get("SM") for group in source.header.to_dict().get("RG", ())}
    if names != {sample}:
        raise ValueError(f"{source.filename!r} must have exactly the expected read-group sample {sample}")


def call_somatic_shard(
    tumor_path: Path, normal_path: Path, fasta: Path, intervals: Path, raw: Path, stats: Path,
    tumor_name: str, normal_name: str, *, panel: Path | None = None, germline: Path | None = None,
    orientation: Path | None = None, combined_downsampling: bool = False, single_precision: bool = False,
    wgs_tile_size: int | None = None,
) -> None:
    """Select active intervals, assemble them and write one raw VCF shard."""
    callable_sites = 0
    counts = OrientationCounts(tumor_name) if orientation is not None else None
    with ExitStack() as files:
        tumor = files.enter_context(pysam.AlignmentFile(tumor_path, "rb", require_index=True))
        normal = files.enter_context(pysam.AlignmentFile(normal_path, "rb", require_index=True))
        _sample_in_bam(tumor, tumor_name)
        _sample_in_bam(normal, normal_name)
        if (tumor.references, tumor.lengths) != (normal.references, normal.lengths):
            raise ValueError("Somatic calling requires matching BAM dictionaries")
        reference = files.enter_context(pysam.FastaFile(fasta))
        pon = files.enter_context(pysam.VariantFile(panel)) if panel else None
        lengths = dict(zip(tumor.references, tumor.lengths, strict=True))
        sampling_random = JavaRandom()

        def batches():
            nonlocal callable_sites
            for contig, group in groupby(load_targets(intervals, lengths, join_adjacent=True), key=lambda interval: interval[0]):
                length = lengths[contig]
                found = []
                seen = set()

                def remember(calls):
                    for locus, evidence in calls:
                        key = (locus.position, locus.alleles, evidence.emitted_alternates)
                        if key not in seen:
                            seen.add(key)
                            found.append((locus, evidence))

                if wgs_tile_size is not None:
                    def call(t, n, ref, chrom, lo, hi, size):
                        return _call_window(t, n, ref, chrom, lo, hi, size, tumor_name, normal_name,
                                            single_precision=single_precision)

                    for count, calls in scan_wgs_contig(
                        tumor, normal, reference, pon, contig, group, length, counts,
                        combined_downsampling=combined_downsampling, random=sampling_random,
                        eligible=_eligible_source_read, screening_length=_MINIMUM_READ_LENGTH, padding=_ASSEMBLY_PADDING,
                        call_window=call, block_size=wgs_tile_size,
                    ):
                        callable_sites += count
                        remember(calls)
                    yield contig, found
                    continue
                read_groups = (sample_target_groups(tumor, normal, contig, group, length, _ASSEMBLY_PADDING,
                                                    eligible=_eligible_source_read, random=sampling_random,
                                                    screening_length=_MINIMUM_READ_LENGTH)
                               if combined_downsampling else ((group, tumor, normal),))
                for targets, tumor_reads, normal_reads in read_groups:
                    traversal = (OrientationTraversal(counts, targets, length, _ASSEMBLY_PADDING)
                                 if counts is not None and isinstance(tumor_reads, SampledReads) else None)
                    for _, first, stop in targets:
                        start = first - 1
                        windows, count, details = scan_activity(tumor_reads, normal_reads, reference, pon,
                                                               contig, start, stop, length,
                                                               orientation=traversal or counts)
                        if traversal is not None:
                            traversal.add_activity(first, stop, windows, details)
                        callable_sites += count
                        for lo, hi in windows:
                            remember(_call_window(tumor_reads, normal_reads, reference, contig,
                                                  lo + start, hi + start, length, tumor_name, normal_name,
                                                  single_precision=single_precision))
                    if traversal is not None:
                        traversal.finish(tumor_reads, reference.fetch, contig)
                yield contig, found

        write_somatic_calls(raw, lengths, batches(), tumor_name, normal_name, germline=germline, panel=panel,
                            gatk_precision=True)
    with staged_text(stats) as output:
        output.write(f"statistic\tvalue\ncallable\t{callable_sites}.0\n")
    if counts is not None:
        counts.write(orientation)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for path in ("tumor", "normal", "reference", "intervals", "output", "stats"):
        parser.add_argument(path, type=Path)
    parser.add_argument("--tumor-name", required=True)
    parser.add_argument("--normal-name", required=True)
    parser.add_argument("--panel", type=Path)
    parser.add_argument("--germline", type=Path)
    parser.add_argument("--orientation", type=Path)
    parser.add_argument("--combined-downsampling", action="store_true")
    parser.add_argument("--single-precision", action="store_true")
    parser.add_argument("--wgs", action="store_true", help="Use bounded whole-genome tiles")
    args = parser.parse_args()
    call_somatic_shard(args.tumor, args.normal, args.reference, args.intervals, args.output,
                       args.stats, args.tumor_name, args.normal_name, panel=args.panel, germline=args.germline,
                       orientation=args.orientation, combined_downsampling=args.combined_downsampling,
                       single_precision=args.single_precision, wgs_tile_size=WGS_TILE_SIZE if args.wgs else None)


if __name__ == "__main__":
    main()
