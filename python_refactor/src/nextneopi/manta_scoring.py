"""Connect assembled local Manta indels to paired-WES evidence and models."""

from dataclasses import dataclass

from .manta_depth import EVIDENCE_DEPTH_FACTOR, VCF_DEPTH_FACTOR
from .manta_fragment_distribution import FragmentDistribution
from .manta_genotyping import DiploidCall, JunctionEvidence, SomaticCall, _support, score_diploid, score_somatic
from .manta_pair_scoring import (collect_pair_evidence, collect_spanning_pair_evidence, normal_breakend_depth,
                                 resolve_pair_split_conflicts)
from .manta_refinement import Breakend, RefinedIndel, RefinedJunction, spanning_scoring_targets
from .manta_split_scoring import add_split_evidence


@dataclass(frozen=True)
class SVScores:
    diploid: DiploidCall
    somatic: SomaticCall
    pair_counts: tuple[tuple[int, int], tuple[int, int]]
    split_counts: tuple[tuple[int, int], tuple[int, int]]
    breakend_depths: tuple[int, int] = (0, 0)


def _score_junction(junction, extreme_fragment_size, depths):
    splits, pairs = zip(*(_support(fragments, 0.) for fragments in junction.samples), strict=True)
    return SVScores(score_diploid((junction,), 1, extreme_fragment_size), score_somatic((junction,)),
                    tuple(map(tuple, pairs)), tuple(splits), depths)


def _junction_depth(sources, arms, chromosome_depth):
    depths, mq0 = [0, 0], [0., 0.]
    excessive = skip_evidence = False
    for index, arm in enumerate(arms):
        expected = chromosome_depth.get(arm.contig, 0.) if chromosome_depth is not None else None
        cutoff = expected * EVIDENCE_DEPTH_FACTOR if expected is not None else None
        depths[index], mq0[index] = normal_breakend_depth(sources[:1], arm, cutoff=cutoff)
        if expected is not None:
            excessive |= depths[index] > expected * VCF_DEPTH_FACTOR
            if depths[index] > cutoff:
                skip_evidence = True
                break
    return tuple(depths), max(mq0), excessive, skip_evidence


def score_assembled_indel(sources, contig: str, call: RefinedIndel,
                          distributions: tuple[FragmentDistribution | None, FragmentDistribution | None],
                          extreme_fragment_size: int | None, *, chromosome_depth=None) -> SVScores:
    """Collect evidence and score one local assembly with normal first."""
    span = call.right_breakpoint - call.left_breakpoint
    insert_size = len(call.inserted)
    if span < 1 or (max(span, insert_size) > 1000 and call.partial_insertion is None):
        raise ValueError("Local assembly scoring requires an explicit indel or a partial insertion")
    width = call.repeat_width + 1
    arms = (Breakend(contig, call.left_breakpoint, call.left_breakpoint + width, "right"),
            Breakend(contig, call.right_breakpoint, call.right_breakpoint + width, "left"))
    depths, low_mapq, excessive, skip_evidence = _junction_depth(sources, arms, chromosome_depth)
    samples = [(), ()]
    if not skip_evidence:
        for sample, (source, distribution) in enumerate(zip(sources, distributions, strict=True)):
            fragments = {}
            if distribution is not None:
                fragments = collect_pair_evidence(source, arms, distribution, insert_size=insert_size, scan_alternate=True,
                                                  alternate_targets=call.alternate_targets if insert_size >= 100 else None,
                                                  partial_insertion=call.partial_insertion)
            add_split_evidence(source, arms, call.reference_targets, call.alternate_targets, fragments)
            samples[sample] = tuple(resolve_pair_split_conflicts(fragments[name], search_alternate=True)
                                    for name in sorted(fragments))
    kinds = "INS" if insert_size > span else "DEL"
    junction = JunctionEvidence(tuple(samples), kinds, span, mq0_fraction=low_mapq, exceeds_normal_depth=excessive,
                                insertion_sequence_size=insert_size)
    return _score_junction(junction, extreme_fragment_size if distributions[0] is not None else None, depths)


def score_imprecise_junction(sources, candidate, event_type: str,
                             distributions: tuple[FragmentDistribution | None, FragmentDistribution | None],
                             extreme_fragment_size: int | None, *, chromosome_depth=None) -> SVScores:
    """Genotype one imprecise DEL, DUP or BND using its linked read pairs."""
    first, second = candidate.first, candidate.second
    if second is None or event_type not in ("DEL", "DUP", "BND"):
        raise ValueError("Scoring an imprecise junction requires two breakends and a supported SV type")
    arms = _candidate_arms(candidate)
    depths, low_mapq, excessive, skip_evidence = _junction_depth(sources, arms, chromosome_depth)
    samples = [(), ()]
    for sample, (source, distribution) in enumerate(zip(sources, distributions, strict=True)):
        if skip_evidence or distribution is None:
            continue
        fragments = collect_spanning_pair_evidence(source, arms, distribution, candidate.fragments, sample)
        samples[sample] = tuple(fragments[name] for name in sorted(fragments))
    distance = abs((first.start + first.stop - 1) // 2 - (second.start + second.stop - 1) // 2)
    size = distance if first.contig == second.contig else None
    junction = JunctionEvidence(tuple(samples), event_type, size, mq0_fraction=low_mapq, exceeds_normal_depth=excessive)
    return _score_junction(junction, extreme_fragment_size if distributions[0] is not None else None, depths)


def _candidate_arms(candidate):
    return tuple(Breakend(bp.contig, bp.start, bp.stop, bp.direction)
                 for bp in (candidate.first, candidate.second))


def score_assembled_junction(sources, reference, candidate, event: RefinedJunction, event_type: str,
                             distributions: tuple[FragmentDistribution | None, FragmentDistribution | None],
                             extreme_fragment_size: int | None, *, chromosome_depth=None) -> SVScores:
    """Score a precise spanning junction with linked pairs and both forward-strand split targets."""
    arms = event.first, event.second
    first, second = arms
    size = abs((first.start + first.stop - 1) // 2 - (second.start + second.stop - 1) // 2)
    if first.contig != second.contig:
        size = None
    depths, low_mapq, excessive, skip_evidence = _junction_depth(sources, arms, chromosome_depth)
    samples = [(), ()]
    if not skip_evidence:
        ref_targets, alt_targets = spanning_scoring_targets(reference, *_candidate_arms(candidate), event)
        scan_alternate = (event_type == "DEL" and size is not None and extreme_fragment_size is not None
                          and 0 < size <= 2 * extreme_fragment_size)
        for sample, (source, distribution) in enumerate(zip(sources, distributions, strict=True)):
            if distribution is None:
                fragments = {}
            elif scan_alternate:
                ordered = tuple(sorted(arms, key=lambda arm: arm.start))
                fragments = collect_pair_evidence(source, ordered, distribution, insert_size=len(event.inserted),
                                                  scan_alternate=True)
            else:
                fragments = collect_spanning_pair_evidence(source, arms, distribution, candidate.fragments, sample)
            add_split_evidence(source, arms, ref_targets, alt_targets, fragments)
            samples[sample] = tuple(resolve_pair_split_conflicts(fragments[name], search_alternate=size is not None and size <= 1000)
                                    for name in sorted(fragments))
    junction = JunctionEvidence(tuple(samples), event_type, size, mq0_fraction=low_mapq, exceeds_normal_depth=excessive,
                                insertion_sequence_size=len(event.inserted))
    return _score_junction(junction, extreme_fragment_size if distributions[0] is not None else None, depths)
