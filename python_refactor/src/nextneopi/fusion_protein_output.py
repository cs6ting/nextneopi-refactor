"""Assemble and translate the supporting RNA of accepted fusion calls."""

from collections import defaultdict
from dataclasses import dataclass

from pysam import AlignmentFile

from .fusion_multimappers import original_qname
from .fusion_read_consensus import (assemble_fragment_consensus, consensus_protein, format_consensus_peptide,
                                    select_supporting_fragments)
from .fusion_transcript_gaps import fill_transcript_gaps
from .fusion_transcripts import pick_fusion_protein


@dataclass(frozen=True, slots=True)
class FusionProteinTarget:
    identifier: str
    points: tuple
    models: tuple
    distinct_genes: bool
    read_names: frozenset[str]
    merged_split_names: frozenset[str] = frozenset()
    tandem: bool = False
    ordered_support: tuple[str, ...] | None = None
    first_genomic_side: int = 0
    donor_reverse: bool | None = None
    selected_hits: dict[str, int] | None = None
    tandem_hits: dict[str, tuple] | None = None
    assigned_mates: frozenset[str] = frozenset()
    duplicate_names: frozenset[str] = frozenset()
    readthrough_hits: dict[str, tuple] | None = None

    @property
    def bounds(self):
        return tuple((min(tx.bounds[0] for tx in models), max(tx.bounds[1] for tx in models))
                     if models else None for models in self.models)


@dataclass(frozen=True, slots=True)
class FusionProteinCall:
    identifier: str
    donor: str | None
    acceptor: str | None
    protein: tuple[str, int, str, bool] | None
    split: frozenset[str]
    discordant: frozenset[str]
    transcript_sequence: str
    peptide_sequence: str


def _possible_junction_read(read, point):
    if abs(read.reference_start - point.position) > 5 and abs(read.reference_end - 1 - point.position) > 5:
        return False
    cigar = read.cigartuples
    return bool(read.has_tag("SA") or (cigar[0][0] == 4 or cigar[-1][0] == 4))


def _possible_partner_pair(read, point, partner, bounds, partner_bounds, distinct):
    if not read.is_paired or read.mate_is_unmapped or read.next_reference_name != partner.chrom:
        return False
    if read.is_proper_pair and not distinct:
        return False
    reverse = point.direction == "upstream"
    partner_reverse = partner.direction == "upstream"
    if read.is_reverse != reverse or read.mate_is_reverse != partner_reverse:
        return False
    end = read.reference_start if reverse else read.reference_end - 1
    from_junction = (end - point.position) * (1 if reverse else -1)
    own_proximal = -2 <= from_junction <= 200
    own_enclosed = distinct and bounds is not None and bounds[0] <= end < bounds[1] and from_junction >= -2
    if not (own_proximal or own_enclosed):
        return False
    mate = read.next_reference_start
    # A reverse mate is anchored at POS. A forward mate is anchored at its end,
    # which is unavailable until its alignment is read during the second pass.
    if partner_reverse:
        near = partner.position - 2 <= mate <= partner.position + 200
        enclosed = distinct and partner_bounds is not None and partner_bounds[0] <= mate < partner_bounds[1]
        return near or enclosed
    farthest = partner.position + 2
    if distinct and partner_bounds is not None:
        farthest = max(farthest, partner_bounds[1] - 1)
    return mate <= farthest


def _targeted_groups(bam, targets, bounds):
    regions = defaultdict(list)
    names = [set(t.read_names) for t in targets]
    for index, target in enumerate(targets):
        if target.ordered_support is not None:
            continue
        for side, point in enumerate(target.points):
            regions[point.chrom].append((index, side))
    if regions:
        with AlignmentFile(str(bam), "rb") as source:
            for read in source.fetch(until_eof=True):
                if (read.is_unmapped or read.is_paired and read.mate_is_unmapped
                        or read.is_secondary and not read.has_tag("HI") or not read.cigartuples):
                    continue
                for index, side in regions.get(read.reference_name, ()):
                    if read.query_name in names[index]:
                        continue
                    target = targets[index]
                    point, partner = target.points[side], target.points[1 - side]
                    if (_possible_junction_read(read, point) or not read.is_secondary and not read.is_supplementary
                            and _possible_partner_pair(read, point, partner, bounds[index][side],
                                                       bounds[index][1 - side], target.distinct_genes)):
                        names[index].add(read.query_name)
    wanted = {original_qname(name) for group in names for name in group}
    grouped = defaultdict(list)
    with AlignmentFile(str(bam), "rb") as source:
        for read in source.fetch(until_eof=True):
            if (read.query_name in wanted and not read.is_unmapped and not (read.is_paired and read.mate_is_unmapped)
                    and (not read.is_secondary or read.has_tag("HI"))):
                grouped[read.query_name].append(read)
    for selected in names:
        # Distinct HI votes can share one BAM template. Keep the physical
        # identity as the dictionary key until fragment_from_reads picks HI.
        yield {name: grouped[raw] for name in selected if (raw := original_qname(name)) in grouped}


def _unique_fragments(fragments):
    owners = set()
    result = {}
    for name, fragment in sorted(fragments.items()):
        geometry = fragment.duplicate_key
        if geometry is not None:
            if geometry in owners:
                continue
            owners.add(geometry)
        result[name] = fragment
    return result


def _unresolved_orientation(target, consensus):
    first, second = target.points
    if first.direction != second.direction or "|" not in consensus.sequence:
        return False
    left, right = ({model.strand for model in models} for models in target.models)
    if len(left) != 1 or left != right:
        return False
    split = consensus.sequence.index("|"), consensus.sequence.rindex("|")
    arms = consensus.coordinates[:split[0]], consensus.coordinates[split[1] + 1:]
    # The breakpoints face the same direction and both genes have the same
    # strand. Without observed exon bases, either partner could start the RNA.
    return not any(start <= position < stop for arm, models in zip(arms, target.models, strict=True)
                   for position in arm if position is not None
                   for model in models for start, stop in model.exons)


def fusion_protein_calls(bam, fasta, targets, *, external_duplicate_marking=False, deduplicate=True,
                         excluded_splits=frozenset(), fill_sequence_gaps=False, exon_boundaries=None):
    """Yield protein calls, preserving the donor-first order of accepted events."""
    if not targets:
        return
    bounds = [target.bounds for target in targets]
    for target, region, groups in zip(targets, bounds, _targeted_groups(bam, targets, bounds), strict=True):
        if deduplicate and target.ordered_support is not None:
            # A global duplicate owner may be absent from this candidate.
            # The internal member key keeps different HIs distinguishable.
            groups = {name: reads for name, reads in groups.items() if name not in target.duplicate_names}
        elif deduplicate and external_duplicate_marking:
            def duplicate(name, reads):
                hi = (target.selected_hits or {}).get(name)
                return any(read.is_duplicate for read in reads if not read.is_supplementary
                           and (not read.is_secondary if hi is None else
                                (read.get_tag("HI") if read.has_tag("HI") else 1) == hi))

            groups = {name: reads for name, reads in groups.items() if not duplicate(name, reads)}
        fragments = select_supporting_fragments(fasta, target.points, groups, gene_bounds=region,
                                                distinct_genes=target.distinct_genes,
                                                selected_hits=target.selected_hits, tandem_hits=target.tandem_hits,
                                                readthrough_hits=target.readthrough_hits,
                                                assigned_mates=target.assigned_mates)
        if excluded_splits:
            fragments = {name: fragment for name, fragment in fragments.items()
                         if name not in excluded_splits or name in target.read_names or fragment.supplementary is None}
        if target.merged_split_names:
            fragments = {name: fragment for name, fragment in fragments.items()
                         if name not in target.merged_split_names or fragment.supplementary is None}
        if deduplicate and not external_duplicate_marking and target.ordered_support is None:
            fragments = _unique_fragments(fragments)
        consensus = assemble_fragment_consensus(fasta, target.points, fragments,
                                                ordered_names=target.ordered_support,
                                                first_genomic_side=target.first_genomic_side,
                                                donor_reverse=target.donor_reverse)
        translate = consensus_protein
        if fill_sequence_gaps:
            def translate(reference, points, donor, acceptor, raw):
                filled = fill_transcript_gaps(reference, raw, donor, acceptor, target.tandem)
                return consensus_protein(reference, points, donor, acceptor, filled)
        donor, acceptor, protein = pick_fusion_protein(
            fasta, target.points, target.models, consensus, translate, exon_boundaries=exon_boundaries)
        if fill_sequence_gaps:
            consensus = fill_transcript_gaps(fasta, consensus, donor, acceptor, target.tandem)
        peptide_sequence = format_consensus_peptide(fasta, donor, acceptor, consensus, protein)
        transcript_sequence = consensus.sequence
        if target.ordered_support is None and donor is None and acceptor is None and _unresolved_orientation(target, consensus):
            transcript_sequence = "."
        yield FusionProteinCall(target.identifier, donor.name if donor else None, acceptor.name if acceptor else None,
                                protein, consensus.split_fragments, consensus.discordant_fragments,
                                transcript_sequence, peptide_sequence)
