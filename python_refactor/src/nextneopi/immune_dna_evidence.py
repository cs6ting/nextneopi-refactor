"""Validate direct calls and assemble full exome targets in input order."""

from dataclasses import replace

from . import immune_alignment_counts as counts
from . import immune_clonotypes as engine
from .immune_seeded_alignment import seeded_terminal_joining


def reject(panel, hit, reads):
    """Check the selected J after the paired-end decision, before direct counting."""
    if isinstance(hit, engine._ConsensusChoice):
        hit = hit.resolve(panel.preset.bad_quality, panel.preset.max_bad_fraction)
    joining = hit.calls["J"]
    target = hit.target
    if target is None:
        return None
    query_gap = len(target.sequence) - joining.stop
    ref_gap = len(joining.segment.sequence) - joining.ref_stop
    if hit.mate is None:
        minimum = dict(panel.preset.external_parameters)["align.parameters.jParameters.minSumScore"]
        if joining.score < minimum and min(query_gap, ref_gap) > panel.preset.alignment_boundary_tolerance:
            return "weak_internal_J"
    elif query_gap == 0 and ref_gap > 0 and len(reads) == 2:
        for mate, upstream in engine._disjoint_mates(target, reads):
            if upstream:
                continue
            options = seeded_terminal_joining(panel.by_chain[hit.chain, "J"], mate.sequence, 0)
            if options and all(
                segment != joining.segment and other.score > joining.score
                and other.r1 == len(segment.sequence) and segment.anchor is not None
                and other.r0 <= segment.anchor <= other.r1 - 3
                for segment, other in options
            ):
                return "stronger_complete_downstream_J"
    return None


def supports_round(panel, min_n_overlap, min_n_share, minimum_overlap, seed_length, identity, max_quality):
    """The exact overlap projection is calibrated only for the release exome settings."""
    preset = panel.preset
    release = engine.load_clonotype_preset("exome-seq")
    return engine._release_exome_alignment(preset) and (
        min_n_overlap, min_n_share, minimum_overlap, seed_length, identity, max_quality,
        preset.partial_quality_merging,
    ) == (
        release.minimum_n_overlap, release.minimum_n_overlap_share,
        release.minimum_partial_overlap, release.partial_seed_length,
        release.minimum_partial_identity, release.max_partial_quality,
        release.partial_quality_merging,
    )


def assemble_round(partials, panel):
    """Join full targets and consume *all* alternatives of each contributing source."""
    left, right = [], []
    indexed = {}
    consumed = set()
    recovered = []
    sources = []
    for index, part in enumerate(partials):
        source = getattr(part, "source_id", None)
        # Plain Partial instances carry one independent source per record.
        source = (source if source is not None and source >= 0 else -1 - index,)
        sources.append(source)
        hit = part.hit
        kind, chain = hit.segment.kind, hit.segment.chain
        floor = panel.preset.minimum_alignment_score
        if kind == "V" and getattr(part, "extra_variable", False):
            # Only a V rechecked against an observed strong J may use the lower bound.
            floor = min(100, floor)
        if hit.score < floor or part.target is None or hit.anchor is None:
            continue
        if kind == "V":
            bucket, anchor, edge = left, hit.anchor, hit.stop
        elif kind == "J":
            bucket, anchor, edge = right, hit.anchor + 3, hit.start
        else:
            continue
        key = source, chain, part.target.sequence, anchor, edge
        if (kind, key) not in indexed:
            bucket.append(key)
            indexed[kind, key] = part
    if not left or not right:
        return [], list(partials)

    def emit(li, ri, chain, v, j, va, ve, ja, je, overlap, cdr3):
        before = indexed["V", (li, chain, v, va, ve)]
        after = indexed["J", (ri, chain, j, ja, je)]
        shift = len(v) - overlap
        target = engine._merge_reads(before.target, after.target, overlap, sum_equal=True,
                                     max_quality=panel.preset.max_partial_quality)
        end = shift + ja
        if target.sequence[va:end] != cdr3 or li == ri or not consumed.isdisjoint((li, ri)):
            raise ValueError("Inconsistent exome partial assembly")
        joining = after.hit
        joining = replace(
            joining, start=shift + joining.start, stop=shift + joining.stop, anchor=shift + joining.anchor,
            positions=tuple((ref, shift + pos) for ref, pos in joining.positions),
        )
        calls = panel._optional_calls(target.sequence, chain, before.hit, joining, False)
        scores = before.hit.score, joining.score
        junction = engine.Junction(
            chain, engine.Read(cdr3, target.quality[va:end]), (sum(scores), min(scores)), calls,
            (ve - va, shift + je - va), target, va, joined_partials=True,
            source_bundles=before.source_bundles + after.source_bundles,
        )
        if getattr(before, "upstream_mate", None) is not None:
            from .immune_dna_edges import joined_variable_mate
            junction = joined_variable_mate(panel, junction, before.upstream_mate)
        recovered.append(junction)
        consumed.update((li, ri))

    # The count projection performs exact, longest-first matching and checks
    # non-template overlap after removing D. It keeps source order for ties.
    counts.project(left, right, counts.d_locator(panel.reference, "exome-seq"), emit)
    unused = [part for source, part in zip(sources, partials, strict=True) if source not in consumed]
    return recovered, unused
