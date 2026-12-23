"""Read-backed annotations for the standard, seeded paired exome path."""

from dataclasses import replace

from . import immune_clonotypes as engine
from .immune_replay import paired_filter, paired_order
from .immune_replay.runtime_counts import _reference_id
from .immune_replay.runtime_hit_scores import diversity_hits
from .immune_replay.runtime_search_reads import resolve


def _resolved_read(read):
    """Draw each wildcard from the original mate, before trimming or reversing."""
    if "N" not in read.sequence:
        return read
    before, after = read.trimmed_tips
    bases, scores = resolve(before + read.sequence + after,
                            bytes(len(before)) + bytes(read.quality) + bytes(len(after)))
    core = slice(len(before), len(bases) - len(after))
    return engine.Read(bases[core], tuple(scores[core]), read.trimmed_tips)


def resolve_wildcard_flanks(preset, hit, pair):
    """Resolve input wildcards while preserving the CDR3 and true mate conflicts."""
    if isinstance(hit, engine._ConsensusChoice):
        return engine._ConsensusChoice(resolve_wildcard_flanks(preset, hit.single, pair),
                                       resolve_wildcard_flanks(preset, hit.paired, pair))
    target = hit.target
    if (not preset.replace_wildcards or target is None or "N" not in target.sequence
            or not any("N" in read.sequence for read in pair)):
        return hit
    resolved = tuple(_resolved_read(read) for read in pair)
    for old, new in zip(pair, resolved, strict=True):
        if old == target or old.reverse() == target:
            projected = new if old == target else new.reverse()
            break
    else:
        if len(pair) != 2:
            return hit
        merged = engine._merge_mates(*pair, preset)
        if merged is None or target not in (merged, merged.reverse()):
            return hit
        updated = engine._merge_mates(*resolved, preset)
        if updated is None or len(updated.sequence) != len(merged.sequence):
            return hit
        projected = updated if merged == target else updated.reverse()
    lo = hit.target_offset
    hi = lo + len(hit.read.sequence)
    bases = list(target.sequence)
    qualities = list(target.quality)
    for i, base in enumerate(bases):
        if base == "N" and not lo <= i < hi and projected.quality[i] == 0:
            bases[i] = projected.sequence[i]
            qualities[i] = 0
    return replace(hit, target=engine.Read("".join(bases), tuple(qualities), target.trimmed_tips))


def capped_d_hits(panel, chain, sequence, start, stop):
    """Apply the reference-map cap before sorting by gene name."""
    if _reference_id(panel.reference, panel.preset.library_name) is None:
        return None
    return diversity_hits(panel, chain, sequence, start, stop)


def paired_v_alternatives(panel, chain, sequence, lo, hi, clone, hits, scores):
    """Rank an unopposed V target as a pair before applying the hit cap."""
    rule = panel.clone_rules["V"]
    if not 1 < len(hits) < rule.max_hits or clone.count != 1 or len(clone.fragments) != 1:
        return hits
    fragment, mate = next(iter(clone.fragments))
    if (mate is None or fragment is None or (fragment[0], *fragment[2:]) != (sequence, lo, hi)
            or hits[0].start or hits[0].anchor != lo):
        return hits
    top = scores.get(("V", hits[0].segment.name))
    if top is None or any(scores.get(("V", hit.segment.name)) != top for hit in hits):
        return hits
    reference = _reference_id(panel.reference, panel.preset.library_name)
    if reference is None:
        return hits
    key = chain, "V"
    partner = engine.Read(*mate)
    if any(panel._read_groups(view.sequence, detailed=True).get(key) for view in (partner, partner.reverse())):
        return hits
    raw = panel._read_groups(sequence, detailed=True)
    read_rule = panel.read_rules["V"]
    candidates = {}
    for gene, bound, batched in raw.candidates.get(key, ()):
        if bound is not None and bound < top * read_rule.relative_score:
            continue
        hit = raw._candidate_hit(gene, bound, batched, read_rule.scoring)
        if (hit is not None and hit.score >= max(read_rule.minimum_score, top * read_rule.relative_score)
                and hit.stop - hit.start >= read_rule.minimum_length):
            candidates[gene] = hit
    if len(candidates) <= len(hits):
        return hits
    ranked = sorted(candidates.values(), key=lambda h: (-h.score, h.segment.name))
    floor = ranked[min(len(ranked), read_rule.max_hits) - 1].score
    ordered = {h.segment: h for h in ranked if h.score >= floor}
    cutoff = paired_filter.FilterRules.from_profile(panel.preset, panel.read_rules).variable
    selected = paired_order.pair_order(reference)(ordered, {}, cutoff)
    selected.sort(key=lambda row: (-row[3], row[0].name))
    # Require the independently verified leaders, in the same order.
    if [r[0] for r in selected[:len(hits)]] != [h.segment for h in hits] or selected[0][3] != top:
        return hits
    extra = []
    for gene, read, _, score in selected[len(hits):rule.max_hits]:
        if score < top * rule.relative_score:
            break
        if (read.start, read.stop, read.anchor) != (hits[0].start, hits[0].stop, lo):
            return hits
        core = engine._anchored_variable_core(sequence[lo:hi], lo, read, read_rule.scoring, allow_edits=True)
        if core is None:
            return hits
        extra.append((core, score))
    scores.update({("V", core.segment.name): score for core, score in extra})
    return [*hits, *(core for core, _ in extra)]
