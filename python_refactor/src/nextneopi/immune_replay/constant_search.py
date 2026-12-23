"""Constant-region candidates for a single mate in a paired RNA search."""


def bounded(seq, start, rng, chain, *, survey, support_c, align_bounded, kernel):
    """Find C hits with fixed flanks on the original target coordinates.

    The seed mapper determines whether the query has sufficient evidence.
    Minimum alignment length contributes to its seed filter. It is not a
    separate cutoff on the target suffix or the resulting alignment span.
    Downstream pairing combines the scores for the same gene across mates.
    """
    rule = survey.pan.read_rules["C"]
    seeds = support_c.mapper_seed_positions(seq, start, rng, 4, 10)
    if chain not in support_c.maps:
        return {}

    hits = {}
    for candidate in support_c.maps[chain].map(seq, seeds, start):
        ref = support_c.refs[chain][candidate.ref_id]
        hit = align_bounded(ref.sequence, seq, candidate.anchors, start, kernel)
        if hit.score >= rule.minimum_score:
            hits[ref.name] = hit
    if not hits:
        return {}

    ranked = sorted(hits, key=lambda name: (-hits[name].score, name))
    floor = hits[ranked[0]].score * rule.relative_score
    if len(ranked) > rule.max_hits:
        # Include all ties at the single-mate limit before combining the ends.
        floor = max(floor, hits[ranked[rule.max_hits - 1]].score)
    return {name: hits[name] for name in ranked if hits[name].score >= floor}
