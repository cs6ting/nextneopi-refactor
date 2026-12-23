"""Ordered Poisson clustering of RNA observations, without count transfers."""

from scipy.special import gammainc

from .. import immune_clonotypes as engine
from .ordered_cluster import allowed, error, priority, scripts


def _budget(quality, support, preset):
    # The weakest base and the larger background rate bound every edit.
    # Even the smallest possible child has support one.
    peak = error(min(quality)) + max(
        preset.cluster_substitution_rate, preset.cluster_indel_rate
    )
    for edits in (1, 2):
        if gammainc(2, support * peak**edits) <= preset.cluster_correction_power:
            return edits - 1
    return 2


def _accept(parent, child, head, tail, quality, preset, stats):
    if head.source_count <= tail.source_count:
        return False
    candidates = scripts(parent, child)
    if not candidates:
        return False
    # Choose a single shortest path before testing the inclusive N region.
    # Trying another placement after an N-region rejection changes the tree.
    stats["multiple_paths"] += len(candidates) > 1
    path = min(candidates, key=priority)
    lo, hi = head.n_regions.most_common(1)[0][0]
    if sum(lo <= i <= hi for _, i in path) > preset.cluster_n_mutations:
        return False
    accepted = allowed(quality, path, head.source_count, tail.source_count, preset)
    stats["pairs"] += 1
    stats["any"] += accepted
    # Only one path reaches the probability test under the ordered policy.
    stats["nonunique"] = stats["different_verdict"] = 0
    return accepted


def prune(clones, means, preset, stats):
    """Discard satellite clones after all layers have used the original support.

    The mutable clone map belongs to a single chain. Each observation has one
    quality vector, while its support includes all original source identifiers.
    """
    if not preset.cluster_depth or len(clones) < 2:
        return

    def rank(sequence):
        return (
            clones[sequence].source_count,
            sequence.translate(engine._CLONE_NUCLEOTIDE_ORDER),
        )

    ranked = sorted(clones, key=rank, reverse=True)
    index = engine._EditIndex(ranked)
    claimed = {}
    for root in ranked:
        if root in claimed:
            continue
        layer = [root]
        for _ in range(preset.cluster_depth):
            following = []
            for parent in layer:
                head = clones[parent]
                if head.source_count <= 1:
                    continue
                quality = means[parent]
                budget = _budget(quality, head.source_count, preset)
                if not budget:
                    continue
                for child in index.neighbors(parent):
                    if child in claimed:
                        continue
                    if budget == 1 and not engine._within_cluster_distance(
                        parent, child, 1
                    ):
                        continue
                    if _accept(
                        parent, child, head, clones[child], quality, preset, stats
                    ):
                        claimed[child] = root
                        following.append(child)
            if not following:
                break
            layer = sorted(following, key=rank, reverse=True)
    # Use the whole cluster to reconstruct sequence evidence. The count
    # policy discards satellite reads, including deeper descendants.
    for child, root in claimed.items():
        head = clones[root]
        head.core_votes.update(clones[child].core_votes)
        head.satellite_fragments.update(clones[child].fragments)
        head.mapped_fragments.update(clones[child].mapped_fragments)
        del clones[child]
