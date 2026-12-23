# SPDX-License-Identifier: Apache-2.0
# Fixed-bound adaptation of the project's immune_seeded_alignment offset scorer.
# MiLib 2.3.0 scorer copyright (c) 2022 MiLaboratories Inc.
"""Candidate scoring when a paired V search fixes *both* target ends.

The regular mapper floats one end and discounts unoccupied flank seeds. The
extra left-target V search instead counts all seed slots within the predicted
reference coverage. This change precedes relative filtering and bounded DP.
"""

from bisect import bisect_left, bisect_right
from collections import defaultdict

from nextneopi import immune_seeded_alignment as kernel
from nextneopi.immune_seed_fast import mapper_seed_positions


def fixed_offsets(pairs, seeds, ref_length, begin, length):
    """Score sorted (offset, seed_index) pairs under the active RNA profile."""
    if len(pairs) < 2:
        return None
    center = kernel.offset_cluster(pairs)
    first = bisect_left(seeds, max(center, begin))
    end = bisect_right(seeds, min(center + ref_length, length) - kernel.WORD)
    if end - first < 2:
        return None
    offsets = [None] * (end - first)
    for offset, pos in reversed(pairs):
        if not first <= pos < end or abs(offset - center) > 2:
            continue
        old = offsets[pos - first]
        if old is None or abs(old - center) > abs(offset - center):
            offsets[pos - first] = offset

    # Suppress a zigzag before charging the missing-seed penalty.
    following = prior = None
    for i in reversed(range(len(offsets))):
        current = offsets[i]
        if current is None:
            continue
        if following is not None:
            middle = offsets[prior]
            if (offsets[following] - middle) * (middle - current) < 0:
                offsets[prior] = None
                following, prior = None, i
                continue
        following, prior = prior, i

    f32 = kernel.float32
    missing, shift = f32(-0.1), f32(-0.3)
    score = 0.0
    for offset in offsets:
        score = f32(score + (missing if offset is None else 1))
    if score < 1.5:
        return None

    # Fixed left and right bounds imply no floating-flank gain or pruning.
    anchors = []
    previous = None
    for i in reversed(range(len(offsets))):
        offset = offsets[i]
        if offset is None:
            continue
        q = seeds[first + i]
        r = q - offset
        if previous is not None:
            if r >= anchors[-1][0]:
                continue
            score = f32(score + f32(abs(offset - previous) * shift))
        anchors.append((r, q))
        previous = offset
    if score < 1.5:
        return None
    return center, score, tuple(reversed(anchors))


def fixed_map(mapper, target, seeds, begin=0):
    """Reuse the existing reference index, preserving reference traversal order."""
    occurrences = defaultdict(list)
    for i, q in enumerate(seeds):
        for identifier, ref_pos in mapper.index.get(target[q : q + kernel.WORD], ()):
            occurrences[identifier].append((q - ref_pos, i))
    retained = []
    for identifier in sorted(occurrences, reverse=True):
        result = fixed_offsets(
            sorted(occurrences[identifier]),
            seeds,
            len(mapper.sequences[identifier]),
            begin,
            len(target),
        )
        if result is not None:
            center, score, anchors = result
            retained.append(kernel._Candidate(center, identifier, score, anchors))
    floor = max((hit.score for hit in retained), default=0) * mapper.relative_cutoff
    return [hit for hit in retained if hit.score >= floor]


def fixed_right(sequence, rng, survey, rules, bounded):
    """Re-search a V target with neither end floating."""
    seeds = mapper_seed_positions(sequence, 0, rng, *rules.distances)
    rule = survey.pan.read_rules["V"]
    mapper = survey.val.mappers["V"]
    hits = []
    for item in fixed_map(mapper, sequence, seeds):
        gene = survey.val.segments["V"][item.ref_id]
        hit = bounded(gene.sequence, sequence, item.anchors, 0, kernel)
        if hit.score >= rule.minimum_score:
            hits.append((gene, hit))
    if not hits:
        return {}
    hits.sort(key=lambda pair: -pair[1].score)
    # The fixed and floating searches both multiply in double precision.
    floor = hits[0][1].score * kernel.float32(rule.relative_score)
    if len(hits) > rule.max_hits:
        floor = max(floor, hits[rule.max_hits - 1][1].score)
    return {g: h for g, h in hits if h.score >= floor}
