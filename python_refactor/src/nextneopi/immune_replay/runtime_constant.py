"""RNA constant-gene annotation from alignment evidence."""

from collections import Counter
from copy import deepcopy
from math import floor

from ..immune_seeded_alignment import float32
from .assembly_realign import ranked
from .paired_filter import _chains


def scores(observations, count, rule):
    """Return ranked C scores from exact-junction observations.

    The counter contains (gene name, alignment score) multiplicities. Count
    each nonempty C panel once in the shared denominator. An observation can
    support several genes. A missing gene in a nonempty panel contributes zero.
    """
    sums = Counter()
    for (name, value), n in observations.items():
        if n > 0:
            sums[name] += n * value
    if not sums:
        return []
    if count <= 0:
        raise ValueError("C evidence requires a positive observation count")

    # The threshold comparison precedes averaging. Rounding operates on
    # single-precision tenths, then ties are sorted by gene ID.
    threshold = float32(float32(max(sums.values())) * float32(rule.relative_score))
    result = []
    for name, total in sums.items():
        if total > threshold:
            tenths = float32(float32(10.0 * float32(total)) / float32(count))
            result.append((name, floor(tenths + 0.5) / 10))
    result.sort(key=lambda hit: (-hit[1], hit[0]))
    return result[: rule.max_hits]


def joined(survey, targets, variables, joining, rng):
    """Annotate an assembled bundle before the V/J extension steps.

    Start on the final target with any J hit. On each remaining target, the
    highest-scoring J across the bundle bounds the C search when present.
    Only the private stream advances. Different loci share a target's draws.
    """
    if len(targets) != len(variables) or len(targets) != len(joining):
        raise ValueError("Inconsistent V/J target count")
    leaders = ranked(joining)
    if not leaders:
        return ()

    def loci(lanes):
        return {locus for lane in lanes for gene in lane for locus in _chains(gene)}

    allowed = sorted(loci(variables) & loci(joining))
    if not allowed:
        return ()
    first = max(i for i, hits in enumerate(joining) if hits)
    stream = deepcopy(rng)
    totals = Counter()
    for i in range(first, len(targets)):
        parent = joining[i].get(leaders[0])
        start = parent.q1 if parent else 0
        window = {}
        for j, locus in enumerate(allowed):
            local = stream if j == len(allowed) - 1 else deepcopy(stream)
            window.update(survey.bounded(targets[i], start, local, locus))
        for name, match in window.items():
            totals[name] += match.score
    if not totals:
        return ()
    stem = "align.parameters.cParameters."
    relative = survey.opt[stem + "relativeMinScore"]
    limit = survey.opt[stem + "maxHits"]
    threshold = float32(float32(max(totals.values())) * float32(relative))
    order = sorted(totals, key=lambda name: (-totals[name], name))
    return tuple(
        ("C", name, int(totals[name]))
        for name in order[:limit]
        if totals[name] >= threshold
    )
