"""Phred consensus for the RNA contig assembler without subcloning."""

from itertools import pairwise
from math import log10

from ..immune_quality import MAX_CONSENSUS_QUALITY, beta_phred

# Tied nucleotide codes precede the empty allele and dynamically assigned
# sequences. The pileup uses "-" for a deletion and "" for an empty insertion.
_ORDER = {"A": 0, "G": 1, "C": 2, "T": 3, "": 4, "-": 4}


def passes_minimum(clone, preset):
    """Check per-base assembled quality before clustering.

    The RNA beta accumulator contains evidence from exact observations only.
    Its weakest position determines acceptance. The mean quality vector used
    for edit probabilities and the later block consensus are independent.
    """
    if preset.beta_quality:
        if not clone.beta_support:
            return False
        weakest = min(clone.beta_support)
        return beta_phred(weakest, weakest) >= preset.min_clone_quality
    return bool(clone.quality) and min(clone.quality) >= preset.min_clone_quality


def _confidence(winner, total):
    # Preserve the subtraction and truncation of the full-sequence assembler.
    # Taking the logarithm of (total - winner) / total can differ by one Phred.
    if winner == total:
        return min(MAX_CONSENSUS_QUALITY, winner)
    residual = 1.0 - winner / total
    if residual == 0.0:
        return min(MAX_CONSENSUS_QUALITY, winner)
    return min(MAX_CONSENSUS_QUALITY, winner, int(-10.0 * log10(residual)))


def apply_core(qualities, lo, hi, clone):
    """Return qualities with the half-open CDR3 interval scored as one allele.

    Each core_votes entry sums the minimum Phred of each observed junction
    with that sequence. A joined observation contributes once. Corrected and
    clustered observations retain their original sequence when voting.
    """
    if not 0 <= lo < hi <= len(qualities):
        raise ValueError("Invalid CDR3 quality interval")
    weights = clone.core_votes.values()
    if not weights:
        raise ValueError("Missing CDR3 quality evidence")
    score = _confidence(max(weights), sum(weights))
    return tuple(qualities[:lo]) + (score,) * (hi - lo) + tuple(qualities[hi:])


def column(observations, settings):
    """Call one unsplit flank column from (allele, Phred, edge) multiplicities.

    Outside subcloning regions every observation is marked as an edge for
    branching purposes. The output thresholds still apply to the pooled votes.
    An uncovered column has no call. A covered but ambiguous column follows
    the preset's ambiguity policy.
    """
    if settings.subcloning_regions:
        raise ValueError("RNA column calls require an unsplit contig")
    sums = {}
    for (allele, quality, _edge), count in observations.items():
        if count > 0:
            sums[allele] = sums.get(allele, 0) + quality * count
    if not sums:
        return None
    if len(sums) == 1:
        allele, winner = next(iter(sums.items()))
        total = winner
    else:
        total = sum(sums.values())
        allele = max(sums, key=lambda base: (sums[base], -_ORDER.get(base, 5)))
        winner = sums[allele]
    if winner < settings.output_share * total or winner < settings.output_quality:
        return None if settings.discard_ambiguous else ("N", 0)
    return allele, _confidence(winner, total)


def gap_quality(qualities, position):
    """Score an empty aligned interval at a target coordinate.

    Use the available target neighbors at offsets -1 and +1, including when
    the empty interval represents the absence of an insertion.
    """
    if not 0 <= position <= len(qualities):
        raise ValueError("Gap position outside the target")
    if not position:
        return qualities[1] if len(qualities) > 1 else 0
    left = qualities[position - 1]
    if position + 1 >= len(qualities):
        return left
    return (left + qualities[position + 1]) // 2


def aligned_votes(columns, sequence, qualities, hit, count, *, reverse, discard):
    """Vote once for each reference base with its following insertion.

    The V flank is stored in reverse order, outward from CDR3. Walk each
    path from its original 3' end so that a run of inserted bases belongs
    to its preceding reference base. Query slices stay in pileup order.
    A deletion uses neighbours in the original target orientation.
    """
    # Terminal deletions have no query support on their outside. Only the
    # interval between the first and last observed bases can cast gap votes.
    steps = hit.positions
    lo_index, hi_index = 0, len(steps) - 1
    while lo_index < hi_index and steps[lo_index][1] == steps[lo_index + 1][1]:
        lo_index += 1
    while hi_index > lo_index and steps[hi_index][1] == steps[hi_index - 1][1]:
        hi_index -= 1
    if lo_index >= hi_index:
        return
    steps = steps[lo_index : hi_index + 1]
    path = steps if reverse else reversed(steps)
    boundary = hit.start if reverse else hit.stop
    for (r0, _), (r1, pos) in pairwise(path):
        if r0 == r1:
            continue
        if reverse:
            ref, lo, hi = r0, boundary, pos
            # At the original 5' end there is no preceding reference
            # column. Include the entire leading insertion in the first
            # covered interval, without consuming the unaligned overhang.
            if r1 == steps[-1][0]:
                hi = hit.stop
        else:
            ref, lo, hi = r1, pos, boundary
            if r1 == steps[0][0]:
                lo = hit.start
        boundary = pos
        if lo == hi:
            allele = "-"
            score = (
                gap_quality(qualities[::-1], len(qualities) - lo)
                if reverse
                else gap_quality(qualities, lo)
            )
        elif hi == lo + 1:
            allele, score = sequence[lo], qualities[lo]
        else:
            allele, score = sequence[lo:hi], min(qualities[lo:hi])
        if "N" in allele:
            if discard:
                continue
            allele, score = "N", 0
        columns[ref][allele, score, True] += count
