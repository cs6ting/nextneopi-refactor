"""Reverse-transcription artifact decisions in Arriba 2.4.0."""

from ctypes import c_float
from collections import Counter


def expression_cutoff(counts, quantile=0.998):
    ranked = sorted(counts.values())
    if not ranked:
        return 0
    index = int(c_float(c_float(quantile).value * len(ranked)).value)
    return ranked[min(index, len(ranked) - 1)]


def rt_breakpoint_counts(annotated, merged, splice_states=None):
    counts = Counter()
    for key, evidence, sites, _ in annotated:
        genes = key[2:]
        if (genes[0] == genes[1] or key in merged
                or not evidence.split_reads and not evidence.discordant_mates
                and evidence.rejection_reason() == "uninteresting_contigs"
                or not (evidence.split_reads or evidence.realigned_splits or
                        any(side < 2 for side, _ in evidence.filtered_fragments or ()))):
            continue
        state = (splice_states or {}).get(key)
        spliced = any(state[1]) if state is not None and state[0] is evidence else "splice-site" in sites
        if not spliced and (evidence.strand_exonic == 3 or not evidence.assembled and sites == ("exonic", "exonic")):
            counts[genes] += 1
            counts[genes[::-1]] += 1
    return counts


def rt_clipped_count(points, active_mates, clipped_ends):
    counts = [0, 0]
    for name in active_mates:
        for chrom, pos in clipped_ends.get(name, ()):
            for side, point in enumerate(points):
                if chrom == point.chrom and pos == point.position:
                    counts[side] += 1
                    break
    return min(counts)


def rt_artifact(expression, threshold, splits, mates, clipped, coverage, exonic, spliced, exonic_breakpoints):
    total = sum(expression)
    potential_splits = splits + clipped
    if (total <= threshold or potential_splits > 2 + 0.0001 * total
            or potential_splits > 2 and 2 * potential_splits > mates):
        return False
    support = splits + mates
    if (support >= 10 and 4 * support >= max(coverage) and min(coverage) > support
            and any(spliced) and all(splice or not exon for splice, exon in zip(spliced, exonic, strict=True))):
        return False
    potential = sum(0.5 if not exon else int(not splice) for exon, splice in zip(exonic, spliced, strict=True))
    return (potential > 1 or potential > 0 and max(expression) > threshold
            or max(expression) > 2 * threshold or min(expression) > threshold
            or exonic_breakpoints > 8 or support <= 1)
