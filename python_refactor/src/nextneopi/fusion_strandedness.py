"""Library orientation from informative paired chimeric alignments."""
from ctypes import c_float
from itertools import islice


def detect_strandedness(observations):
    sample = list(islice((observations[k] for k in sorted(observations)), 100))
    if len(sample) != 100:
        return "no"
    matches = sum(sample)
    threshold = c_float(0.95).value
    if matches < c_float((1 - threshold) * len(sample)).value:
        return "reverse"
    if matches > c_float(threshold * len(sample)).value:
        return "yes"
    return "no"


def observe(sample, key, split, supplement, mate, first, genes, strand, spliced):
    if (mate is None or split.chrom != supplement.chrom or split.reverse != supplement.reverse
            or abs(split.start - supplement.start) >= 400000):
        return
    region = genes(split.chrom, split.start, split.end - 1)
    if len(region) != 1:
        return
    gene, = region
    reverse = strand(gene, split.chrom)
    if reverse is not None and spliced(split.edge(first=True), gene):
        sample[key] = (split.reverse if first else mate.reverse) == reverse


def assign_strands(mode, splits, mates):
    if mode == "no":
        return
    if mode not in {"yes", "reverse"}:
        raise ValueError("Expected yes, reverse or no for library strandedness")
    invert = mode == "reverse"
    for evidence, key, forward_vote in splits:
        if key in (evidence.strand_votes or ()):
            evidence.strand_votes[key] = forward_vote != invert
    for key, row in mates.items():
        if row is not None:
            end, reverse, _, exonic = row
            # The second mate votes opposite its own alignment, even when
            # the pair happens to align in the same direction.
            mates[key] = end, reverse, reverse ^ invert ^ (not key[1]), exonic
