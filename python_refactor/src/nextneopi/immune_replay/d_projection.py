"""Reference-ordered D search for the RNA partial-assembly N coverage test.

Within one RepSeq library, VDJCAligner sorts genes by variant name. DT then
retains that order for equal scores. N.b scans the D reference in the outer
loop and traces diagonal, reference deletion, then query insertion.
"""

from collections import defaultdict
from contextlib import contextmanager
from functools import lru_cache


def winner(sequence, genes, align, rule):
    """Return the first highest scoring hit from a name-sorted chain panel."""
    best = None
    for gene in genes:
        hit = align(sequence, gene, scoring=rule.scoring, reference_first=True)
        if (
            hit is not None
            and hit.score >= rule.minimum_score
            and (best is None or hit.score > best.score)
        ):
            best = hit
    return best


def build(segments, rule, align, *, cache_size=50000):
    """Bind one immutable panel. Only coordinates are cached for assembly."""
    match, mismatch, gap, extension = rule.scoring
    if match <= 0 or mismatch > 0 or gap >= 0 or extension is not None:
        raise ValueError("Expected linear RNA D scoring")
    grouped = defaultdict(list)
    for gene in segments:
        if gene.kind == "D":
            grouped[gene.chain].append(gene)
    panel = {
        chain: tuple(sorted(genes, key=lambda gene: gene.name))
        for chain, genes in grouped.items()
    }

    @lru_cache(maxsize=cache_size)
    def locate(chain, seq):
        if chain not in panel or len(seq) * match < rule.minimum_score:
            return 0, 0
        hit = winner(seq, panel[chain], align, rule)
        return (hit.start, hit.stop) if hit is not None else (0, 0)

    return locate


def d_locator(jar, preset):
    from nextneopi import immune_clonotypes as m

    p = m.load_clonotype_preset(preset)
    return build(
        (g for _, g in m._reference_segments(jar, p)), p.read_hits[1], m._align
    )


@contextmanager
def applied(c):
    """Wrap one isolated score or replay invocation and restore its factory."""
    previous = c.d_locator
    c.d_locator = d_locator
    try:
        yield
    finally:
        c.d_locator = previous
