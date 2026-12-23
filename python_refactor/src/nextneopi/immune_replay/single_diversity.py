"""Score D in an oriented, already merged RNA target, before total-score filtering.

The caller supplies the full C-hit map for this orientation. The raw V and J
lists specify the D search interval. At this point their score-filtered arrays
have not been populated, so only the C array restricts eligible D genes.
"""

from collections import defaultdict
from functools import lru_cache
from types import SimpleNamespace


def single_scorer(panel, *, cache_size=8192):
    """Build one scorer per reference panel. No case state is required."""
    d_chains = set()
    by_constant = defaultdict(set)
    for (chain, kind), genes in panel.by_chain.items():
        if kind == "D" and genes:
            d_chains.add(chain)
        elif kind == "C":
            for gene in genes:
                by_constant[gene.name].update(getattr(gene, "chains", ()) or (chain,))
    by_constant = dict(by_constant)
    all_d = tuple(sorted(d_chains))

    @lru_cache(maxsize=cache_size)
    def best(interval, chains):
        # The existing D kernel operates only on sequence[left.stop:right.start]
        # when rna=False. Both endpoints below are relative to the sliced interval.
        left = SimpleNamespace(stop=0)
        right = SimpleNamespace(start=len(interval))
        top = 0
        for chain in chains:
            hit = panel._optional_calls(interval, chain, left, right, False).get("D")
            if hit is not None:
                top = max(top, hit.score)
        return top

    def evaluate(lane, target, constants):
        variable, joining = lane[:2]
        if not variable or not joining or not all_d:
            return 0
        start = variable[0][1].q1
        stop = joining[0][1].q0
        if start >= stop:
            return 0
        # cs is either the single-target map or [map, {}] from scan.bind().
        if isinstance(constants, (tuple, list)):
            left, right = constants
            if right:
                raise ValueError("Expected one oriented target, found C hits on both")
            constants = left
        if constants:
            scope = set()
            for gene in constants:
                name = getattr(gene, "name", gene)
                if name not in by_constant:
                    raise ValueError("Constant hit missing from loaded panel")
                scope.update(by_constant[name])
            chains = tuple(sorted(d_chains.intersection(scope)))
            if not chains:
                return 0
        else:
            chains = all_d
        return best(target.sequence[start:stop], chains)

    return evaluate


def single_diversity(lane, target, constants, panel):
    """One-shot diagnostic interface. Reuse single_scorer(panel) in a full replay."""
    return single_scorer(panel, cache_size=0)(lane, target, constants)
