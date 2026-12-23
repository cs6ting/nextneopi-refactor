"""Order post-merge targets by reference support and rebind with a shared random stream."""

from collections import defaultdict
from dataclasses import dataclass


@dataclass(frozen=True)
class Evidence:
    kind: str
    gene: str
    score: int
    start: int


def order_targets(items):
    """Each input is (token, sequence, evidence). Empty-support targets fall out."""
    order = "VDJC"
    sums = {k: defaultdict(int) for k in order}
    for token, seq, hits in items:
        for h in hits:
            sums[h.kind][h.gene] += int(h.score)
    winner = {kind: max(table, key=table.get) for kind, table in sums.items() if table}
    selected = []
    for token, seq, hits in items:
        positions = [
            (order.index(h.kind), h.start) for h in hits if winner[h.kind] == h.gene
        ]
        if positions:
            selected.append((min(positions), token, seq))
    selected.sort(key=lambda x: x[0])
    return tuple((token, seq) for _, token, seq in selected)


def ranked(lanes):
    scores = defaultdict(int)
    for lane in lanes:
        for ref, h in lane.items():
            scores[ref] += h.score
    return sorted(scores, key=scores.get, reverse=True)


def query(targets, start_rng, search, scope):
    """Run one V sweep followed by the J sweep from the last V-bearing target.

    targets is the ordered tuple after filtering and merging. The top hit is
    determined by summed score across targets. All lookups share one RNG.
    """
    if not targets:
        raise ValueError("missing targets")
    rng = start_rng(*targets)
    variables = [search("V", seq, rng, 0, None) for seq in targets]
    v = ranked(variables)
    if not v:
        return variables, [], (), ()
    first = max(i for i, lane in enumerate(variables) if lane)
    js = [{} for _ in targets]
    allowed = scope(v)
    for i in range(first, len(targets)):
        parent = variables[i].get(v[0])
        js[i] = search("J", targets[i], rng, parent.q1 if parent else 0, allowed)
    return variables, js, v, ranked(js)
