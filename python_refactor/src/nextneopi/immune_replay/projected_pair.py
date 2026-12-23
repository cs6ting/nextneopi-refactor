"""Two paired-target adapters, independent of the input or validation ledger.

Use one reference library per ranker, as in paired_order.pair_order. An expanded
Segment retains its original variant name. Two aliases of that variant must
describe the same feature, and can differ in which chain was indexed.
"""

from dataclasses import replace


def projected_consensus(targets, offset, consensus):
    """Put the leftmost target first for *alignment-based* overlap only.

    The existing read consensus receives a nonnegative displacement. At zero,
    preserve argument order. Neither sequence nor quality is reversed here.
    """
    first, second = targets
    if offset < 0:
        return consensus(second, first, -offset)
    return consensus(first, second, offset)


def _feature(gene):
    return gene.kind, gene.sequence, gene.anchor, gene.points


def _unify(left, right):
    """One gene ID per target, one shared representative across targets."""
    variants = {}
    sides = []
    for pair in (left, right):
        side = {}
        for gene, hit in pair.items():
            key = gene.kind, gene.name
            current = variants.get(key)
            if current is None:
                variants[key] = gene
            elif current is not gene:
                if _feature(current) != _feature(gene):
                    raise ValueError("One gene ID has inconsistent reference features")
                scope = current.chains | gene.chains
                if scope != current.chains:
                    variants[key] = replace(current, declared_chains=frozenset(scope))
            if key in side:
                if side[key] != hit:
                    raise ValueError("Two aliases have different hits on one target")
            else:
                side[key] = hit
        sides.append(side)
    return tuple({variants[key]: hit for key, hit in side.items()} for side in sides)


def gene_order(rank):
    """Wrap the existing pair ranker before its map traversal and count cap."""

    def ranked_pairs(left, right, cutoff):
        if not left and not right:
            return []
        left, right = _unify(left, right)
        return rank(left, right, cutoff)

    return ranked_pairs


def lane_chains(lane):
    """Return all declared paired loci for C/D support, keeping single input intact."""

    def scope(rows):
        out = set()
        for hit in rows:
            gene = hit[0]
            if len(hit) == 2:  # unmerged mapper tuples used by single-target C
                out.add(gene.chain)
            else:
                out.update(gene.chains)
        return out

    variable, joining = map(scope, lane[:2])
    return sorted((variable & joining) or variable or joining)
