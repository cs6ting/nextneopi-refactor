"""Partner burden used by the Arriba 2.4 E-value estimator."""

from collections import defaultdict


_REMOVED_TRANSCRIPTS = {
    ("ENST00000507166", "chr4", "+"),
    ("ENST00000467125", "chr6", "-"),
    ("ENST00000404796", "chr9", "+"),
    ("ENST00000577563", "chr9", "+"),
    ("ENST00000580900", "chr9", "+"),
    ("ENSMUST00000124096", "chr7", "-"),
}
# libstdc++ in the Arriba 2.4 NeoFuse image grows on reaching its
# threshold. Modern toolchains instead grow after exceeding it.
_BUCKET_COUNTS = (3, 7, 17, 37, 79, 167, 337, 709, 1493, 3209, 6427, 12983, 26267,
                  53201, 107897, 218971, 444487, 902483, 1832561, 3721303, 7556579,
                  15345007, 31160981, 63278561)
_MAX_GENE_SPAN = 3_000_000


def _reference_order(by_gene):
    """Rank annotated genes and contigs in their reference annotation order."""
    if hasattr(by_gene, "gene_order") and hasattr(by_gene, "contig_order"):
        # The native reader has already discarded malformed transcripts.
        # Preserve assembly order and every dummy region's original ID.
        return dict(by_gene.gene_order), dict(by_gene.contig_order)
    gene_ids, contigs = {}, {}
    for gene, transcripts in by_gene.items():
        if not transcripts:
            continue
        for tx in transcripts:
            contigs.setdefault(tx.chrom, len(contigs))
        lo = min(tx.bounds[0] for tx in transcripts)
        hi = max(tx.bounds[1] for tx in transcripts)
        if hi - lo - 1 > _MAX_GENE_SPAN:
            continue
        if all((tx.name.partition(".")[0], tx.chrom, tx.strand) in _REMOVED_TRANSCRIPTS
               or tx.bounds[1] - tx.bounds[0] - 1 > _MAX_GENE_SPAN for tx in transcripts):
            continue
        gene_ids[gene] = len(gene_ids)
    return gene_ids, contigs


def _bucket_order(entries):
    """Iterate integer keys using the frozen Linux build's hash bucket order."""
    buckets = {}
    sizes = iter(_BUCKET_COUNTS)
    size = 0
    for index, entry in enumerate(entries):
        if index + 1 >= size:
            size = next(sizes)
            rebuilt = {}
            for bucket in reversed(buckets.values()):
                for item in reversed(bucket):
                    rebuilt.setdefault(item[1] % size, []).append(item)
            buckets = rebuilt
        buckets.setdefault(entry[1] % size, []).append(entry)
    for bucket in reversed(buckets.values()):
        for key, _ in reversed(bucket):
            yield key


def _active_key_order(names, by_gene):
    """Order candidates by first input template, then the release's integer-key map."""
    gene_ids, contigs = _reference_order(by_gene)
    endpoints = {point.chrom for key in names for point in key[:2]}
    for chrom in sorted(endpoints - contigs.keys()):
        contigs[chrom] = len(contigs)
    unranked = {gene: point for key in names for point, gene in zip(key[:2], key[2:], strict=True)
                if gene not in gene_ids}
    for gene, point in sorted(unranked.items(), key=lambda item: (contigs[item[1].chrom], item[1].position, item[0])):
        gene_ids[gene] = len(gene_ids)

    def fields(key):
        first, second, gene_a, gene_b = key
        front = contigs[first.chrom], first.position, first.direction == "upstream"
        back = contigs[second.chrom], second.position, second.direction == "upstream"
        if front[:2] > back[:2]:
            gene_a, gene_b, front, back = gene_b, gene_a, back, front
        return gene_ids[gene_a], gene_ids[gene_b], front[0], back[0], front[1], back[1], front[2], back[2]

    projected = {key: fields(key) for key in names}
    # Arriba hashes by the numeric GTF ID, but inserts combinations of
    # overlapping annotations in the reference reader's gene_set_t order.
    # Those distinct orders only compete within the same physical hit.
    ranks = getattr(by_gene, "gene_set_order", {})

    def insertion_key(key):
        record = projected[key]
        a, b = record[:2]
        return names[key], ranks.get(a, a), ranks.get(b, b), record

    ordered = sorted(names, key=insertion_key)

    def hashed():
        for key in ordered:
            result = 0
            for value in reversed(projected[key]):
                result = (result << 4) ^ value
            yield key, result
    return _bucket_order(hashed()), projected


def relative_partner_graph(candidate_names, active_keys, by_gene):
    """Count each active seed's first partner per gene and position pair."""
    # A coordinate alias needs the original visitation order. With distinct
    # claim keys, graph insertion order has no effect on partner counts.
    claims = set()
    aliased = False
    for key in active_keys:
        first, second, gene_a, gene_b = key
        if gene_a == gene_b:
            continue
        a, b = sorted((first.position, second.position))
        arm_a, arm_b = (gene_a, a, b), (gene_b, a, b)
        if arm_a in claims or arm_b in claims:
            aliased = True
            break
        claims.update((arm_a, arm_b))
    if aliased:
        visits, projected = _active_key_order(candidate_names, by_gene)
    else:
        visits, projected = active_keys, {}
    partners = defaultdict(set)
    claimed = set()
    for key in visits:
        if key not in active_keys:
            continue
        first, second, gene_a, gene_b = key
        if gene_a == gene_b:
            continue
        if aliased:
            fields = projected[key]
            coords = fields[4:6]
        else:
            coords = first.position, second.position
        for own, partner in ((gene_a, gene_b), (gene_b, gene_a)):
            identity = own, *coords
            if identity not in claimed:
                partners[own].add(partner)
                claimed.add(identity)
    return partners

