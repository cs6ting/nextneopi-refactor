"""Order paired and single-target hits at their respective truncation steps.

A fresh Java HashMap receives target 0 and then target 1 by gene ID. The
stable score sort observes the map's bin order. Only retained hits are later
sorted by score and gene name for annotation. The ID hash is a property of the
reference library and must be supplied by the caller. In the single-target
path, the mapper list is truncated directly before the final annotation sort.
"""

from functools import lru_cache
from operator import itemgetter

MASK = (1 << 32) - 1


def string_hash(text):
    """Java String.hashCode over UTF-16 code units, returned as unsigned."""
    value = 0
    if text.isascii():
        for unit in text.encode("ascii"):
            value = (31 * value + unit) & MASK
    else:
        data = text.encode("utf-16-be", errors="surrogatepass")
        for offset in range(0, len(data), 2):
            value = (31 * value + (data[offset] << 8) + data[offset + 1]) & MASK
    return value


def library_hash(name, taxon_id, checksum):
    """Compute a Java library ID hash from a name, taxon ID, and checksum bytes.

    A missing checksum (None) and an empty checksum are different library IDs.
    The checksum belongs to the selected taxon in the library. It is distinct
    from a file integrity checksum.
    """
    if checksum is not None and not isinstance(checksum, (bytes, bytearray)):
        raise TypeError("Provide checksum bytes or None")
    taxon = taxon_id & ((1 << 64) - 1)
    value = 31 * string_hash(name) + ((taxon >> 32) ^ taxon)
    array = 0 if checksum is None else 1
    for byte in checksum or ():
        signed = byte if byte < 128 else byte - 256
        array = (31 * array + signed) & MASK
    result = (31 * value + array) & MASK
    return result if result < (1 << 31) else result - (1 << 32)


@lru_cache(maxsize=4096)
def spread(reference_hash, name):
    full = (31 * reference_hash + string_hash(name)) & MASK
    return full ^ (full >> 16)


def capacity(hashes):
    """HashMap grows on occupancy or on an overfull bin below capacity 64."""
    size = 16
    if len(hashes) <= 8:
        return size
    bins = [0] * size
    for n, value in enumerate(hashes, 1):
        index = value & (size - 1)
        bins[index] += 1
        collision = bins[index] > 8
        if collision and size >= 64:
            raise ValueError("A paired candidate set requires a tree bin")
        if collision or 4 * n > 3 * size:
            size *= 2
            bins = [0] * size
            for old in hashes[:n]:
                bins[old & (size - 1)] += 1
    return size


def pair_order(reference_hash):
    """Create a ranked_pairs(left, right, cutoff) callback for a single library."""

    def ranked_pairs(left, right, cutoff):
        genes = list(dict.fromkeys((*left, *right)))
        if not genes:
            return []
        hashes = [spread(reference_hash, gene.name) for gene in genes]
        mask = capacity(hashes) - 1
        rows = []
        for gene, value in zip(genes, hashes, strict=True):
            a, b = left.get(gene), right.get(gene)
            score = (0 if a is None else a.score) + (0 if b is None else b.score)
            rows.append((gene, a, b, score, value & mask))
        rows.sort(key=lambda x: (-x[3], x[4]))
        floor = cutoff.floor(rows[0][3])
        return [row[:4] for row in rows[: cutoff.limit] if row[3] >= floor]

    return ranked_pairs


def _gene_name(hit):
    return hit[0].name


def single_hits(
    hits, total, minimum, limit, *, score=itemgetter(3), reference=_gene_name
):
    """Cap an ordered mapper list for one gene type on a winning single target.

    Pass the total score including eligible optional evidence. The default
    accessors accept (segment, alignment, None, score) hits. Preserve input
    order through the inclusive cutoff and count limit. Only the surviving
    hits are ranked by score and gene name for annotation.
    """
    if limit < 1:
        raise ValueError("A single-target hit limit must be positive")
    if not hits:
        return []
    floor = minimum - total + score(hits[0])
    keep = []
    for hit in hits:
        if score(hit) < floor:
            break
        keep.append(hit)
        if len(keep) == limit:
            break
    return sorted(keep, key=lambda hit: (-score(hit), reference(hit)))
