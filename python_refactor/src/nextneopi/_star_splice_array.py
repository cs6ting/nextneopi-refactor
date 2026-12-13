"""Walk exact annotated splice paths with immutable predecessor nodes."""

import numpy as np
from numba import njit


def walk_exact_splices(genome, donors, acceptors, chrom_ends, read, seeds, seed_size, visit_limit=1000):
    terminals, blocks, _ = walk_splice_prefixes(genome, donors, acceptors, chrom_ends, read, seeds, seed_size,
                                                visit_limit=visit_limit)
    return [(ordinal, start, stop) for _, ordinal, start, stop in terminals], blocks


@njit(cache=True, nogil=True)
def walk_splice_prefixes(genome, donors, acceptors, chrom_ends, read, seeds, seed_size, widths=None, visit_limit=1000):
    """Return terminal paths as spans into a flat, backwards block list.

    Each seed stores the chromosome and one or two absolute, half-open blocks.
    A terminal entry stores the read length, seed index and block slice.
    When widths are specified, any seed with a truncated traversal requires
    independent queries to preserve the per-fragment visit limit.
    """
    terminals = [(0, 0, 0, 0) for _ in range(0)]
    blocks = [(0, 0) for _ in range(0)]
    size = len(read)
    overflow = False
    for ordinal in range(len(seeds)):
        chrom, start, end, second_start, second_end = seeds[ordinal]
        boundary = chrom_ends[chrom]
        parents = [(-1, start, end)]
        if second_start >= 0:
            pending = [(seed_size, second_start, second_end, 0)]
        else:
            pending = [(seed_size, start, end, -1)]
        visits = 0
        while pending and visits < visit_limit:
            offset, start, position, preceding = pending.pop()
            visits += 1
            width = min(size - offset, boundary - position)
            matched = 0
            while matched < width:
                query = read[offset + matched]
                base = genome[position + matched]
                if query != base and query != 4 and base != 4:
                    break
                matched += 1
            stop = position + matched
            minimum_width = offset + (max(0, start + 3 - position) if preceding >= 0 else 0)
            maximum_width = offset + matched
            if widths is None:
                if minimum_width <= size <= maximum_width:
                    _add_terminal(terminals, blocks, size, ordinal, start, stop, preceding, parents)
            else:
                first_width = np.searchsorted(widths, minimum_width)
                for i in range(first_width, len(widths)):
                    width = widths[i]
                    if width > maximum_width:
                        break
                    _add_terminal(terminals, blocks, width, ordinal, start, position + width - offset,
                                  preceding, parents)

            first_donor = max(position, start + 3)
            last_donor = min(stop, position + size - offset - 3)
            if last_donor < first_donor:
                continue
            at = np.searchsorted(donors, first_donor)
            while at < len(donors) and donors[at] <= last_donor:
                donor, acceptor = donors[at], acceptors[at]
                if donor < acceptor < boundary:
                    # Siblings can close the same open exon at different
                    # donors. They must own distinct predecessor nodes.
                    node = len(parents)
                    parents.append((preceding, start, donor))
                    pending.append((offset + donor - position, acceptor, acceptor, node))
                at += 1
        if widths is not None and pending:
            overflow = True
            break
    return terminals, blocks, overflow


@njit(cache=True, nogil=True)
def _add_terminal(terminals, blocks, width, ordinal, start, stop, preceding, parents):
    first = len(blocks)
    blocks.append((start, stop))
    node = preceding
    while node >= 0:
        node, begin, end = parents[node]
        blocks.append((begin, end))
    terminals.append((width, ordinal, first, len(blocks)))
