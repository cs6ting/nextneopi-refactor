"""Independent check of the complete-J branch of RNA contig feature export.

For a single contributing source, the original target supplies the J suffix.
The alignment of that suffix is concatenated to the existing clone alignment.
An insertion at the join precedes the projected FR4Begin boundary. Other
branches need their assembled suffix and are deliberately left unchanged.
"""

from collections import Counter
from contextlib import contextmanager


def right_projection(reference, suffix, scores=(5, -11, -21)):
    """Finish J at its right boundary, leaving extra target bases unaligned."""
    n = len(reference)
    if not n:
        return 0, 0, 0
    m = min(len(suffix), 3 * n)
    match, mismatch, gap = scores
    prior = [gap * i for i in range(m + 1)]
    prefix = list(range(m + 1))
    endpoint = list(range(m + 1))
    for i, base in enumerate(reference, 1):
        row = [gap * i]
        leading = [0]
        ends = [0]
        for j in range(1, m + 1):
            diagonal = prior[j - 1] + (match if base == suffix[j - 1] else mismatch)
            delete = prior[j] + gap
            insert = row[j - 1] + (0 if i == n and j > m - 2 * n else gap)
            if diagonal >= delete and diagonal >= insert:
                best = diagonal
                left = prefix[j - 1]
                stop = j
            elif delete >= insert:
                best = delete
                left = prefix[j]
                stop = j
            else:
                best = insert
                left = leading[-1]
                stop = ends[-1] if i == n and j > m - 2 * n else j
            row.append(best)
            leading.append(left)
            ends.append(stop)
        prior, prefix, endpoint = row, leading, ends
    return prefix[-1], endpoint[-1], prior[-1]


def project(source, segments, scores=(5, -11, -21)):
    """Return (prefix to append, diagnostic), for a captured J target suffix."""
    if source is None:
        return "", "uncaptured"
    name, suffix, r1, extent = source
    seg = segments.get(name)
    if seg is None:
        return "", "unknown_segment"
    point = dict(seg.points).get("FR4Begin")
    if point is None or not 0 <= point < len(seg.sequence):
        return "", "unknown_anchor"
    if r1 != len(seg.sequence) or extent <= 0:
        return "", "incomplete"
    if not 0 < extent <= len(suffix):
        raise ValueError("J endpoint outside captured target")
    ref = seg.sequence[point:]
    if any(c not in "ACGT" for c in ref + suffix[: 3 * len(ref)]):
        return "", "wildcard"
    shift, stop, _ = right_projection(ref, suffix, scores)
    if stop != extent:
        return "", "endpoint_changed"
    return suffix[:shift], "shifted" if shift else "unchanged"


def recount(counts, rows, suffixes, segments, scores=(5, -11, -21)):
    """Re-key eligible post-cluster counts. Consume a stream of (source, clone_key)."""
    owner = {}
    stats = Counter()
    for source, key in rows:
        if counts.get(key) != 1:
            continue
        if isinstance(source, tuple):
            source = source[0] if len(source) == 1 else None
        owner[key] = source if key not in owner else None
    result = Counter()
    for (chain, sequence), count in counts.items():
        if count == 1:
            stats["singletons"] += 1
            source = owner.get((chain, sequence))
            if source is None:
                stats["ambiguous_owner"] += 1
            else:
                extension, why = project(suffixes.get(source), segments, scores)
                stats[why] += 1
                sequence += extension
        result[chain, sequence] += count
    stats["coalesced"] = len(counts) - len(result)
    return dict(result), stats


@contextmanager
def applied(c, suffixes, segments):
    """Nest inside the selected cluster policy in an isolated validation worker."""
    original = c.assemble
    stats = Counter()

    def run(items, p):
        items = list(items)
        before, counts = original(items, p)
        if not p.assemble_contigs:
            return before, counts
        policy = p.read_hits[2]
        if policy.scoring[3] is not None or policy.floating_right:
            raise ValueError("This projection requires linear, fixed-right J")
        rows = ((i, (chain, s)) for i, chain, s, *_ in items)
        after, summary = recount(counts, rows, suffixes, segments, policy.scoring[:3])
        stats.update(summary)
        return before, after

    c.assemble = run
    try:
        yield stats
    finally:
        c.assemble = original
