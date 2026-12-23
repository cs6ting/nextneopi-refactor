"""Exact two-edit alignment probabilities for clone clustering."""

# Bases consumed on parent and child for a substitution, deletion or insertion.
_EDITS = ((1, 1), (1, 0), (0, 1))


def clustering_edit_paths(
    parent, child, quality, n_region, *, n_mutations, substitution_rate, indel_rate
):
    """Enumerate edit locations between exact runs, keeping all admissible counts.

    The first edit lies on the matching prefix or its first mismatch. After it,
    the remaining length difference forces the type of the second edit. The
    unchanged tail must fit inside the longest common suffix. Prefix and suffix
    can overlap, so repeat regions still contribute all possible positions.
    """
    lo, hi = n_region
    n, m = len(parent), len(child)
    if not n and not m:
        return {(0, 0): 1.0}
    if len(quality) < max(n, 1):
        # Even an initial insertion needs a flanking Phred score.
        raise IndexError("Missing clustering quality")
    if abs(n - m) > 2 or n_mutations < 0:
        return {}
    prefix = 0
    limit = min(n, m)
    while prefix < limit and parent[prefix] == child[prefix]:
        prefix += 1
    suffix = 0
    while suffix < limit and parent[n - suffix - 1] == child[m - suffix - 1]:
        suffix += 1
    tail = n - suffix
    paths = {(0, 0): 1.0} if n == m == prefix else {}

    order = {(0, 0): (-1, 0, 0)}

    def probability(index, rate):
        # A terminal insertion reuses the last quality, but its mutation
        # coordinate is still n, one past the last base.
        return max(rate, 10 ** (-quality[min(index, n - 1)] / 10))

    def retain(first, second, edits, rate1, rate2):
        novel = int(lo <= first < hi)
        if edits == 2:
            novel += lo <= second < hi
        if novel <= n_mutations:
            score = 1.0 * probability(first, rate1)
            if edits == 2:
                score *= probability(second, rate2)
            key = edits, novel
            paths[key] = max(paths.get(key, 0), score)
            # Preserve the reference DP's first-insertion order independently
            # of the best probability. Backtracking tries diagonal, deletion,
            # insertion. A later gap is visited later, with deletion (-1)
            # before insertion (+1) if they reach the same cell.
            if remaining:
                rank = (2 * second + shift, remaining, first)
            elif shift:
                rank = (2 * first, shift, 0)
            else:
                rank = (-1, 0, 0)
            if key not in order or rank < order[key]:
                order[key] = rank

    for take_p, take_c in _EDITS:
        shift = take_c - take_p
        remaining = m - n - shift
        if abs(remaining) > 1:
            continue
        first_rate = indel_rate if shift else substitution_rate
        # A substitution can only be at the first mismatch. An indel may
        # instead precede it, or occur after the last base of the shorter read.
        last = min(prefix, n - take_p, m - take_c)
        for x in range(0 if shift else prefix, last + 1):
            i, j = x + take_p, x + take_c
            if not remaining:
                if i >= tail:
                    retain(x, 0, 1, first_rate, 0)
                elif parent[i : tail - 1] == child[j : tail - 1 + shift]:
                    # The last mismatch is the only possible substitution.
                    retain(x, tail - 1, 2, first_rate, substitution_rate)
                continue
            deletion = int(remaining < 0)
            k = max(i, tail - deletion)
            if parent[i:k] != child[j : k + shift]:
                continue
            while True:
                retain(x, k, 2, first_rate, indel_rate)
                if k == n - deletion or parent[k] != child[k + shift]:
                    break
                k += 1
    if len(paths) < 2:
        return paths
    return {key: paths[key] for key in sorted(paths, key=order.__getitem__)}
