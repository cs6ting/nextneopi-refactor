"""Select the exceptional two-target J query after ordinary J selection fails."""


def fallback_index(lengths, aligned, *, left_v, right_j, right_c):
    """Use top hit spans; the unused target must have no retained alignment."""
    if len(lengths) != 2:
        return None
    if left_v == lengths[0] and not aligned[1]:
        return 1
    if right_j + right_c == lengths[1] and not aligned[0]:
        return 0
    return None


def spans(context):
    """Read the best per-family span from an existing two-target context."""
    targets = context.targets
    if len(targets) != 2:
        raise ValueError("Expected a paired context")

    def length(kind, side):
        scores = {}
        spans = {}
        for n, t in enumerate(targets):
            for h in t.hits:
                if h.kind != kind:
                    continue
                a = h.alignment
                scores[h.gene] = scores.get(h.gene, 0) + a.score
                if n == side:
                    spans[h.gene] = a.q1 - a.q0
        if not scores:
            return 0
        return spans.get(min(scores, key=lambda g: (-scores[g], g)), 0)

    return length("V", 0), length("J", 1), length("C", 1)
