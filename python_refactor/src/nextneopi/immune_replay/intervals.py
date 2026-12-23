"""Bridge a general seed placement to the auxiliary-target projection engine.

The clipped interval stays in donor coordinates at the first merge. Later
target mergers move the marker along with the central target.
"""

from struct import pack, unpack


def starts(v_size, j_size, v_end, j_start, shift, *, word=12, offset=-7):
    """All query seed positions giving a particular displacement, in visit order."""
    if v_end is None or v_end + offset < 0:
        return range(0)
    first = max(0, v_end + offset - shift)
    limit = min(
        v_size - word - shift,
        j_size - word,
        (j_size if j_start is None else j_start) - offset,
    )
    return range(first, limit)


def project_placement(
    plan,
    contexts,
    *,
    flanks,
    assembly,
    minimum=0.85,
    cap=45,
    fallback=None,
    choose=None,
):
    """Accept a competition.Placement, including a contained or negative shift.

    Context keys must be the same source tokens as those in the competition.
    No numeric CDR3 anchor is required for this initial exact overlap.
    """
    if plan.donor.source == plan.query.source:
        raise ValueError("Cannot consume one source twice")

    def get(fragment, kind):
        context = contexts.get(fragment.source)
        if (
            context is None
            or context.source != fragment.source
            or kind not in context.positions
        ):
            raise flanks.Unresolved("No corresponding context")
        index = context.positions[kind]
        hit = context.targets[index]
        if hit.seq != fragment.bases:
            raise flanks.Unresolved("Competition and context targets differ")
        bundle = assembly.Bundle((fragment.source,), "", context.targets)
        return bundle, index, hit

    left, li, a = get(plan.donor, "V")
    right, ri, b = get(plan.query, "J")
    d = plan.shift
    lo, hi = max(0, d), min(len(a.seq), len(b.seq) + d)
    if (
        (lo, hi) != (plan.start, plan.stop)
        or hi <= lo
        or a.seq[lo:hi] != b.seq[lo - d : hi - d]
    ):
        raise ValueError("The accepted interval is not an exact target overlap")
    center = flanks._merge(a, b, d, "central", 1.0, cap, (lo, hi)).target
    history = {}

    def match(first, second):
        placement = flanks.placement(first, second, choose=choose)
        if placement is None:
            delta = fallback(first, second) if fallback else None
            if delta is None:
                return None
            family, limit = "sequence", 0.0
        else:
            family, delta = placement
            limit = minimum
        hit = flanks._merge(first, second, delta, family, limit, cap)
        if hit is not None:
            history[id(hit.target)] = (
                history.get(id(first), ())
                + history.get(id(second), ())
                + (("center" if second.overlap else "pair", family, hit.score),)
            )
        return hit

    result = assembly.project_targets(left, li, right, ri, center, match)
    events = tuple(event for t in result.targets for event in history.get(id(t), ()))
    return flanks.Projection(result.targets, events)


def _single(value):
    return unpack("f", pack("f", value))[0]


def supported(marker, v_end, j_begin, d=None, *, minimum=7, share=0.65):
    """Check N coverage on the marked target after subtracting its mapped D span."""
    if marker is None or v_end is None or j_begin is None:
        return False
    lo, hi = marker
    spans = [(v_end, j_begin)]
    if d is not None and d[0] < d[1]:
        spans = [(v_end, min(d[0], j_begin)), (max(d[1], v_end), j_begin)]
    size = sum(max(0, stop - start) for start, stop in spans)
    inside = sum(max(0, min(hi, stop) - max(lo, start)) for start, stop in spans)
    need = min(size, minimum)
    if inside < need or (size and _single(inside / size) < _single(share)):
        return False
    return bool(need or lo <= v_end - 1 < hi and lo <= j_begin < hi)
