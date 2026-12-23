"""Collect CDR3 flanks from a resolved direct lane without touching its role or RNG."""


def capture(role, targets, lane, *, paired_direct, fr3=None):
    """Take the same target as the direct assembly row. For a singleton pass (read,)."""
    if not role.direct:
        return None
    source, _, junction, quality, _, genes, _ = role.direct
    if len(targets) == 2:
        d = paired_direct.inspect_lane(source, targets, lane, minimum=0, fr3=fr3)
        if d.row != role.direct:
            raise ValueError("Direct paired projection disagrees with resolved row")
        side = d.target
        point = d.points[side]
        _, j = paired_direct.leading_hits(lane)
    elif len(targets) == 1:
        side = 0
        v, j = lane[0][0], lane[1][0]
        point = paired_direct.target_points(v, j, side, sequence=targets[0].sequence)
    else:
        raise ValueError("Expected one or two targets")
    target = targets[side]
    end = point.end
    if (
        not point.complete
        or target.sequence[point.begin : end] != junction
        or bytes(target.quality[point.begin : end]) != quality
        or dict(genes)["J"] != j[0].name
    ):
        raise ValueError("Inconsistent direct feature")
    hit = j[1 + side]
    return (j[0].name, target.sequence[end:], hit.r1, hit.q1 - end)
