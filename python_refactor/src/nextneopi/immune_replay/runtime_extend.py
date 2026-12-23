"""Complete an unobserved TCR junction edge on a previously selected RNA lane."""

from .. import immune_clonotypes as engine
from .paired_direct import _chains, leading_hits, target_points


def _right_tail(targets, side, variable, joining, one_v, fill_quality):
    segment = joining[0]
    stop = segment.anchor + 3
    y = joining[side + 1]
    if y.q1 != len(targets[side].sequence) or not y.r1 < stop <= len(segment.sequence):
        return None
    mate = joining[2] if len(targets) == 2 and side == 0 else None
    if mate is not None and mate.r0 <= stop <= mate.r1:
        # Split J alignments must agree on the gap. Preserve the actually
        # observed bases and qualities across the downstream boundary.
        if (
            not one_v
            or variable[2] is not None
            or mate.q0 != 0
            or mate.r0 < y.r1
            or y.path.strip("=")
            or mate.path.strip("=")
        ):
            return None
        gap = segment.sequence[y.r1 : mate.r0]
        size = stop - mate.r0
        other = targets[1]
        return (
            gap + other.sequence[:size],
            fill_quality * len(gap) + bytes(other.quality[:size]),
        )
    gap = segment.sequence[y.r1 : stop]
    return gap, fill_quality * len(gap)


def _evidence(inspection, side, v, j, start, junction, qualities):
    """Extend the selected target, keeping observed flanks and original hit scores."""
    targets = inspection.targets
    target = targets[side]
    mate = targets[1 - side] if len(targets) == 2 else None
    right = j[side + 1]
    stop = j[0].anchor + 3
    joined = False
    if start is None:
        # The V prefix shifts the entire original target, including J and C.
        width = v[side + 1].r0 - v[0].anchor
        sequence = junction[:width] + target.sequence
        quality = qualities[:width] + bytes(target.quality)
        j_stop = width + right.q1
        offset = 0
    else:
        offset = start
        sequence = target.sequence[:start] + junction
        quality = bytes(target.quality[:start]) + qualities
        j_stop = len(sequence)
        partner = j[2] if mate is not None and side == 0 else None
        if partner is not None and partner.r0 <= stop <= partner.r1:
            # _right_tail already copied the partner up to the CDR3 end.
            # Retain the rest of that target in place of a second copy.
            used = stop - partner.r0
            j_stop += partner.q1 - used
            sequence += mate.sequence[used:]
            quality += bytes(mate.quality[used:])
            joined = True
            mate = None

    hits, spans = [], []
    for kind, rows in zip("VJ", inspection.lane[:2], strict=True):
        for gene, first, second, score in rows:
            hits.append((kind, gene.name, int(score)))
            if kind == "J" and joined:
                spans.append((kind, gene.name, first.r0, second.r1))
                continue
            for i, hit in enumerate((first, second)):
                if hit is None:
                    continue
                lo, hi = hit.r0, hit.r1
                if i == side:
                    if kind == "V" and start is None:
                        lo = v[0].anchor
                    elif kind == "J" and start is not None:
                        hi = stop
                spans.append((kind, gene.name, lo, hi))
    return (
        sequence,
        quality,
        offset,
        mate.sequence if mate is not None else "",
        bytes(mate.quality) if mate is not None else b"",
        tuple(hits) + inspection.constant_scores,
        j_stop,
        tuple(spans),
    )


def extend(
    panel, inspection, source_id, seq1, qual1, seq2, qual2, *, stats=None, evidence=None
):
    """Return one seven-field row when a selected TCR target needs one edge.

    The caller can forward the original pair unchanged. Inspection already
    carries the trimmed, oriented targets and their post-merge qualities, so
    this step does no raw-read alignment or random sampling. The optional
    evidence mapping is updated only after accepting one unambiguous call.
    """
    p = panel.preset
    lane = inspection.lane
    if not p.extend_tcr or not lane or not lane[0] or len(lane[1]) != 1:
        return None
    if inspection.role is not None and inspection.role.direct is not None:
        return None
    targets = inspection.targets
    if len(targets) not in (1, 2):
        return None
    v, j = leading_hits(lane)
    if v is None or j is None:
        return None
    common = _chains(v[0]) & _chains(j[0])
    if len(common) != 1:
        return None
    chain = next(iter(common))
    if (
        not chain.startswith("TR")
        or v[0].anchor is None
        or j[0].anchor is None
        or v[3] < p.minimum_extend_v_score
        or j[3] < p.minimum_extend_j_score
        or v[3] + j[3] < p.minimum_alignment_score
    ):
        return None

    one_v = len(lane[0]) == 1
    names = (("V", v[0].name), ("J", j[0].name))
    fill = bytes([p.extension_quality])
    result = None
    for side, target in enumerate(targets):
        x, y = v[side + 1], j[side + 1]
        if x is None or y is None:
            continue
        points = target_points(v, j, side, sequence=target.sequence)
        if points.complete:
            return None
        if x.q1 > y.q0 + p.vj_overlap_window:
            continue
        start, stop = points.begin, points.end
        if (start is None) == (stop is None):
            continue
        if start is None:
            if not one_v or x.q0 != 0 or not v[0].anchor < x.r0 <= len(v[0].sequence):
                continue
            prefix = v[0].sequence[v[0].anchor : x.r0]
            sequence = prefix + target.sequence[:stop]
            quality = fill * len(prefix) + bytes(target.quality[:stop])
            offset = len(prefix)
        else:
            tail = _right_tail(targets, side, v, j, one_v, fill)
            if tail is None:
                continue
            sequence = target.sequence[start:] + tail[0]
            quality = bytes(target.quality[start:]) + tail[1]
            offset = -start
        region = int(x.q1 + offset), int(y.q0 + offset)
        if not (
            engine._NATIVE_JUNCTION_FLOOR
            <= len(sequence)
            <= engine._NATIVE_JUNCTION_CEILING
            and region[0] > 0
            and 0 < region[1] < len(sequence)
        ):
            continue
        if result is not None:
            return None
        filled = (len(prefix), 0) if start is None else (0, j[0].anchor + 3 - y.r1)
        result = source_id, chain, sequence, quality, region, names, False
        selected = side, start
    if evidence is not None and result:
        side, start = selected
        evidence[source_id] = _evidence(
            inspection, side, v, j, start, result[2], result[3]
        )
    if stats is not None and result:
        stats["extended_v"] += int(filled[0] > 0)
        stats["extended_j"] += int(filled[1] > 0)
        stats["extended_v_bases"] += filled[0]
        stats["extended_j_bases"] += filled[1]
    return result
