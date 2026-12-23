"""Direct CDR3 records on a selected, unmerged pair in the RNA replay.

The caller owns orientation competition, mate projection, conflict resolution
and optional scores. The V and J lists describe the surviving paired hits
(segment, first alignment, second alignment, summed score). Both input reads
must already be oriented. All coordinates are zero-based boundaries.
"""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class Points:
    begin: int | None
    end: int | None
    v_end: int | None
    j_start: int | None
    eligible: bool

    @property
    def complete(self):
        return self.begin is not None and self.end is not None and self.begin < self.end


@dataclass(frozen=True, slots=True)
class Decision:
    row: tuple | None
    target: int | None
    reason: str
    score: int | float
    points: tuple[Points, ...] = ()
    feature_target: int | None = None


def boundary(hit, position):
    """Project a reference boundary, including a deletion's query boundary.

    Insertions at the requested reference coordinate precede that boundary.
    An uncovered coordinate is distinct from a covered, deleted position.
    """
    if hit is None or position is None or not hit.r0 <= position <= hit.r1:
        return None
    if position == hit.r1:
        return hit.q1
    if "I" not in hit.path and "D" not in hit.path:
        return hit.q0 + position - hit.r0
    r, q = hit.r0, hit.q0
    for step in hit.path:
        if step == "I":
            q += 1
            continue
        if r == position:
            return q
        r += 1
        q += step != "D"
    raise ValueError("Reference extent and alignment path disagree")


def _chains(segment):
    scopes = getattr(segment, "chains", None)
    if scopes:
        return scopes
    return (
        frozenset(("TRA", "TRD"))
        if segment.chain == "TRAD"
        else frozenset((segment.chain,))
    )


def leading_hits(lane):
    """Filter by common chains, then choose one V and one J for both targets.

    Within one library the final annotated hit order is descending total
    support, then ascending gene name. Preserve the original query lists.
    """
    variables, joining, _, _ = lane
    common = (
        set()
        .union(*(_chains(x[0]) for x in variables))
        .intersection(set().union(*(_chains(x[0]) for x in joining)))
    )

    def first(candidates):
        allowed = (
            x for x in candidates if not common or not common.isdisjoint(_chains(x[0]))
        )
        return min(allowed, key=lambda x: (-x[3], x[0].name), default=None)

    return first(variables), first(joining)


def _deleted_edge_point(seg, edge, origin, sequence):
    """Recover a possible deleted anchor from the compact linear-gap V edge.

    The ordinary V-edge summary discards its path. Only recompute the prefix
    through its selected endpoint when the anchor might be inside a gap.
    """
    from nextneopi.immune_seeded_alignment import GAP, scoring

    query = sequence[: edge.end]
    reference = seg.sequence[origin : origin + edge.reference_end]
    rows = [[GAP * i for i in range(len(query) + 1)]]
    for ref in reference:
        prev, row = rows[-1], [0]
        for col, base in enumerate(query, 1):
            row.append(
                max(prev[col - 1] + scoring(ref, base), max(prev[col], row[-1]) + GAP)
            )
        rows.append(row)
    i, j = len(reference), len(query)
    if rows[i][j] != edge.score:
        return None
    while i and j:
        score = rows[i][j]
        if score == rows[i - 1][j - 1] + scoring(reference[i - 1], query[j - 1]):
            i -= 1
            j -= 1
        elif score == rows[i - 1][j] + GAP:
            i -= 1
        else:
            j -= 1
            continue
        if origin + i == seg.anchor:
            return j
    return None


def target_points(v, j, side, *, fr3=None, sequence=None):
    """Return the four positions and the paired admission flag for one mate.

    Both full kernel alignments and the compact second-mate VEdge are accepted.
    """
    if side not in (0, 1):
        raise ValueError("Expected a paired target index")
    begin = end = v_end = j_start = None
    eligible = False
    x = v[side + 1] if v else None
    y = j[side + 1] if j else None
    if x is not None:
        segment = v[0]
        anchor = segment.anchor
        if hasattr(x, "reference_end") and not hasattr(x, "path"):
            origin = fr3.get(segment) if fr3 is not None else None
            if origin is None:
                origin = dict(getattr(segment, "points", ())).get("FR3Begin")
            begin, v_end = x.anchor, x.end
            if anchor is not None and origin is not None and origin >= 0:
                stop = origin + x.reference_end
                eligible = stop >= anchor + 3
                if stop == anchor:
                    begin = x.end
                elif begin is None and origin <= anchor < stop and sequence is not None:
                    begin = _deleted_edge_point(segment, x, origin, sequence)
        else:
            begin = boundary(x, anchor)
            v_end = x.q1
            eligible = anchor is not None and x.r1 >= anchor + 3
    if y is not None:
        anchor = j[0].anchor
        if anchor is not None:
            end = boundary(y, anchor + 3)
            eligible |= y.r0 <= anchor
        j_start = boundary(y, y.r0)
    return Points(begin, end, v_end, j_start, eligible)


def inspect_lane(i, targets, lane, *, c_score=0, d_score=0, minimum=200, fr3=None):
    """Inspect one winning, unmerged lane and construct at most one direct row.

    The paired codon gate applies to the molecule. The CDR3 itself must lie
    entirely in a single target. V and J alignments may overlap. A non-direct
    return does not decide whether to retain a partial alignment.
    """
    if len(targets) != 2:
        raise ValueError("Expected two oriented targets")
    v, j = leading_hits(lane)
    score = sum(x[3] for x in (v, j) if x is not None) + c_score + d_score
    if not v or not j:
        return Decision(None, None, "missing_hit", score)
    if score < minimum:
        return Decision(None, None, "below_minimum", score)
    shared = _chains(v[0]) & _chains(j[0])
    if len(shared) != 1:
        return Decision(None, None, "unresolved_chain", score)
    chain = next(iter(shared))
    points = tuple(
        target_points(v, j, side, fr3=fr3, sequence=read.sequence)
        for side, read in enumerate(targets)
    )
    if not any(p.eligible for p in points):
        return Decision(None, None, "no_cdr3_part", score, points)
    # The feature selector replaces its index for each available target
    # with nonnegative minimum quality. Quality zero remains eligible.
    covered = []
    for side, pt in enumerate(points):
        if not pt.complete:
            continue
        read = targets[side]
        if len(read.sequence) != len(read.quality) or not 0 <= pt.begin < pt.end <= len(
            read.sequence
        ):
            raise ValueError("Invalid target sequence, quality or anchor range")
        if min(read.quality[pt.begin : pt.end]) >= 0:
            covered.append(side)
    if not covered:
        return Decision(None, None, "no_complete_target", score, points)
    chosen = covered[-1]
    region = points[chosen]
    cdr = targets[chosen].sequence[region.begin : region.end]
    # The downstream normalized export takes the first target carrying the
    # selected CDR3. Identical features may have different quality strings.
    side = next(
        k
        for k in covered
        if targets[k].sequence[points[k].begin : points[k].end] == cdr
    )
    pt = points[side]
    row = (
        i,
        chain,
        cdr,
        bytes(targets[side].quality[pt.begin : pt.end]),
        (pt.v_end - pt.begin, pt.j_start - pt.begin),
        (("V", v[0].name), ("J", j[0].name)),
        False,
    )
    return Decision(row, side, "direct", score, points, chosen)


def direct_row(i, targets, lane, *, c_score=0, d_score=0, minimum=200, fr3=None):
    """Return the seven-field direct record, or None for all other cases."""
    return inspect_lane(
        i, targets, lane, c_score=c_score, d_score=d_score, minimum=minimum, fr3=fr3
    ).row
