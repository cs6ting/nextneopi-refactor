"""Map RNA consensus intervals to independently exported target blocks."""

from dataclasses import replace

from .. import immune_seeded_alignment as kernel
from ..immune_contigs import DownstreamContig, UpstreamContig
from . import normalize_hits
from .bounded_path import flank


def _canonical_paths(paths, target, mate, v, j):
    """Normalize retained V/J paths only after the clone guides are chosen.

    Joined alignments keep the original search path for overlap decisions.
    An equivalent gap in a repeated run must use the same reference column
    for the subsequent consensus as a direct observation of that allele.
    """
    changed = None
    for index, item in enumerate(paths):
        kind, name, center, r0, r1, q0, q1, path = item
        if "I" not in path and "D" not in path:
            continue
        gene = v if kind == "V" else j
        read = target if center else mate
        if read is None or gene is None or gene.name != name or gene.kind != kind:
            continue
        hit = kernel.Alignment(r0, r1, q0, q1, path, 0)
        canonical = normalize_hits._shift_path(hit, gene.sequence, read[0])
        if path != canonical:
            if changed is None:
                changed = list(paths)
            changed[index] = (*item[:-1], canonical)
    return paths if changed is None else tuple(changed)


def assigned(fragments, observations, v, j):
    """Replace each direct or joined template once with its read placements."""
    result = fragments.copy()
    for observation, n in observations.items():
        target, mate, paths = observation[:3]
        key = target, mate
        if result[key] < n:
            raise ValueError("Read placements exceed the observed templates")
        result[key] -= n
        if not result[key]:
            del result[key]
        oriented = _canonical_paths(paths, target, mate, v, j)
        entry = target, mate, (oriented, v, j)
        if len(observation) == 4:
            center, others = observation[3]
            extra = tuple(
                (index, (seq, scores), _canonical_paths(ps, None, (seq, scores), v, j))
                for index, seq, scores, ps in others
            )
            entry += ((center, extra),)
        result[entry] += n
    return result


def placement(record, side, centered, length, offset=0):
    """Translate a read alignment into coordinates measured outwards from CDR3."""
    from ..immune_clonotypes import Hit

    paths, v, j = record
    segment = j if side else v
    if segment is None or segment.anchor is None:
        return None
    for kind, name, center, r0, r1, q0, q1, path in paths:
        if center != centered or kind != segment.kind or name != segment.name:
            continue
        edge = segment.anchor + (3 if side else 0)
        if side:
            r, q = r0 - edge, q0 - offset
        else:
            r, q = edge - r1, length - q1
            path = reversed(path)
        coords = []
        for op in path:
            if r >= 0 and q >= 0:
                coords.append((r, q))
            r += op != "I"
            q += op != "D"
        if not coords or q > length:
            return None
        coords.append((r, q))
        return Hit(
            segment, 0, coords[0][1], q, None, coords[0][0], r, positions=tuple(coords)
        )
    return None


def flank_boundaries(record, begin, end):
    """Locate each flank on the guide used for consensus, keeping the clone key.

    The initial junction was read on the highest-scoring V/J pair. Wider
    coverage can promote a different allele for the assembly. Its feature
    boundary is a coordinate on that allele's own alignment, not necessarily
    the original read offset.
    """
    from .paired_direct import boundary

    paths, v, j = record
    for kind, name, center, r0, r1, q0, q1, path in paths:
        if not center:
            continue
        gene = v if kind == "V" else j
        if (
            gene is None
            or gene.name != name
            or gene.kind != kind
            or gene.anchor is None
        ):
            continue
        point = gene.anchor + (3 if kind == "J" else 0)
        if kind == "V" and r1 < point:
            begin = q1
        if kind == "J" and r0 > point:
            end = q0
        if not r0 <= point <= r1:
            continue
        projected = boundary(kernel.Alignment(r0, r1, q0, q1, path, 0), point)
        if projected is not None:
            if kind == "V":
                begin = projected
            else:
                end = projected
    return begin, end


def overlapping_sides(record, target, mate, aligned_only):
    """Find V/J columns potentially covered twice by one unmerged pair."""
    if target is None or mate is None:
        return ()
    paths, v, j = record
    shared = []
    for side, segment in enumerate((v, j)):
        if segment is None:
            continue
        intervals = {}
        for kind, name, center, r0, r1, q0, q1, _ in paths:
            if kind != segment.kind or name != segment.name:
                continue
            if not aligned_only:
                # Only the outward-facing overhang has a coordinate.
                if side:
                    r1 += len((target if center else mate)[0]) - q1
                else:
                    r0 -= q0
            intervals[center] = r0, r1
        if len(intervals) == 2:
            (start, stop), (other, end) = intervals.values()
            if start < end and other < stop:
                shared.append(side)
    return shared


def anchored(bases, segment):
    """Place an outward-facing read flank from a known CDR3 edge."""
    from ..immune_clonotypes import Hit

    guide = segment.sequence
    if not bases or not guide:
        return None
    nr, nq, fr, fq = flank(len(guide), len(bases), kernel.WIDTH)
    part = kernel._align_piece(guide, bases, 0, nr, 0, nq, added=(fr, fq, "right"))
    positions = tuple((r, q) for r, q, _ in kernel._absolute_steps(part))
    return Hit(
        segment,
        part.score,
        part.q0,
        part.q1,
        None,
        part.r0,
        part.r1,
        positions=(*positions, (part.r1, part.q1)),
    )


def trim(contig, length, settings, *, coordinates=None):
    """Keep exactly one protected CDR3, preserving the order of flanking blocks."""
    from .runtime_trimming import segments

    def span(side, origin, start, stop):
        if coordinates is None or start == stop:
            return None
        offsets = coordinates[side][origin]
        if not 0 <= start < stop <= len(offsets):
            raise ValueError("Trim interval outside the emitted RNA flank")
        return offsets[start], offsets[stop - 1] + 1

    left = []
    for block in contig.upstream:
        for start, stop in segments(block.quality, settings):
            offset = block.distance_start + len(block.sequence)
            left.append(
                UpstreamContig(
                    block.sequence[start:stop],
                    block.quality[start:stop],
                    offset - stop,
                    offset - start,
                    span(0, block.distance_start, len(block.sequence) - stop,
                         len(block.sequence) - start),
                )
            )
    right = []
    body = None
    lo = contig.cdr3_start
    hi = lo + length
    for start, stop in segments(contig.quality, settings, body=(lo, hi)):
        bases = contig.sequence[start:stop]
        scores = contig.quality[start:stop]
        if stop <= lo:
            left.append(UpstreamContig(bases, scores, lo - stop, lo - start,
                                       span(0, 0, lo - stop, lo - start)))
        elif start >= hi:
            right.append(DownstreamContig(bases, scores, start - hi, stop - hi,
                                         span(1, 0, start - hi, stop - hi)))
        elif start <= lo and hi <= stop and body is None:
            body = replace(
                contig, sequence=bases, quality=scores, cdr3_start=lo - start,
                reference_span=span(0, 0, 0, lo - start),
                joining_span=span(1, 0, 0, stop - hi),
            )
        else:
            raise ValueError("RNA trimming split or duplicated the protected junction")
    if body is None:
        raise ValueError("RNA trimming removed the protected junction")
    for block in contig.downstream:
        for start, stop in segments(block.quality, settings):
            right.append(
                DownstreamContig(
                    block.sequence[start:stop],
                    block.quality[start:stop],
                    block.distance_start + start,
                    block.distance_start + stop,
                    span(1, block.distance_start, start, stop),
                )
            )
    return replace(body, upstream=tuple(left), downstream=tuple(right))


def downstream_targets(panel, contig, joining):
    """A separated J fragment may have an FR4 end. Never infer a new junction."""
    from .. import immune_clonotypes as engine
    from .runtime_hit_scores import outer_hit

    targets = []
    rule = panel.read_rules["J"]
    best = joining[0] if joining else None
    for block in contig.downstream:
        points = {}
        alignment = None
        if best and block.reference_span is not None:
            alignment = outer_hit(best.segment, block.sequence, block.reference_span)
        if alignment is None and best and best.ref_stop < len(best.segment.sequence):
            segment = best.segment
            expected = segment.anchor + 3 + block.distance_start
            if expected < len(segment.sequence):
                hit = engine._align(block.sequence, segment, scoring=rule.scoring)
                if (
                    hit
                    and hit.ref_start >= best.ref_stop
                    and abs(hit.ref_start - expected)
                    <= panel.preset.contig_parameters.edge_delta
                    and hit.score >= rule.minimum_score
                ):
                    alignment = hit
        if alignment is not None:
            coords = dict(alignment.positions)
            points = {
                name: coords[pos]
                for name, pos in alignment.segment.points
                if name == "FR4End" and pos in coords
            }
            anchor = alignment.segment.anchor
            if anchor is not None and alignment.ref_start <= anchor + 6:
                points["JBeginTrimmed"] = alignment.start
                points["JBeginChange"] = engine._segment_end_change(
                    alignment, "JBegin", left=True
                )
            best = alignment
        targets.append((block, alignment, points))
    return tuple(targets)
