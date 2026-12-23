"""Annotate retained RNA clones without changing their keys or abundances.

The read scores decide the reported gene list. A primary V or J can extend
outside the junction, whereas each alternative is traced only from its
reference boundary into the CDR3. D competition uses reference-map order
before the hit cap and score/name order afterwards.
"""

from collections import Counter
from dataclasses import replace
from functools import lru_cache
from itertools import pairwise

from .. import immune_clonotypes as engine
from .. import immune_seeded_alignment as kernel
from . import paired_order
from .bounded_path import flank


def vj_scores(clone, kind, rule, *, panel=None):
    """Rank read evidence and keep its scores separate from the traceback."""
    if kind not in ("V", "J"):
        raise ValueError("Expected V or J")
    # Only exact-junction observations enter this score. The V/J panel is
    # nonempty on every such observation, including low-quality rescues.
    selected = getattr(clone, "export_vj_scores", {}).get(kind)
    if selected is not None:
        from .runtime_constant import scores

        if panel is not None and len(selected) > rule.max_hits:
            from .runtime_counts import limit_vj_hits

            selected = limit_vj_hits(selected, rule, panel)
        return scores(selected, clone.count - clone.rescued_neighbor, rule)

    # Older clone objects hold the original, inclusive gene summary.
    sums = Counter()
    count = clone.count
    selected = clone.genes.get(kind, {})
    for (name, score), n in selected.items():
        if n > 0:
            sums[name] += score * n
    if not sums or count <= 0:
        return []
    cutoff = max(rule.minimum_score, max(sums.values()) * rule.relative_score)
    ranked = sorted(sums, key=lambda name: (-sums[name], name))
    return [
        (name, (20 * sums[name] + count) // (2 * count) / 10)
        for name in ranked[: rule.max_hits]
        if sums[name] >= cutoff
    ]


def _edits(reference, query, positions, offset):
    for (r, q), (rr, qq) in pairwise(positions):
        if r == rr:
            yield f"I{r}{query[q - offset]}"
        elif q == qq:
            yield f"D{reference[r]}{r}"
        elif reference[r] != query[q - offset]:
            yield f"S{reference[r]}{r}{query[q - offset]}"


def scoring_end(clone, cdr3, stop):
    """Keep a singleton's projected J suffix outside its observed core.

    Projection can extend the key and quality array after counting. Core
    votes still describe the original observation. A real insertion in
    that observation must continue to use the core scoring model.
    """
    if clone.source_count == 1 and len(clone.core_votes) == 1:
        observed = next(iter(clone.core_votes))
        if observed and cdr3.startswith(observed):
            return stop - (len(cdr3) - len(observed))
    return stop


def _core_path(hit, query, basis, scoring):
    """Keep the selected endpoints and trace affine ties from the CDR3 edge.

    The search establishes an optimal extent. On a repeated run a traceback
    from the far end can place an equally scoring gap next to the anchor.
    Reversing the fixed rectangle makes the anchored end claim the matching
    bases first. Secondary linear alignments retain their original traceback.
    """
    if hit is None:
        return ((0, 0),)
    if scoring[3] is None or not any(e[0] in "ID" for e in hit.edits):
        return hit.positions
    nr, nq = hit.ref_stop, hit.stop
    ref = basis[:nr][::-1]
    seq = query[:nq][::-1]
    size = (nr + 1) * (nq + 1)
    trace, insert, delete = (bytearray(size) for _ in range(3))
    rows = [[0] * (nr + 1) for _ in range(4)]
    engine._alignment_trace(seq, ref, scoring, True, trace, insert, delete, rows, "N")
    rev = engine._hit_from_trace(
        seq,
        replace(hit.segment, sequence=ref),
        hit.score,
        nq,
        nr,
        trace,
        insert,
        delete,
    )
    return tuple((nr - r, nq - q) for r, q in reversed(rev.positions))


def core_hit(cdr3, offset, segment, scoring):
    """Trace a core hit from the V start or back from the J end.

    Retain a zero-length, zero-score alignment when even the best extension
    has no positive score. It occupies its own column in every target.
    """
    if segment.kind not in ("V", "J") or segment.anchor is None:
        raise ValueError("A V or J reference boundary is required")
    reverse = segment.kind == "J"
    edge = segment.anchor + (3 if reverse else 0)
    query = cdr3[::-1] if reverse else cdr3
    basis = segment.sequence[:edge][::-1] if reverse else segment.sequence[edge:]
    part = replace(segment, sequence=basis, anchor=0)
    hit = engine._align(
        query, part, scoring=scoring, anchored=True, reference_first=True
    )
    path = _core_path(hit, query, basis, scoring)
    if reverse:
        end = offset + len(cdr3)
        points = tuple((edge - r, end - q) for r, q in reversed(path))
    else:
        points = tuple((edge + r, offset + q) for r, q in path)
    (r0, q0), (r1, q1) = points[0], points[-1]
    anchor = dict(points).get(segment.anchor)
    return engine.Hit(
        segment,
        hit.score if hit else 0,
        q0,
        q1,
        anchor,
        r0,
        r1,
        tuple(_edits(segment.sequence, cdr3, points, offset)),
        points,
    )


def _move(hit, offset):
    if not offset:
        return hit
    return replace(
        hit,
        start=hit.start + offset,
        stop=hit.stop + offset,
        anchor=None if hit.anchor is None else hit.anchor + offset,
        positions=tuple((r, q + offset) for r, q in hit.positions),
    )


@lru_cache(maxsize=4)
def _d_reference_order(panel):
    from .runtime_search_engine import library_id

    base = library_id(panel.reference, panel.preset.library_name)
    names = dict.fromkeys(g.name for g in panel.segments.values())
    hashes = {name: paired_order.spread(base, name) for name in names}
    mask = paired_order.capacity(list(hashes.values())) - 1
    return {name: value & mask for name, value in hashes.items()}


def diversity_hits(panel, chain, sequence, start, stop, *, order=None):
    """Rescore the V/J gap and truncate tied D genes in reference-map order."""
    rule = panel.preset.contig_d_hits
    genes = panel.by_chain.get((chain, "D"), ())
    if not genes or (stop - start) * rule.scoring[0] < rule.minimum_score:
        return []
    if order is None:
        order = _d_reference_order(panel)
    query = sequence[start:stop]
    matches = []
    for segment in genes:
        hit = engine._align(query, segment, scoring=rule.scoring, reference_first=True)
        if hit is not None and hit.score >= rule.minimum_score:
            matches.append(hit)
    if not matches:
        return []
    matches.sort(key=lambda hit: (-hit.score, order[hit.segment.name]))
    floor = matches[0].score * rule.relative_score
    keep = [h for h in matches[: rule.max_hits] if h.score >= floor]
    keep.sort(key=lambda h: (-h.score, h.segment.name))
    return [_move(hit, start) for hit in keep]


def _slice_hit(hit, sequence, start, stop):
    """Slice a traced hit without changing its pre-projection score."""
    if (start, stop) == (hit.start, hit.stop):
        return hit
    points = tuple((r, q) for r, q in hit.positions if start <= q <= stop)
    edits = tuple(_edits(hit.segment.sequence, sequence, points, 0))
    # The gapped path emits substitutions through the last mapped reference
    # coordinate. The ungapped path uses a half-open slice. Neither extends
    # the clipped interval or changes the original score.
    if stop < hit.stop and any(e[0] in "ID" for e in hit.edits):
        r, q = points[-1]
        following = hit.positions[hit.positions.index((r, q)) + 1]
        if following == (r + 1, q + 1) and hit.segment.sequence[r] != sequence[q]:
            edits += (f"S{hit.segment.sequence[r]}{r}{sequence[q]}",)
    return replace(
        hit,
        start=start,
        stop=stop,
        ref_start=points[0][0],
        ref_stop=points[-1][0],
        positions=points,
        edits=edits,
    )


def split_overlaps(matches, sequence, left, right):
    """Return V stop, J start and the D hits after resolving shared bases.

    A D guide must have two distinct bases between the untrimmed V and J.
    Split each overlap about its midpoint. The odd base goes to V or J
    in a D junction, and to V at a direct V/J join. Only the leading D
    slot is replaced, preserving each unprojected secondary slot.
    """
    retained = list(matches[1:])
    for hit in matches:
        if min(hit.stop, right) - max(hit.start, left) <= 1:
            continue
        vlo = max(0, left - hit.start)
        jlo = max(0, hit.stop - right)
        start = hit.start + (vlo + 1) // 2
        stop = hit.stop - (jlo + 1) // 2
        retained.insert(0, _slice_hit(hit, sequence, start, stop))
        retained.sort(key=lambda h: (-h.score, h.segment.name))
        return left - vlo // 2, right + jlo // 2, retained
    if left > right:
        left = right = left - (left - right) // 2
    return left, right, retained


def _resolve_diversity(panel, chain, sequence, cdr3, lo, guides, aligned):
    """Search between linear CDR3 hits before projecting contig boundaries."""
    if not panel.by_chain.get((chain, "D")):
        return []
    v, j = (guides[kind] for kind in ("V", "J"))
    if v is None or j is None or v.anchor is None or j.anchor is None:
        return aligned["D"]
    left = core_hit(cdr3, lo, v, panel.read_rules["V"].scoring)
    right = core_hit(cdr3, lo, j, panel.read_rules["J"].scoring)
    return diversity_hits(panel, chain, sequence, left.stop, right.start)


def _global_piece(ref, sequence, r0, r1, q0, q1, *, free_query=None):
    """Use the fast band only when even a perfect outside path loses.

    A path leaving the seed band has at least one more pair of opposite
    gaps than its half-width, in addition to the length difference. Bound
    its score by allowing a match at every other column. A tie still needs
    a full traceback, with diagonal, deletion, then insertion priority.
    """
    nr, nq = r1 - r0, q1 - q0
    free = (0, nq, free_query) if free_query else ()
    fast = kernel._align_piece(ref, sequence, r0, r1, q0, q1, added=free)
    pairs = kernel.WIDTH + 1
    # A free query edge permits all insertion offsets. An outside path
    # still requires at least this many paid reference deletions.
    paid = max(0, nr - nq) + pairs if free_query else abs(nr - nq) + 2 * pairs
    upper = (min(nr, nq) - pairs) * kernel.scoring("A", "A") + paid * kernel.GAP
    if fast.score > upper:
        return fast

    gap = kernel.GAP
    prev = [0] * (nq + 1) if free_query == "left" else [q * gap for q in range(nq + 1)]
    trace = [bytearray([2]) * (nq + 1)]
    for i in range(1, nr + 1):
        row = bytearray(nq + 1)
        row[0] = 1
        score = [i * gap]
        base = ref[r0 + i - 1]
        insertion_cost = 0 if free_query == "right" and i == nr else gap
        for j in range(1, nq + 1):
            diagonal = prev[j - 1] + kernel.scoring(base, sequence[q0 + j - 1])
            deletion, insertion = prev[j] + gap, score[-1] + insertion_cost
            best = max(diagonal, deletion, insertion)
            row[j] = 0 if best == diagonal else 1 if best == deletion else 2
            score.append(best)
        prev = score
        trace.append(row)
    path = []
    i, j = nr, nq
    while i or j:
        op = trace[i][j]
        if op == 2 and free_query == "right" and i == nr:
            q1 -= 1
        elif op == 2 and free_query == "left" and not i:
            q0 += 1
        elif op:
            path.append("D" if op == 1 else "I")
        else:
            path.append("=" if ref[r0 + i - 1] == sequence[q0 + j - 1] else "X")
        i -= op != 2
        j -= op != 1
    return kernel.Alignment(r0, r1, q0, q1, "".join(reversed(path)), prev[-1])


def _placed_flank(segment, sequence, q0, q1, span):
    """Trace the retained consensus columns in their true reference interval."""
    if span is None or segment.anchor is None or q1 <= q0:
        return None
    first, end = span
    if segment.kind == "V":
        r0, r1 = segment.anchor - end, segment.anchor - first
    else:
        r0, r1 = segment.anchor + 3 + first, segment.anchor + 3 + end
    # A column past the germline boundary is an overhang. Its query
    # length can differ from the number of excess reference columns.
    free = "left" if r0 < 0 else "right" if r1 > len(segment.sequence) else None
    r0, r1 = max(0, r0), min(len(segment.sequence), r1)
    if r0 >= r1 or q0 >= q1:
        return None
    return _global_piece(segment.sequence, sequence, r0, r1, q0, q1, free_query=free)


def _positions(part):
    r, q = part.r0, part.q0
    yield r, q
    for step in part.path:
        r += step != "I"
        q += step != "D"
        yield r, q


def outer_hit(segment, sequence, span):
    """A separated target is anchored by its pileup, including weak flanks."""
    part = _placed_flank(segment, sequence, 0, len(sequence), span)
    if part is None:
        return None
    positions = tuple(_positions(part))
    return engine.Hit(
        segment,
        part.score,
        part.q0,
        part.q1,
        None,
        part.r0,
        part.r1,
        tuple(_edits(segment.sequence, sequence, positions, 0)),
        positions,
    )


def extend_primary(core, sequence, *, leftward=None, span=None):
    """Extend the V start or J end, or an explicitly chosen detached edge."""
    segment = core.segment
    v = segment.kind == "V" if leftward is None else leftward
    anchor, edge = core.positions[0 if v else -1]
    ref = segment.sequence
    left = anchor if v else len(ref) - anchor
    right = edge if v else len(sequence) - edge
    if not left or not right:
        return core
    extended = _placed_flank(
        segment, sequence, 0 if v else edge, edge if v else len(sequence), span
    )
    if extended is None:
        nr, nq, fr, fq = flank(left, right, kernel.WIDTH)
        if v:
            start = anchor - nr, anchor, edge - nq, edge
            side = "left"
        else:
            start = anchor, anchor + nr, edge, edge + nq
            side = "right"
        extended = kernel._align_piece(ref, sequence, *start, added=(fr, fq, side))
    path = tuple(_positions(extended))
    points = path[:-1] + core.positions if v else core.positions + path[1:]
    (r0, q0), (r1, q1) = points[0], points[-1]
    return replace(
        core,
        score=core.score + extended.score,
        start=q0,
        stop=q1,
        ref_start=r0,
        ref_stop=r1,
        positions=points,
        edits=tuple(_edits(ref, sequence, points, 0)),
    )


def _promote(scores, coverage, kind):
    """Use the widest union of reference positions as the contig guide."""
    if len(scores) < 2:
        return scores
    winner, _ = max(
        scores, key=lambda item: coverage.get((kind, item[0]), 0).bit_count()
    )
    if winner != scores[0][0]:
        return [(winner, scores[0][1] + 1), *(s for s in scores if s[0] != winner)]
    return scores


def _project(panel, chain, cdr3, sequence, lo, kind, scores, span=None):
    segments = [panel.segments.get((chain, kind, name)) for name, _ in scores]
    if not segments or any(g is None or g.anchor is None for g in segments):
        return None
    affine = panel.preset.contig_hits["VDJC".index(kind)].scoring
    linear = panel.read_rules[kind].scoring
    first = extend_primary(core_hit(cdr3, lo, segments[0], affine), sequence, span=span)
    return [first, *(core_hit(cdr3, lo, gene, linear) for gene in segments[1:])]


def upstream_targets(panel, contig, v_hits, upstream, *, changed):
    """Align only the leading V to upstream blocks and pad other targets."""
    if changed:
        upstream = engine._upstream_v_targets(panel, contig, v_hits[:1])
    if not v_hits:
        return ()
    existing = {block: (projected[0], points) for block, projected, points in upstream}
    out = []
    best = v_hits[0]
    rule = panel.read_rules["V"]
    for block in reversed(contig.upstream):
        hit, points = existing.get(block, (None, {}))
        placed = outer_hit(
            best.segment, block.sequence, getattr(block, "reference_span", None)
        )
        if placed is not None:
            hit = placed
        if hit is None:
            # An outer target can have an unaligned overhang. Its sequence
            # remains observable even without a reportable V alignment.
            candidate = engine._align(
                block.sequence, best.segment, scoring=rule.scoring
            )
            if (
                candidate
                and candidate.ref_stop <= best.ref_start
                and candidate.score >= rule.minimum_score
            ):
                hit = candidate
        if hit:
            # The outer V target is left-bounded like the V flank on the
            # junction target. Project the entire observed prefix to its edge.
            if placed is None and hit.start:
                hit = extend_primary(hit, block.sequence)
            if placed is None and hit.stop < len(block.sequence):
                hit = extend_primary(hit, block.sequence, leftward=False)
            # Detached V targets lie entirely outside the CDR3. Use the
            # extension substitution score for an ambiguous base throughout.
            score = engine._contig_hit_score(
                hit, block.sequence, 0, 0, rule.scoring, rule.scoring
            )
            hit = replace(hit, score=score)
            offsets = dict(hit.positions)
            points = {k: offsets[r] for k, r in hit.segment.points if r in offsets}
            mapped = dict(hit.segment.points)
            leader = mapped.get("L1Begin", mapped.get("V5UTREnd"))
            if leader is not None and hit.ref_start <= leader:
                points["V5UTRBeginTrimmed"] = hit.start
            anchor = hit.segment.anchor
            if anchor is not None and hit.ref_stop >= anchor - 3:
                points["VEndTrimmed"] = hit.stop
                points["VEndChange"] = engine._segment_end_change(hit, "VEnd", left=False)
            best = hit
        out.append((block, [hit, *([None] * (len(v_hits) - 1))], points))
    return tuple(reversed(out))


def resolve(
    panel,
    chain,
    cdr3,
    clone,
    sequence,
    lo,
    hi,
    alignments,
    reported_hits,
    *,
    contig,
    upstream,
    unprojected,
):
    """Return aligned hits, reported scores, upstream blocks and original traces.

    Call after the baseline contig logic and before constructing reference
    points. No input collection or observation is mutated.
    """
    if contig is None or not getattr(clone, "resolved_rna", False):
        return alignments, reported_hits, upstream, unprojected
    if not (0 <= lo <= hi <= len(sequence) and sequence[lo:hi] == cdr3):
        raise ValueError("Resolved RNA contig does not contain the requested junction")
    aligned = dict(alignments)
    reported = dict(reported_hits)
    raw = dict(unprojected)
    from .runtime_counts import guide_coverage

    coverage = guide_coverage(clone)
    changed = set()
    guides = {}
    for kind in ("V", "J"):
        scores = vj_scores(clone, kind, panel.clone_rules[kind], panel=panel)
        if not scores:
            continue
        guides[kind] = panel.segments.get((chain, kind, scores[0][0]))
        scores = _promote(scores, coverage, kind)
        span = getattr(contig, "reference_span" if kind == "V" else "joining_span", None)
        projected = _project(panel, chain, cdr3, sequence, lo, kind, scores, span)
        if not projected:
            continue
        if (
            not alignments[kind]
            or alignments[kind][0].segment != projected[0].segment
            or alignments[kind][0].ref_start != projected[0].ref_start
        ):
            changed.add(kind)
        raw.pop(kind, None)
        aligned[kind] = projected
        reported[kind] = scores
    if len(guides) == 2 and aligned["V"] and aligned["J"]:
        matches = _resolve_diversity(panel, chain, sequence, cdr3, lo, guides, aligned)
        v, j = aligned["V"][0], aligned["J"][0]
        left, right, found = split_overlaps(matches, sequence, v.stop, j.start)
        if left < v.stop:
            raw["V"] = v
            aligned["V"] = [_slice_hit(v, sequence, v.start, left), *aligned["V"][1:]]
        if right > j.start:
            raw["J"] = j
            aligned["J"] = [_slice_hit(j, sequence, right, j.stop), *aligned["J"][1:]]
        aligned["D"] = found
        reported["D"] = [(h.segment.name, float(h.score)) for h in found]
    blocks = upstream_targets(
        panel, contig, aligned["V"], upstream, changed="V" in changed
    )
    return aligned, reported, blocks, raw
