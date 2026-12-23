"""Admit physically anchored partials without inventing CDR3 coordinates.

The caller supplies the existing paired and merged decision modules from the
canonical worker. No changes are made to its initial score or hit admission.
"""

from dataclasses import replace


def _recover(role, lane, targets, *, paired, kinds, fr3=None, position=None):
    direct = paired.paired_direct
    v, j = direct.leading_hits(lane)
    if not (v or j):
        return role
    if v and j:
        common = direct._chains(v[0]) & direct._chains(j[0])
        if len(common) != 1:
            return role
        chain = next(iter(common))
    else:
        chain = (v or j)[0].chain
    reads = tuple(map(paired._read, targets))
    mapped = []
    for side, read in enumerate(reads):
        points = direct.target_points(v, j, side, fr3=fr3, sequence=read.sequence)
        mapped.append(paired._target(read, points, v, j, side, fr3))
    indices = paired.Bundle((role.source,), chain, tuple(mapped)).roles()
    rows = {row[2]: row for row in role.parts}
    peers = dict(role.peers)
    restored = set()
    for kind, group in (("V", v), ("J", j)):
        if kind not in kinds or kind in rows or not group or kind not in indices:
            continue
        side = indices[kind]
        t = mapped[side]
        edge, anchor = (t.v_end, t.begin) if kind == "V" else (t.j_begin, t.end)
        hit = group[side + 1]
        if edge is None or anchor is not None or hit is None:
            continue
        i = role.source
        rows[kind] = (
            i,
            chain,
            kind,
            t.seq,
            t.quality,
            edge,
            group[0].name,
            None,
            hit.score,
        )
        restored.add((kind, side))
        if len(mapped) == 2:
            other = 1 - side
            pts = paired._peer_points(
                mapped[other], j, other, position or direct.boundary
            )
            peers[i, kind, t.seq] = [(mapped[other].seq, pts)] if kind == "V" else pts
        elif kind == "J":
            peers[i, kind, t.seq] = paired._peer_points(
                t, j, side, position or direct.boundary
            )
    if not restored:
        return role
    genes = frozenset(
        g.name
        for g, *_ in lane[0]
        if not j or not direct._chains(g).isdisjoint(direct._chains(j[0]))
    )
    return replace(
        role,
        status="partial",
        parts=tuple(rows[k] for k in "VJ" if k in rows),
        peers=peers,
        genes=genes,
        upstream=rows["V"] if len(rows) == 2 else None,
        downstream=rows["J"] if len(rows) == 2 else None,
        unanchored=tuple(p for p in role.unanchored if p not in restored),
    )


def install(paired, merged, kinds="VJ"):
    """Wrap one private worker's paired_roles and merged_roles once.

    A recovered row always has a numeric trim boundary at index 5. The missing
    anchor at index 7 stays None until a new alignment resolves it.
    """
    if kinds not in ("V", "J", "VJ"):
        raise ValueError("Expected V, J, or VJ")
    prior_pair, prior_single = paired.classify, merged.decide
    if getattr(prior_pair, "trimmed", False):
        raise ValueError("Already installed")

    def classify(i, lane, targets, **kw):
        result = prior_pair(i, lane, targets, **kw)
        if not result.unanchored:
            return result
        return _recover(
            result,
            lane,
            targets,
            paired=paired,
            kinds=kinds,
            fr3=kw.get("fr3"),
            position=kw.get("query_position"),
        )

    def decide(i, targets, scored, minimum, *, limits=(5, 5)):
        result = prior_single(i, targets, scored, minimum, limits=limits)
        if result.status != "unresolved":
            return result
        winner = max(range(len(scored)), key=lambda k: scored[k][0])
        score, _, _, lane = scored[winner]
        groups = tuple(
            merged.single_hits(hits, score, minimum, n)
            for hits, n in zip(lane[:2], limits, strict=True)
        )
        selected = (targets[winner],)
        normalized = merged.normalize_hits.postprocess((*groups, {}, ()), selected)
        return _recover(result, normalized, selected, paired=paired, kinds=kinds)

    classify.trimmed = True
    paired.classify = classify
    merged.decide = decide
