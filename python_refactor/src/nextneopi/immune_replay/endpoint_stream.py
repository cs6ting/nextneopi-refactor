"""Opt-in assembly of physical V/J edges without an input CDR3 boundary.

Install after joint_competition.attach and before round_order.attach. Preserve
source keys, so a source with both roles is consumed at most once in a round.
"""

from __future__ import annotations

from functools import partial


def _index(rows, kind, events):
    selected = {}
    for row in rows:
        (source,), _, _, anchor, edge = row
        if edge is None:
            events["no_edge_" + kind] += 1
            continue
        if source in selected:
            events["duplicate_" + kind] += 1
            continue
        selected[source] = row
        if anchor is None:
            events["trimmed_" + kind] += 1
    return selected


def _project(stream, plan, left, right, peers):
    """Never slice a CDR3 from an absent input boundary."""
    if left[7] is not None and right[7] is not None:
        return stream.project(plan, left, right, peers)
    i, j = plan.donor.source, plan.query.source
    if i not in stream.contexts or j not in stream.contexts:
        raise stream.flanks.Unresolved("Missing physical-edge context")
    projected = stream.intervals.project_placement(
        plan,
        stream.contexts,
        flanks=stream.flanks,
        assembly=stream.fr.assembly_core,
        minimum=stream.fr.guard.cap,
        cap=stream.preset.max_partial_quality,
        fallback=stream.rebind.placement,
        choose=lambda kind, leaders: min(leaders),
    )
    ordered = projected.ordered(stream.rebind.core)
    if ordered is None:
        raise stream.flanks.Unresolved("Dropped physical-edge center")
    if len(ordered[0]) > 1:
        stream.active.gather[i, j, plan.width] = ordered
    center = projected.central
    return stream.fr.Target(center.seq, center.quality, overlap=center.overlap)


def _candidates(
    stream,
    prior,
    both_rounds,
    left,
    right,
    locate,
    emit,
    genes=None,
    breaks=None,
    *,
    peers,
):
    if stream.round and not both_rounds:
        # Isolate the first-round effect for a paired comparison. The old
        # second-round adapter requires both numeric anchors for slicing.
        return prior(
            [r for r in left if None not in r[3:]],
            [r for r in right if None not in r[3:]],
            locate,
            emit,
            genes,
            breaks,
            peers=peers,
        )
    stream.round += 1
    events = stream.events
    donors = _index(left, "V", events)
    queries = _index(right, "J", events)
    names = genes or {}
    decision = stream.core.Outcome

    def fragment(row):
        (source,), chain, seq, _, edge = row
        loci = ("TRA", "TRD") if chain == "TRAD" else (chain,)
        return stream.core.Fragment(
            source, seq, edge, frozenset(loci), names.get((source,), frozenset())
        )

    index = stream.factory((fragment(row) for row in donors.values()), stream.cfg)

    def decide(plan):
        i, j, width = plan.donor.source, plan.query.source, plan.width
        li, _, v, va, ve = donors[i]
        ri, chain, seq, ja, je = queries[j]
        lrow = peers.active[i, "V", v]
        rrow = peers.active[j, "J", seq]
        key = i, j, width
        events["attempts"] += 1
        normal = plan.shift >= 0 and plan.stop == len(v)
        edge_only = va is None or ja is None
        if edge_only:
            events["edge_attempt"] += 1
            events["edge_negative"] += plan.shift < 0
        if normal and len(v) - ve + je - width < -6:
            events["broader_seed"] += 1
        try:
            try:
                target = _project(stream, plan, lrow, rrow, peers)
            except (stream.flanks.Conflict, stream.fr.assembly_core.Conflict):
                events["retry"] += 1
                events["edge_retry"] += edge_only
                return decision.RETRY
            except stream.flanks.Unresolved:
                events["unresolved_release"] += 1
                events["edge_unresolved"] += edge_only
                return decision.RELEASE
            if target is None:
                if edge_only:
                    raise RuntimeError("No projection for an end-only pair")
                mates = peers.get((i, "V", v))
                if mates and not stream.fr.c.mate_compatible(
                    mates, peers[j, "J", seq], v, seq, width
                ):
                    events["mate_retry"] += 1
                    return decision.RETRY
                if not peers.accepts(
                    donors[i], ri, seq, width, ja
                ) and not peers.rescue(donors[i], ri, seq, width, ja):
                    events["aux_retry"] += 1
                    return decision.RETRY
            if breaks and ((li, "V") in breaks or (ri, "J") in breaks):
                events["long_gap"] += 1
                if stream.break_policy == "release":
                    events["break_release"] += 1
                    return decision.RELEASE
            if target is not None:
                peers.rebound[key] = target
            cdr = None
            if normal and not edge_only:
                cdr = (v + seq[width:])[va : plan.shift + ja]
            if not emit(li, ri, chain, v, seq, va, ve, ja, je, width, cdr):
                events["validation_release"] += 1
                events["edge_release"] += edge_only
                return decision.RELEASE
            events["committed"] += 1
            events["edge_commit"] += edge_only
            events["nonstandard_commit"] += not normal
            return decision.COMMIT
        finally:
            peers.rebound.pop(key, None)
            stream.active.gather.pop(key, None)

    for query in queries.values():
        index.resolve(fragment(query), decide)
    events["truncated_rounds"] += int(index.truncated)


def attach(stream, *, both_rounds=True):
    """Use the active adapter's existing emit, projection, and scheduling hooks."""
    if stream.round:
        raise ValueError("Install before the first query")
    prior = stream.active.compete
    if getattr(prior, "__self__", None) is not stream:
        raise ValueError("Install once, before round_order.attach")
    stream.active.compete = partial(_candidates, stream, prior, both_rounds)
    return stream
