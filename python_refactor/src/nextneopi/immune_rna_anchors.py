"""Opt-in RNA review after restoring paired targets, before inter-source joins.

Direct records and fragments follow immune_alignment_counts. Evidence comes
from independent search on the observed read pair. Reference outputs are only
opened later, by the separate scoring script.
"""

from .immune_rna_refinement import peer_anchors


def unsupported_v(row, ranked, original):
    """Defer a call when only a weaker V candidate reaches its anchor."""
    if not ranked or not original or original[9]:
        return None
    v_hits, j_hits, _ = ranked
    if not v_hits or not j_hits:
        return None
    j, v = original[-2:]
    if j[:2] != row[:2] or v[:2] != row[:2]:
        raise ValueError("V/J target source changed")
    if j[3] != v[3] or j[3][v[7] : j[7]] != row[2] or j_hits[0][-1] != j[7]:
        return None
    _, top, _, stop, anchor = v_hits[0]
    if anchor is not None or stop > v[7]:
        return None
    scores = [hit[1] for hit in v_hits if hit[4] == v[7]]
    return j if scores and max(scores) < top else None


def terminal_calls(merged, terminal, preset):
    """Resolve full records on restored V targets before choosing a donor."""
    result = {}
    for key, (_, side, _, _, _, best) in merged.items():
        if side == "V" and best is not None:
            result[key] = best[-1]
    for key, (_, gap, tail, row) in terminal.items():
        if gap < 0 or tail > preset.alignment_boundary_tolerance:
            continue
        if key in result and row[1:3] != result[key][1:3]:
            del result[key]
        else:
            result.setdefault(key, row)
    return result


def spans_both_edges(row, hits):
    """A restored target with V/J boundaries can be missing a CDR3 anchor.

    Such a target should not accept a second V or J from another source.
    Leave overlapping boundaries and changes in the original gene unresolved.
    """
    if not hits:
        return False
    v, j = hits
    if not v or not j or v[3] > j[2]:
        return False
    own, other = (v, j) if row[2] == "V" else (j, v)
    return own[4] == row[7] and own[0] == row[6] and other[4] is None


class PairedTargets(dict):
    """Store mate anchors with one secondary V or J observation per source."""

    def __init__(self, initial, upstream, downstream):
        super().__init__(initial)
        self.upstream = upstream
        self.downstream = downstream

    def accepts(self, left, right_ids, right_target, overlap, j_anchor):
        """Compare only observed junction bases, with anchors in query coordinates."""
        ids, _, v, v_anchor, _ = left
        upstream = self.upstream.get(right_ids[0])
        downstream = self.downstream.get(ids[0])
        if upstream is None and downstream is None:
            return True
        junction = (v + right_target[overlap:])[v_anchor : len(v) - overlap + j_anchor]
        if upstream is not None:
            start = upstream[7]
            prefix = upstream[3][start : start + len(junction)]
            if not junction.startswith(prefix):
                return False
        if downstream is not None:
            end = downstream[7]
            suffix = downstream[3][max(0, end - len(junction)) : end]
            if not junction.endswith(suffix):
                return False
        return True


def recheck(
    inputs,
    peers,
    panel,
    *,
    hits,
    targets,
    merged,
    terminal,
    restored_hits,
    alternate_j,
    upstream_v,
    expose_v=False,
):
    """Classify each source once. Two different sides may compete for a join."""
    d, parts, extensions, genes = inputs
    primaries = {r[0]: r for r in parts}
    if len(primaries) != len(parts) or primaries.keys() & {r[0] for r in d}:
        raise ValueError("Expected one primary alignment per source")
    deferred = []
    full = []
    for row in d:
        i = row[0]
        fallback = unsupported_v(row, hits.get(i), targets.get(i))
        if fallback is not None:
            deferred.append(fallback)
        else:
            full.append(row)
    promoted = terminal_calls(merged, terminal, panel.preset)
    for i, row in promoted.items():
        if i not in primaries or primaries[i][:3] != (i, row[1], "V") or row[0] != i:
            raise ValueError("Inconsistent terminal J placement")
        full.append(row)
    preferred = [r for r in parts if r[0] not in promoted] + deferred
    omitted = {r[0] for r in preferred if spans_both_edges(r, restored_hits.get(r[0]))}
    removed = omitted | promoted.keys()
    for i, r in alternate_j.items():
        if (
            i not in primaries
            or primaries[i][:3] != (i, r[1], "V")
            or r[:3] != (i, r[1], "J")
        ):
            raise ValueError("Unpaired downstream J evidence")
    for i, r in upstream_v.items():
        if (
            i not in primaries
            or primaries[i][:3] != (i, r[1], "J")
            or r[:3] != (i, r[1], "V")
        ):
            raise ValueError("Unpaired upstream V evidence")
    up = {i: r for i, r in upstream_v.items() if i not in removed}
    alt = {i: r for i, r in alternate_j.items() if i not in removed}
    kept = [r for r in preferred if r[0] not in omitted] + list(alt.values())
    anchors = {k: v for k, v in peers.items() if k[0] not in removed}
    anchors.update(peer_anchors(deferred + list(alt.values()), {}, panel))
    down = dict(alt)
    if expose_v:
        kept.extend(up.values())
        for i, v in up.items():
            j = primaries[i]
            down[i] = j
            anchors[i, "V", v[3]] = [(j[3], anchors[i, "J", j[3]])]
    all_v = up | {i: primaries[i] for i in alt}
    updated = PairedTargets(anchors, all_v, down)
    values = (
        sorted(full, key=lambda r: r[0]),
        sorted(kept, key=lambda r: r[0]),
        [r for r in extensions if r[0] not in promoted],
        genes,
    )
    changes = {
        "demoted": len(deferred),
        "promoted": len(promoted),
        "omitted": len(omitted),
        "alternate_j": len(alt),
        "upstream_v": len(up),
        "expose_v": expose_v,
    }
    return values, updated, changes
