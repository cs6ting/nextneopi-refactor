"""Optional extra J queries from already captured two-target alignments.

Use with the paired_direct fallback_target module and endpoint_stream.
No records are read here. The extra J row is a full-query scan instruction;
its edge field is a search limit, not evidence of a J alignment.
"""

from dataclasses import replace


class Queries:
    """One instance per original assembly pass, populated while reading roles."""

    def __init__(self, selection):
        self.selection = selection
        self.sources = set()
        self.without_j = set()

    def augment(self, role, context):
        """Return unmodified evidence when a normal J target is available."""
        if not role.parts or context is None or len(context.targets) != 2:
            return role, context
        if role.source != context.source:
            raise ValueError("Role and alignment context disagree")
        if "J" in context.positions or any(p[2] == "J" for p in role.parts):
            return role, context
        left_v, right_j, right_c = self.selection.spans(context)
        reads = context.targets
        side = self.selection.fallback_index(
            tuple(len(t.seq) for t in reads),
            tuple(bool(t.hits) for t in reads),
            left_v=left_v,
            right_j=right_j,
            right_c=right_c,
        )
        if side is None:
            return role, context
        i = role.source
        if len(role.parts) != 1 or role.parts[0][2] != "V":
            raise ValueError("Fallback requires a retained partial without a J role")
        prior = role.parts[0]
        target = reads[side]
        # position_stream and endpoint_stream require a numeric search limit
        # in the role. The competition below uses edge=None and scans the
        # entire available target. No J gene, alignment or anchor is invented.
        query = (
            i,
            prior[1],
            "J",
            target.seq,
            target.quality,
            len(target.seq),
            None,
            None,
            0,
        )
        peers = dict(role.peers)
        peers[i, "J", target.seq] = (None,) * 20
        updated = replace(
            role,
            parts=(prior, query),
            peers=peers,
            upstream=prior,
            downstream=query,
            unanchored=tuple(p for p in role.unanchored if p != ("J", side)),
        )
        new_context = replace(context, positions={**context.positions, "J": side})
        self.sources.add(i)
        if not any(h.kind == "J" for t in reads for h in t.hits):
            self.without_j.add(i)
        return updated, new_context

    def fragment(self, query):
        if query.source not in self.sources:
            return query
        # Missing J gene means there is no J-chain mask. The V intersection
        # check is still required and is already represented by query.genes.
        scope = frozenset() if query.source in self.without_j else query.chains
        return query._replace(edge=None, chains=scope)

    def attach(self, stream):
        """Wrap the index before round_order takes its first-round snapshot."""
        if stream.round:
            raise ValueError("Install before the first query")
        previous = stream.factory
        if getattr(previous, "fallback", False):
            raise ValueError("Duplicate fallback handler")

        def factory(donors, cfg):
            index = previous(donors, cfg)
            resolve = index.resolve

            def wrapped(query, decide):
                return resolve(self.fragment(query), decide)

            index.resolve = wrapped
            return index

        factory.fallback = True
        stream.factory = factory
        return stream
