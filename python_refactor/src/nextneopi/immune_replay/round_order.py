"""Order second-round partials by the live first-round seed buckets.

This module changes only its own assembly stream. Its caller supplies
the existing Trove traversal and the existing first-round Competition.
A source is one input record, even when it has both V and J roles.
"""

from dataclasses import dataclass


def _coded(word, code):
    key = 0
    for base in word:
        key = (key << 2) | code[base]
    return key


def _bundle(donor, query):
    def members(source):
        return source if isinstance(source, tuple) else (source,)

    return members(donor) + members(query)


@dataclass(frozen=True)
class Schedule:
    ranks: dict
    exhausted: frozenset
    deferred: frozenset

    def reorder(self, rows):
        # Do not restore an indexed source after all its seeds were stolen.
        kept = []
        for row in rows:
            (source,) = row[0]
            if source in self.exhausted:
                continue
            if source not in self.ranks:
                raise ValueError("Unrecognized source in second-round partials")
            kept.append(row)
        return sorted(kept, key=lambda row: self.ranks[row[0][0]])


class _Capture:
    """Observe source use only after the decision callback commits."""

    def __init__(self, index, order, *, live):
        self.index = index
        self.order = order
        self.joins = {}
        # No key is removed, even if all occurrences in a bucket are removed.
        # A shallow snapshot suffices for the control using pre-decision order.
        self.table = (
            index._buckets if live else {k: tuple(v) for k, v in index._buckets.items()}
        )

    @property
    def truncated(self):
        return self.index.truncated

    def resolve(self, query, decide):
        plan = self.index.resolve(query, decide)
        if plan is not None:
            self.joins[query.source] = _bundle(plan.donor.source, query.source)
        return plan

    def schedule(self, sources, *, interleave=True):
        ranks = {}
        if not interleave:
            for token in self.joins.values():
                ranks[token] = len(ranks)
        pending = set()
        for source in sources:
            if source in self.joins:
                # A successful product is emitted at its J visit, even if
                # this J would have been a deferred V in case of failure.
                if interleave:
                    ranks[self.joins[source]] = len(ranks)
                continue
            if self.index.consumed(source):
                continue
            if self.index.indexed(source):
                pending.add(source)
            else:
                ranks[source] = len(ranks)
        deferred = frozenset(pending)
        buckets = {_coded(k, self.order.code): v for k, v in self.table.items()}
        if len(buckets) != len(self.table):
            raise ValueError("Seed encoding is not injective")
        for key in self.order.order(buckets):
            for donor, _ in buckets[key]:
                source = donor.source
                if source in pending:
                    ranks[source] = len(ranks)
                    pending.remove(source)
        return Schedule(ranks, frozenset(pending), deferred)


class RoundOrder:
    """Bridge joint_competition.Stream and the ordered first-pass map."""

    def __init__(self, stream, order, *, live=True, interleave=True):
        if stream.round:
            raise ValueError("Install before the first J query")
        self.stream = stream
        self.order = order
        self.live = live
        self.interleave = interleave
        self.prior = stream.active.compete
        self.schedule = None
        self.capture = None

    def candidates(self, left, right, locate, emit, genes=None, breaks=None, *, peers):
        events = self.stream.events
        if self.schedule is not None:
            if self.stream.round != 1:
                raise ValueError("This validation adapter expects two rounds")

            def reordered(rows, side):
                result = self.schedule.reorder(rows)
                events["round2_dropped_" + side] += len(rows) - len(result)
                events["round2_moved_" + side] += sum(
                    a[0] != b[0] for a, b in zip(rows, result)
                )
                return result

            return self.prior(
                reordered(left, "V"),
                reordered(right, "J"),
                locate,
                emit,
                genes,
                breaks,
                peers=peers,
            )

        # The active map precedes the V/J split and the legacy tail sort.
        available = {r[0][0] for group in (left, right) for r in group}
        sources = list(
            dict.fromkeys(r[0] for r in peers.active.values() if r[0] in available)
        )
        if len(sources) != len(available):
            raise ValueError("Missing unsplit source order")
        factory = self.stream.factory

        def observe(donors, cfg):
            self.capture = _Capture(factory(donors, cfg), self.order, live=self.live)
            return self.capture

        self.stream.factory = observe
        try:
            result = self.prior(left, right, locate, emit, genes, breaks, peers=peers)
            if self.capture is None:
                raise RuntimeError("No first-round competition was constructed")
            self.schedule = self.capture.schedule(sources, interleave=self.interleave)
            events["round1_deferred"] += len(self.schedule.deferred)
            events["round1_exhausted"] += len(self.schedule.exhausted)
            return result
        finally:
            self.capture = None
            self.stream.factory = factory


def attach(stream, order, *, live=True, interleave=True):
    """Install once after joint_competition.attach and before q.run."""
    obj = RoundOrder(stream, order, live=live, interleave=interleave)
    stream.active.compete = obj.candidates
    return obj
