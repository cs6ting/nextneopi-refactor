"""First-pass competition between indexed partials and incoming observations.

One Competition owns a single ordered stream. Source keys identify whole input
observations, including those that can participate on either side. Biological
alignment and consensus checks belong to the caller.
"""

from __future__ import annotations

from collections.abc import Callable, Hashable, Iterable, Iterator
from dataclasses import dataclass
from enum import Enum, auto
from typing import NamedTuple


class Fragment(NamedTuple):
    source: Hashable
    bases: str
    edge: int | None
    chains: frozenset[str] = frozenset()
    genes: frozenset[str] = frozenset()


@dataclass(frozen=True, slots=True)
class Limits:
    seed: int
    offset: int
    minimum_overlap: int
    max_donors: int
    max_matches: int
    allow_chimeras: bool = False

    def __post_init__(self):
        if min(self.seed, self.minimum_overlap, self.max_donors, self.max_matches) < 1:
            raise ValueError("Seed length, overlap and index limits must be positive")


class Placement(NamedTuple):
    donor: Fragment
    query: Fragment
    donor_seed: int
    query_seed: int
    bucket_rank: int
    start: int
    stop: int

    @property
    def shift(self) -> int:
        """Query origin in donor coordinates, which can precede the donor."""
        return self.donor_seed - self.query_seed

    @property
    def width(self) -> int:
        return self.stop - self.start


class Outcome(Enum):
    COMMIT = auto()
    RETRY = auto()
    RELEASE = auto()


class Competition:
    """Mutable seed lists. Index order, query order and bucket order all matter."""

    def __init__(self, donors: Iterable[Fragment], limits: Limits):
        self.limits = limits
        self._buckets: dict[str, list[tuple[Fragment, int]]] = {}
        self._used: set[Hashable] = set()
        self._indexed: set[Hashable] = set()
        self.truncated = False
        self._busy = False
        alphabet = frozenset("ACGT")
        k = limits.seed
        for item in donors:
            if item.edge is None:
                continue
            if item.source in self._indexed:
                raise ValueError(
                    "Supply only the first eligible donor target per source"
                )
            start = item.edge + limits.offset
            if start < 0 or start + k >= len(item.bases):
                continue
            self._indexed.add(item.source)
            for ix in range(start, len(item.bases) - k):
                word = item.bases[ix : ix + k]
                if alphabet.issuperset(word):
                    self._buckets.setdefault(word, []).append((item, ix))
            if len(self._indexed) == limits.max_donors:
                break

    def indexed(self, key: Hashable) -> bool:
        return key in self._indexed

    def consumed(self, key: Hashable) -> bool:
        return key in self._used

    def bucket(self, word: str) -> tuple[tuple[Hashable, int], ...]:
        """Read-only snapshot, including entries hidden by consumption or a cap."""
        return tuple((d.source, pos) for d, pos in self._buckets.get(word, ()))

    def candidates(
        self, query: Fragment, excluded: frozenset = frozenset()
    ) -> Iterator[Placement]:
        """Enumerate exact placements in JVM visit order without taking an entry.

        Several seeds may expose the same placement. The first occurrence wins
        an equal-width tie. Only its individual seed is removed by resolve().
        """
        return self._ordered(query, excluded, leaders=False)

    def _ordered(self, query, excluded, *, leaders):
        if query.source in self._used:
            return
        cfg = self.limits
        k, cap = cfg.seed, cfg.max_matches
        right = query.bases
        end = len(right) - k
        if query.edge is not None:
            end = min(end, query.edge - cfg.offset)
        used = self._used
        invalid = excluded | {query.source}
        floor = cfg.minimum_overlap - 1 if leaders else 0
        chains = query.chains if not cfg.allow_chimeras else frozenset()
        genes = query.genes
        for q in range(end):
            bucket = self._buckets.get(right[q : q + k])
            if not bucket:
                continue
            if len(bucket) > cap:
                self.truncated = True
            for rank, (donor, pos) in enumerate(bucket):
                if rank >= cap:
                    break
                if donor.source in used or donor.source in invalid:
                    continue
                if chains and donor.chains.isdisjoint(chains):
                    continue
                if genes and donor.genes and donor.genes.isdisjoint(genes):
                    continue
                shift = pos - q
                seq = donor.bases
                lo = max(0, shift)
                hi = min(len(seq), shift + len(right))
                if hi - lo <= floor:
                    continue
                if seq[lo:hi] == right[lo - shift : hi - shift]:
                    if leaders:
                        floor = hi - lo
                    yield Placement(donor, query, pos, q, rank, lo, hi)

    def resolve(
        self, query: Fragment, decide: Callable[[Placement], Outcome]
    ) -> Placement | None:
        """Resolve one query. A hard conflict steals only the selected seed.

        RETRY excludes that donor for this query and restarts the search.
        RELEASE appends that occurrence at the end of the same seed list and
        finishes this query. COMMIT consumes both sources for this pass.
        """
        if self._busy:
            raise RuntimeError("Nested decisions on the same competition are invalid")
        self._busy = True
        rejected = set()
        try:
            while True:
                chosen = None
                for plan in self._ordered(query, rejected, leaders=True):
                    chosen = plan
                    if plan.width == len(query.bases):
                        break
                if chosen is None:
                    return None
                q = chosen.query_seed
                word = query.bases[q : q + self.limits.seed]
                bucket = self._buckets[word]
                selected = bucket.pop(chosen.bucket_rank)
                try:
                    result = decide(chosen)
                    if not isinstance(result, Outcome):
                        raise TypeError("The decision callback must return an Outcome")
                except BaseException:
                    bucket.insert(chosen.bucket_rank, selected)
                    raise
                if result is Outcome.RETRY:
                    rejected.add(chosen.donor.source)
                    continue
                if result is Outcome.RELEASE:
                    bucket.append(selected)
                    return None
                self._used.update((chosen.donor.source, query.source))
                return chosen
        finally:
            self._busy = False
