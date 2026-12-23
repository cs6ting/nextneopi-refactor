"""Partial assembly transitions independent of the overlap index and the aligner.

Coordinates are zero-based, half-open. A source occurs once per bundle, even if
its two targets survive in different positions. Accepted bundles enter the next
round in emission order, ahead of the unconsumed donor tail.
"""

from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Target:
    seq: str
    quality: bytes
    v_end: int | None = None
    j_begin: int | None = None
    begin: int | None = None
    end: int | None = None
    overlap: tuple[int, int] | None = None
    v_span: int = 0
    j_span: int = 0
    c_span: int = 0
    unaligned: bool = False

    def __post_init__(self):
        if len(self.seq) != len(self.quality):
            raise ValueError("sequence and quality length differ")
        coords = self.v_end, self.j_begin, self.begin, self.end
        if any(n is not None and not 0 <= n <= len(self.seq) for n in coords):
            raise ValueError("target coordinate out of bounds")
        if self.overlap is not None:
            a, b = self.overlap
            if not 0 <= a < b <= len(self.seq):
                raise ValueError("invalid overlap")

    @property
    def cdr(self):
        return self.begin is not None and self.end is not None and self.begin < self.end

    @property
    def junction(self):
        return (
            self.v_end is not None
            and self.j_begin is not None
            and self.v_end <= self.j_begin
        )


@dataclass(frozen=True)
class Bundle:
    ids: tuple[int, ...]
    chain: str
    targets: tuple[Target, ...]

    def __post_init__(self):
        if not self.ids or not self.targets or len(set(self.ids)) != len(self.ids):
            raise ValueError("empty bundle or duplicate source")

    def roles(self):
        """Index a single target per side. Terminal bundles bypass both indices."""
        if any(t.cdr or t.junction for t in self.targets):
            return {}
        roles = {}
        for index, t in enumerate(self.targets):
            if t.end is None and t.v_end is not None:
                roles.setdefault("V", index)
            if t.begin is None and t.j_begin is not None:
                roles.setdefault("J", index)
        if "J" not in roles and len(self.targets) == 2:
            a, b = self.targets
            if a.v_span == len(a.seq) and b.unaligned:
                roles["J"] = 1
            elif b.c_span + b.j_span == len(b.seq) and a.unaligned:
                roles["J"] = 0
        return roles


@dataclass(frozen=True)
class Match:
    target: Target
    score: int


class Conflict(Exception):
    """Reject this donor and retry selection for the same receiving target."""


def combine(left, right, k):
    """Central exact overlap with quality saturation and a fresh overlap marker."""
    if (
        not 0 < k <= min(len(left.seq), len(right.seq))
        or left.seq[-k:] != right.seq[:k]
    ):
        raise ValueError("invalid suffix-prefix overlap")
    scores = bytes(min(45, x + y) for x, y in zip(left.quality[-k:], right.quality[:k]))
    return Target(
        left.seq + right.seq[k:],
        left.quality[:-k] + scores + right.quality[k:],
        overlap=(len(left.seq) - k, len(left.seq)),
    )


def project_targets(left, li, right, ri, central, match):
    """Reconcile flanks in order. match(a,b) -> Match, None or raise Conflict.

    A returned match must carry forward the central overlap, translated through
    any shift. A failed lookup leaves both targets intact.
    """
    if not set(left.ids).isdisjoint(right.ids):
        raise ValueError("overlapping source bundles")
    if not 0 <= li < len(left.targets) or not 0 <= ri < len(right.targets):
        raise IndexError("missing primary target")
    before = list(left.targets[:li] + right.targets[:ri])
    after = list(left.targets[li + 1 :] + right.targets[ri + 1 :])
    high = None
    for side in (before, after):
        while side:
            choice = None
            for index, t in enumerate(side):
                candidate = match(t, central)
                if candidate is not None and (high is None or candidate.score > high):
                    high = candidate.score
                    choice = index, candidate.target
            if choice is None:
                break
            index, central = choice
            del side[index]
    for side in (before, after):
        while True:
            merged = False
            for i, a in enumerate(side):
                for j in range(i + 1, len(side)):
                    candidate = match(a, side[j])
                    if candidate is not None:
                        side[i] = candidate.target
                        del side[j]
                        merged = True
                        break
                if merged:
                    break
            if not merged:
                break
    return Bundle(left.ids + right.ids, right.chain, tuple(before + [central] + after))


def validate(bundle, realign, n_covered):
    """realign must recompute the top hits, separately from anchor availability.

    Each realigned target has a corresponding pair of raw V/J alignment edges.
    A raw edge can exist even when its trimmed reference point is unavailable.
    None means that the caller must roll back this join.
    """
    targets, hits = realign(bundle.targets)
    if len(targets) != len(bundle.targets) or len(hits) != len(targets):
        raise ValueError("realignment changed target order or cardinality")
    for t, (v, j) in zip(targets, hits):
        if t.overlap is not None:
            if v is None or j is None or not n_covered(t, v, j):
                return None
            return replace(bundle, targets=tuple(targets))
    return None


class Round:
    """Commit and requeue are separate operations. A rejected pair consumes nothing."""

    def __init__(self):
        self.consumed = set()
        self.accepted = []

    def commit(self, bundle):
        if bundle is None:
            return False
        if not self.consumed.isdisjoint(bundle.ids):
            raise ValueError("source reused in this pass")
        self.consumed.update(bundle.ids)
        self.accepted.append(bundle)
        return True

    def next_inputs(self, remaining, donor_tail):
        seen = set()
        for bundle in self.accepted:
            seen.update(bundle.ids)
            if bundle.roles():
                yield bundle
        for group in (remaining, donor_tail):
            for bundle in group:
                if seen.isdisjoint(bundle.ids):
                    seen.update(bundle.ids)
                    yield bundle
                elif not seen.issuperset(bundle.ids):
                    raise ValueError("partial reuse of an earlier bundle")
