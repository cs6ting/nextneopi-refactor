"""Project a shared reference onto auxiliary and combined targets."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from struct import pack, unpack


@dataclass(slots=True, frozen=True)
class Alignment:
    gene: str
    score: int
    ref_start: int
    ref_stop: int
    query_start: int
    indels: tuple[tuple[str, int], ...] = ()

    def at(self, position: int) -> int:
        """Convert a boundary to query coordinates, retaining the JVM deletion marker."""
        if not self.ref_start <= position <= self.ref_stop:
            raise ValueError("Projection outside reference interval")
        x = self.query_start + position - self.ref_start
        for op, coord in self.indels:
            if coord > position:
                break
            if op == "I":
                x += 1
            elif op == "D":
                if coord == position:
                    return -2 - x
                x -= 1
            else:
                raise ValueError("Indels must be insertions or deletions")
        return x


@dataclass(slots=True, frozen=True)
class Projection:
    shift: int
    overlap: int
    matches: int
    conflict: bool


def project(
    extra: str,
    target: str,
    extra_hits: Iterable[Alignment],
    target_hits: Iterable[Alignment],
    target_origin: int,
    minimum_identity: float,
) -> Projection | None:
    """Return a conflict only when a unique highest-scoring gene gives a consistent shift.

    Target hits are measured relative to an input read starting at target_origin
    inside the assembled sequence. A missing or ambiguous placement is unresolved.
    """
    a = {r.gene: r for r in extra_hits}
    b = {r.gene: r for r in target_hits}
    if not a or not b or not a.keys() & b.keys():
        return None
    scores = {
        key: (a[key].score if key in a else 0) + (b[key].score if key in b else 0)
        for key in a.keys() | b.keys()
    }
    best = max(scores, key=scores.get)
    if (
        sum(x == scores[best] for x in scores.values()) != 1
        or best not in a
        or best not in b
    ):
        return None
    x, y = a[best], b[best]
    low, high = max(x.ref_start, y.ref_start), min(x.ref_stop, y.ref_stop)
    if low >= high:
        return None

    def delta(at):
        lhs, rhs = x.at(at), y.at(at)
        if lhs < 0 or rhs < 0:
            return None
        return rhs + target_origin - lhs

    shift = delta(low)
    if shift is None or shift != delta(high):
        return None
    start = max(0, shift)
    stop = min(len(target), len(extra) + shift)
    if start >= stop:
        return None
    length = stop - start
    matches = sum(
        a == b
        for a, b in zip(
            extra[start - shift : stop - shift], target[start:stop], strict=True
        )
    )
    threshold = unpack("f", pack("f", minimum_identity))[0]
    return Projection(shift, length, matches, matches / length < threshold)
