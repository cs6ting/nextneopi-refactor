"""Attach complete, oriented targets to normalized partials during assembly.

The host supplies its existing first-pass V/J lane, any per-target C alignments
and the post-merge validation callback. No comparison or read files are opened.
"""

from dataclasses import dataclass
from typing import NamedTuple

from nextneopi.immune_seeded_alignment import Alignment, _align_piece, float32


class Conflict(Exception):
    """A shared alignment places the targets, but they disagree too strongly."""


class Unresolved(Exception):
    """Insufficient or ambiguous evidence. Let the caller choose a fallback."""


class Hit(NamedTuple):
    kind: str
    gene: str
    alignment: Alignment
    reference: str


@dataclass(frozen=True, slots=True)
class Target:
    seq: str
    quality: bytes
    hits: tuple = ()
    overlap: tuple | None = None

    def __post_init__(self):
        if len(self.seq) != len(self.quality):
            raise ValueError("Quality and target length differ")
        if self.overlap is not None:
            lo, hi = self.overlap
            if not 0 <= lo < hi <= len(self.seq):
                raise ValueError("Invalid overlap marker")


@dataclass(frozen=True, slots=True)
class Context:
    source: int
    targets: tuple
    positions: dict


@dataclass(frozen=True, slots=True)
class Projection:
    targets: tuple
    merges: tuple

    @property
    def central(self):
        (found,) = (t for t in self.targets if t.overlap is not None)
        return found

    def ordered(self, engine):
        """Return the sequence tuple and center index for a fresh multi-target lookup."""
        items = [
            (
                n,
                t.seq,
                tuple(
                    engine.Evidence(h.kind, h.gene, h.alignment.score, h.alignment.r0)
                    for h in t.hits
                ),
            )
            for n, t in enumerate(self.targets)
        ]
        order = engine.order_targets(items)
        center = next(
            (
                pos
                for pos, (index, _) in enumerate(order)
                if self.targets[index].overlap is not None
            ),
            None,
        )
        if center is None:
            return None
        return tuple(seq for _, seq in order), center


class Match(NamedTuple):
    target: Target
    score: int
    kind: str


def capture(i, lane, targets, role, constant_hits=None, *, constant_refs=None):
    """Collect raw mates before projection. Only numeric rows are indexed.

    constant_hits contains one name-to-alignment dictionary per target, with
    matching references in constant_refs. Inputs must have survived upstream
    filtering and removal of conflicting sides. A single target is supported
    using a lane padded with a missing second alignment for each gene.
    """
    if i != role.source or not role.parts or len(targets) not in (1, 2):
        raise ValueError("Expected one source with one or two targets and partial rows")
    reads = []
    for n, read in enumerate(targets):
        s, q = (read.sequence, read.quality) if hasattr(read, "sequence") else read
        hits = []
        for kind, group in zip("VJ", lane[:2], strict=True):
            for candidate in group:
                gene = candidate[0]
                h = candidate[n + 1]
                if h is None:
                    continue
                if not hasattr(h, "path"):
                    raise Unresolved("Compact V edge lacks a reference start and path")
                hits.append(Hit(kind, gene.name, h, gene.sequence))
        if constant_hits is not None:
            for name, h in constant_hits[n].items():
                if constant_refs is None or name not in constant_refs:
                    raise Unresolved("Missing constant reference")
                ref = constant_refs[name]
                hits.append(Hit("C", name, h, getattr(ref, "sequence", ref)))
        reads.append(Target(s, bytes(q), tuple(hits)))
    by_side = {}
    for row in role.parts:
        matches = [
            n
            for n, t in enumerate(reads)
            if (t.seq, t.quality) == row[3:5]
            and any(h.kind == row[2] and h.gene == row[6] for h in t.hits)
        ]
        if len(matches) != 1:
            raise Unresolved("The normalized side has no unique original target")
        by_side[row[2]] = matches[0]
    return Context(i, tuple(reads), by_side)


def _at(h, position):
    """Alignment index including negative markers, before ReferencePoint decoding."""
    if not h.r0 <= position <= h.r1:
        return -1
    r, q = h.r0, h.q0
    for op in h.path:
        if op == "I":
            q += 1
            continue
        if r == position:
            return -2 - q if op == "D" else q
        r += 1
        q += op != "D"
    if r != position or q != h.q1:
        raise ValueError("Alignment and reference bounds disagree")
    return q


def _shift(a, b):
    if a is None or b is None:
        return None
    start, stop = max(a.r0, b.r0), min(a.r1, b.r1)
    if start >= stop:
        return None
    dx = _at(a, start) - _at(b, start)
    return dx if dx == _at(a, stop) - _at(b, stop) else None


def placement(a, b, *, choose=None):
    """Try V, J and C in order. Only the leading total per family can place."""
    for kind in "VJC":
        left = {h.gene: h.alignment for h in a.hits if h.kind == kind}
        right = {h.gene: h.alignment for h in b.hits if h.kind == kind}
        if not left or not right:
            continue
        scores = {
            gene: (left[gene].score if gene in left else 0)
            + (right[gene].score if gene in right else 0)
            for gene in dict.fromkeys((*left, *right))
        }
        top = max(scores.values())
        leaders = tuple(name for name in scores if scores[name] == top)
        if len(leaders) > 1 and choose is not None:
            winner = choose(kind, leaders)
            if winner not in leaders:
                raise ValueError("Must choose one of the leading genes")
            leaders = (winner,)
        offsets = {_shift(left.get(g), right.get(g)) for g in leaders}
        if len(offsets) != 1:
            raise Unresolved("Equal-scoring genes imply different placements")
        shift = offsets.pop()
        if shift is not None:
            return kind, shift
    return None


def _update(first, second, offset, sequence):
    """Carry evidence forward through a fixed-end band alignment of each span."""
    left = {(h.kind, h.gene): h for h in first.hits}
    right = {(h.kind, h.gene): h for h in second.hits}
    results = []
    for key in dict.fromkeys((*left, *right)):
        record = left.get(key) or right[key]
        ref = record.reference
        a = left[key].alignment if key in left else None
        b = right[key].alignment if key in right else None
        if a is not None and b is not None:
            if ref != right[key].reference:
                raise ValueError("Mismatched reference for a shared gene")
            if _at(a, b.r0) != b.q0 + offset:
                if a.score > b.score:
                    b = None
                else:
                    a = None
        if a is None:
            r0, r1, q0, q1 = b.r0, b.r1, b.q0 + offset, b.q1 + offset
        elif b is None:
            r0, r1, q0, q1 = a.r0, a.r1, a.q0, a.q1
        else:
            r0, q0 = (a.r0, a.q0) if a.r0 < b.r0 else (b.r0, b.q0 + offset)
            r1, q1 = (a.r1, a.q1) if a.r1 > b.r1 else (b.r1, b.q1 + offset)
        if not (0 <= r0 <= r1 <= len(ref) and 0 <= q0 <= q1 <= len(sequence)):
            raise Unresolved("Invalid realignment window")
        h = _align_piece(ref, sequence, r0, r1, q0, q1)
        results.append(Hit(*key, h, ref))
    return tuple(sorted(results, key=lambda h: (h.kind, -h.alignment.score, h.gene)))


def _merge(a, b, offset, kind, minimum, cap, marker=None):
    if offset < 0:
        return _merge(b, a, -offset, kind, minimum, cap, marker)
    n = min(len(a.seq) - offset, len(b.seq))
    if n <= 0:
        return None
    seq = list(a.seq + b.seq[n:])
    qual = bytearray(a.quality + b.quality[n:])
    bad = 0
    for j in range(n):
        i = offset + j
        if seq[i] == b.seq[j]:
            qual[i] = min(cap, qual[i] + b.quality[j])
        else:
            bad += 1
            if b.quality[j] > qual[i]:
                seq[i] = b.seq[j]
            qual[i] = max(1, abs(qual[i] - b.quality[j]))
    if (n - bad) / n < float32(minimum):
        raise Conflict(kind)
    if a.overlap is not None:
        marker = a.overlap
    if b.overlap is not None:
        if marker is not None:
            raise ValueError("Two center markers in one projection")
        marker = tuple(x + offset for x in b.overlap)
    seq = "".join(seq)
    new = Target(seq, bytes(qual), _update(a, b, offset, seq), marker)
    return Match(new, 2 * n - 7 * bad, kind)


def project_pair(
    v, j, k, contexts, *, minimum=0.85, cap=45, fallback=None, choose=None
):
    """Project intact auxiliary targets, retaining both unresolved flanks.

    Input is an exact suffix-prefix pair and preselected numeric rows. A missing
    context or unresolved ranking raises Unresolved. A low identity under a
    supported reference shift raises Conflict. fallback(a,b) supplies an
    independently accepted pure sequence offset or None when unavailable.
    """
    if v[0] == j[0] or v[2] != "V" or j[2] != "J":
        raise ValueError("Expected separate V and J sources")
    if not (0 < k <= min(len(v[3]), len(j[3])) and v[3][-k:] == j[3][:k]):
        raise ValueError("Expected an exact overlap")
    before, after, selected = [], [], []
    for row in (v, j):
        ctx = contexts.get(row[0])
        if ctx is None or ctx.source != row[0] or row[2] not in ctx.positions:
            raise Unresolved("No current target for this side")
        ix = ctx.positions[row[2]]
        t = ctx.targets[ix]
        if (t.seq, t.quality) != row[3:5]:
            raise Unresolved("Stale source context")
        before.extend(ctx.targets[:ix])
        after.extend(ctx.targets[ix + 1 :])
        selected.append(t)
    stop = len(v[3])
    center = _merge(*selected, stop - k, "central", 1.0, cap, (stop - k, stop)).target
    events = []

    def match(first, second):
        plan = placement(first, second, choose=choose)
        if plan is not None:
            family, delta = plan
            return _merge(first, second, delta, family, minimum, cap)
        if fallback is not None:
            delta = fallback(first, second)
            if delta is not None:
                return _merge(first, second, delta, "sequence", 0.0, cap)
        return None

    highest = None
    for flank, side in (("before", before), ("after", after)):
        while side:
            winner = None
            for index, t in enumerate(side):
                hit = match(t, center)
                if hit and (highest is None or hit.score > highest):
                    highest = hit.score
                    winner = index, hit
            if winner is None:
                break
            index, hit = winner
            events.append((flank, hit.kind, hit.score))
            center = hit.target
            del side[index]
    for flank, side in (("before", before), ("after", after)):
        while len(side) > 1:
            hit = match(side[0], side[1])
            if not hit:
                break
            events.append((flank + "_pair", hit.kind, hit.score))
            side[:2] = [hit.target]
    return Projection(tuple(before + [center] + after), tuple(events))


def decide(v, j, k, contexts, validate, outcome, **options):
    """Return (Competition outcome, validated value) without mutating the index."""
    try:
        placed = project_pair(v, j, k, contexts, **options)
    except Conflict:
        return outcome.RETRY, None
    result = validate(placed)
    if not result:
        return outcome.RELEASE, None
    return outcome.COMMIT, result


def rebind(projected, engine, start_rng, search, scope, boundary):
    """Return the central target's hits in the observe.bind layout, or ()."""
    ordered = projected.ordered(engine)
    if ordered is None:
        return ()
    targets, center = ordered
    vv, jj, variables, joining = engine.query(targets, start_rng, search, scope)
    if not variables or not joining:
        return ()
    v, j = variables[0], joining[0]
    left, right = vv[center].get(v), jj[center].get(j)
    if left is None or right is None or v.anchor is None or j.anchor is None:
        return ()
    return (
        v.name,
        j.name,
        left.q1,
        right.q0,
        boundary(left, v.anchor),
        boundary(right, j.anchor + 3),
        left.r1 >= v.anchor - 3,
        right.r0 <= j.anchor + 6,
        tuple(gene.name for gene in variables),
    )
