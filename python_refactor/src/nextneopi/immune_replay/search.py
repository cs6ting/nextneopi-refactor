"""Ordered paired and single-target search. The engine supplies alignment primitives."""

from dataclasses import dataclass
from struct import pack, unpack


def _float(value):
    return unpack("f", pack("f", value))[0]


def search_joining(begin, end, search):
    """Keep whole hit groups. Each successful call bounds the next prefix.

    The callback takes absolute half-open coordinates and returns ranked
    (reference, hit) pairs. A hit exposes q0 and score. The last unsuccessful
    query still consumes the sampler's normal draws.
    """
    if not 0 <= begin <= end:
        raise ValueError("Invalid query interval")
    selected = []
    cutoff = _float(0.6)
    while True:
        current = search(begin, end)
        if not current:
            return selected
        hit = current[0][1]
        if not begin <= hit.q0 < end:
            raise ValueError("A successful J query must shrink its interval")
        if not selected or _float(selected[0][1].score * cutoff) <= hit.score:
            selected = current
        end = hit.q0


@dataclass(frozen=True)
class Replay:
    paired: tuple
    merged: tuple
    target: object
    before_merge: object
    calls: tuple


class Query:
    """Bind orientation, coordinates and one shared random stream to searches."""

    def __init__(self, align, rng):
        self.align = align
        self.rng = rng
        self.calls = []

    def position(self):
        return self.align.position(self.rng)

    def run(self, phase, strand, mate, kind, seq, begin=0, end=None, mask=None):
        def call(start, stop):
            self.calls.append((phase, strand, mate, kind, start, stop, self.position()))
            return self.align.search(phase, kind, seq, start, stop, self.rng, mask)

        stop = len(seq) if end is None else end
        if kind == "J":
            return search_joining(begin, stop, call)
        return call(begin, stop)


def _paired(query, strand, targets):
    engine = query.align
    variables = [
        query.run("paired", strand, side, "V", seq) for side, seq in enumerate(targets)
    ]
    v, edges, flags = engine.combine_variable(targets, variables, query.rng)
    joining = []
    mask = engine.mask("J", v)
    for side, seq in enumerate(targets):
        start = engine.junction_start(v, edges, side, seq)
        if start is None:
            joining.append([])
            continue
        joining.append(query.run("paired", strand, side, "J", seq, start, mask=mask))
    return engine.combine_joining(v, edges, flags, joining)


def _single(query, strand, seq):
    engine = query.align
    v = query.run("single", strand, 0, "V", seq)
    j = []
    if v:
        start = max(0, v[0][1].q1 - engine.window)
        allowed = engine.mask("J", v)
        for _ in range(max(1, engine.retries)):
            j = query.run("single", strand, 0, "J", seq, start, mask=allowed)
            if j:
                break
    else:
        j = query.run("single", strand, 0, "J", seq)
        if j:
            stop = min(len(seq), j[0][1].q0 + engine.window)
            allowed = engine.mask("V", j)
            # The VThenJ return path retains the initial V list. A bounded
            # follow-up search still advances the stream for the next strand.
            for _ in range(engine.retries):
                if query.run("single", strand, 0, "V", seq, end=stop, mask=allowed):
                    break
    return v, j


def _constants(query, phase, lanes, hits):
    for strand, (targets, result) in enumerate(zip(lanes, hits, strict=True)):
        for side, start in query.align.constant_starts(phase, result):
            query.run(phase, strand, side, "C", targets[side], start)


def replay(mates, align, merge, rng):
    """Search V/J on both strands before C, then remap on the same stream.

    mates contains two forward reads. The merge callback is called with the
    original reads and both paired results. It returns a consensus or None.
    A None callback denotes an already merged single target, supplied as
    the sole member of mates. The engine owns orientation and hit filtering.
    """
    query = Query(align, rng)
    paired = ()
    if merge is None:
        (target,) = mates
    else:
        lanes = align.orientations(mates)
        paired = tuple(
            _paired(query, strand, targets) for strand, targets in enumerate(lanes)
        )
        _constants(query, "paired", lanes, paired)
        target = merge(mates, paired)
    position = query.position()
    merged = ()
    if target is not None:
        lanes = align.orientations((target,))
        merged = tuple(_single(query, k, seq) for k, (seq,) in enumerate(lanes))
        _constants(query, "single", lanes, merged)
    return Replay(paired, merged, target, position, tuple(query.calls))
