"""Standalone RNA cluster audit. Inputs are the current count assembly records.

The ordered policy selects a single shortest edit path before scoring and
checking the N region. The optional other modes support isolated comparisons.
This module does not open files.
"""

from collections import Counter
from contextlib import contextmanager
from functools import lru_cache
from struct import pack, unpack
from types import FunctionType, SimpleNamespace

from scipy.special import gammainc


class MeanQuality:
    """Accumulate one quality vector per observation, independently of support."""

    def __init__(self, length):
        self.sums = [0] * length
        self.n = 0
        self.sources = 0

    def add(self, qualities, sources=1):
        if len(qualities) != len(self.sums):
            raise ValueError("Inconsistent alignment quality length")
        for i, v in enumerate(qualities):
            self.sums[i] += v
        self.n += 1
        self.sources += sources

    def mean(self):
        if not self.n:
            raise ValueError("No observations")
        return bytes((v + self.n // 2) // self.n for v in self.sums)


@lru_cache(maxsize=128)
def error(q):
    return unpack("f", pack("f", 10.0 ** (-0.1 * q)))[0]


def probability(quality, op, index, parameters):
    if op == "I":
        if not 0 <= index <= len(quality):
            raise ValueError("Out-of-range insertion")
        q = min(quality[max(0, index - 1) : index + 1])
    else:
        q = quality[index]
    background = (
        parameters.cluster_substitution_rate
        if op == "X"
        else parameters.cluster_indel_rate
    )
    return background + error(q)


def allowed(quality, edits, parent, child, parameters):
    mean = parent
    for op, index in edits:
        mean *= probability(quality, op, index, parameters)
    return bool(gammainc(child + 1, mean) > parameters.cluster_correction_power)


def scripts(a, b, limit=2):
    """Enumerate shortest edit paths for substitutions and one-base gaps."""

    def walk(i, j, left, steps):
        if abs(len(a) - i - len(b) + j) > left:
            return
        if left == 0:
            if a[i:] == b[j:]:
                yield steps
            return
        while True:
            if i < len(a):
                yield from walk(i + 1, j, left - 1, (*steps, ("D", i)))
            if j < len(b):
                yield from walk(i, j + 1, left - 1, (*steps, ("I", i)))
            if i == len(a) or j == len(b):
                break
            if a[i] != b[j]:
                yield from walk(i + 1, j + 1, left - 1, (*steps, ("X", i)))
                break
            i, j = i + 1, j + 1

    for depth in range(max(1, abs(len(a) - len(b))), limit + 1):
        paths = list(walk(0, 0, depth, ()))
        if paths:
            return paths
    return []


def priority(path):
    """The nucleotide tree enumerates combinations before positions."""
    return (
        len(path),
        tuple("XDI".index(op) for op, _ in path),
        tuple(pos for _, pos in path),
    )


def filter_for(engine, mode="ordered"):
    """Keep the existing neighbor traversal isolated, replacing the edge predicate and its pruning bound."""
    if mode not in ("ordered", "any", "first", "last"):
        raise ValueError("Unknown clustering path policy")
    counts = Counter()

    def check(a, b, head, tail, preset):
        n, m = engine._cluster_size(head, preset), engine._cluster_size(tail, preset)
        if n <= m:
            return False
        lo, hi = head.n_regions.most_common(1)[0][0]
        candidates = scripts(a, b)
        if mode == "ordered" and candidates:
            counts["multiple_paths"] += len(candidates) > 1
            candidates = [min(candidates, key=priority)]
        paths = [
            path
            for path in candidates
            if sum(lo <= i <= hi for _, i in path) <= preset.cluster_n_mutations
        ]
        if not paths:
            return False
        results = [allowed(head.quality, path, n, m, preset) for path in paths]
        counts["pairs"] += 1
        counts["nonunique"] += len(paths) > 1
        counts["different_verdict"] += len(set(results)) > 1
        counts["any"] += any(results)
        if mode == "first":
            return results[0]
        if mode == "last":
            return results[-1]
        return any(results)

    def budget(head, preset):
        peak = error(min(head.quality)) + max(
            preset.cluster_substitution_rate, preset.cluster_indel_rate
        )
        n = engine._cluster_size(head, preset)
        for edits in (1, 2):
            if gammainc(2, n * peak**edits) <= preset.cluster_correction_power:
                return edits - 1
        return 2

    original = engine._cluster_corrections
    scope = dict(original.__globals__, _can_cluster=check, _poisson_edit_budget=budget)
    run = FunctionType(
        original.__code__,
        scope,
        original.__name__,
        original.__defaults__,
        original.__closure__,
    )
    run.__kwdefaults__ = original.__kwdefaults__
    return run, counts


def assembly_for(c, mode="ordered"):
    """Get a local copy of the autonomous count function and an aggregate log.

    Preserve the engine's existing observation, rescue, minimum-quality and
    sequence filters. Supply the second quality vector only at clustering.
    """
    engine = c.m
    cluster, stats = filter_for(engine, mode)

    class WeightedClone(c._CountClone):
        def observe(self, quality, region, bundles, sequence, corrected=None):
            if not self.count:
                self.mean_q = MeanQuality(len(sequence))
            self.mean_q.add(quality, bundles)
            super().observe(quality, region, bundles, sequence, corrected)
            stats["records"] += 1
            stats["sources"] += bundles
            stats["corrected_records"] += corrected is not None

    def prune(clones, preset, *, merge_counts, stats=None):
        if merge_counts or not preset.poisson_clustering:
            raise ValueError("Expected RNA Poisson clustering without count transfers")
        audit["chains"] += 1
        audit["before"] += len(clones)
        for cl in clones.values():
            if cl.source_count != cl.mean_q.sources:
                raise ValueError("Inconsistent observation weights")
            cl.quality = cl.mean_q.mean()
            audit["before_reads"] += cl.source_count
        cluster(clones, preset, merge_counts=False, stats=stats)
        audit["kept"] += len(clones)
        audit["kept_reads"] += sum(cl.source_count for cl in clones.values())

    original = c.assemble
    audit = stats
    module = SimpleNamespace(**vars(engine))
    module._cluster_corrections = prune
    namespace = dict(original.__globals__, _CountClone=WeightedClone, m=module)
    run = FunctionType(
        original.__code__,
        namespace,
        original.__name__,
        original.__defaults__,
        original.__closure__,
    )
    run.__kwdefaults__ = original.__kwdefaults__
    return run, audit


@contextmanager
def applied(c, mode="ordered"):
    """Install only around one isolated q.run or check.run worker invocation."""
    old = c.assemble
    c.assemble, stats = assembly_for(c, mode)
    try:
        yield stats
    finally:
        c.assemble = old
