"""Opt-in second pass over native RNA evidence, before partial assembly.

The auxiliary search uses an alternate seed order. Its hits are on the
observed target, not proof that the sequencer produced a reverse merge.
Score floors here are experimental. This pass is not enabled for DNA.
"""

from collections import Counter
from dataclasses import dataclass

from .immune_clonotypes import _NATIVE_JUNCTION_CEILING, _NATIVE_JUNCTION_FLOOR


@dataclass(frozen=True, slots=True)
class Review:
    # A fallback contains a single supported end on the original target.
    fallback: tuple | None = None
    alternate_v: tuple | None = None
    upstream_v: bool = False
    local_v: bool = False


def check_direct(v_features, j_features, weak_j, preset):
    """Choose a remaining supported end. Avoid cascading two demotions."""
    if j_features is None:
        return Review()
    v_missing = False
    if v_features is not None:
        _, valid, _, _, other, start, ref_start, *_ = v_features
        v_missing = (
            not valid
            and not other
            and min(start, ref_start) > preset.alignment_boundary_tolerance
        )
    j_missing = weak_j is not None and not j_features[1] and weak_j[1] < 60
    if v_missing and j_missing:
        return Review()
    if v_missing:
        return Review(fallback=v_features[-2])
    if j_missing:
        return Review(fallback=weak_j[0])
    return Review()


def _restore(row, support, preset):
    idx, chain, side, seq, qual, edge, j_gene, end, score = row
    if side != "J" or support.alternate_v is None:
        return None
    v_chain, v_gene, v_score, left, right, _, _, start = support.alternate_v
    # Require stronger support when a local alternative competes for V.
    minimum = 75 if support.upstream_v else 125 if support.local_v else 100
    if (
        v_chain != chain
        or start is None
        or v_score < minimum
        or score + v_score < preset.minimum_alignment_score
    ):
        return None
    if not (
        left == 0
        and 0 <= start < right <= edge + preset.vj_overlap_window
        and start < edge < end <= len(seq) == len(qual)
        and right <= end
    ):
        return None
    if not _NATIVE_JUNCTION_FLOOR <= end - start <= _NATIVE_JUNCTION_CEILING:
        return None
    return (
        idx,
        chain,
        seq[start:end],
        qual[start:end],
        (right - start, edge - start),
        (("V", v_gene), ("J", j_gene)),
        False,
    )


def review_evidence(inputs, reviews, preset):
    """Move each affected read at most once and remove obsolete extensions."""
    direct, partial, extensions, genes = inputs
    full, parts = [], []
    moved = set()
    restored = set()
    stats = Counter()
    for row in direct:
        idx, chain, seq, _, _, _, terminal = row
        support = reviews.get(idx)
        fallback = support.fallback if support else None
        # A terminal J rescue supports J only. It cannot validate the V end.
        if fallback is None or (terminal and fallback[2] == "V"):
            full.append(row)
            continue
        key, ch, side, target, quality, _, _, anchor, _ = fallback
        start = anchor if side == "V" else anchor - len(seq)
        if (
            key != idx
            or ch != chain
            or side not in ("V", "J")
            or start < 0
            or len(target) != len(quality)
            or not target.startswith(seq, start)
        ):
            full.append(row)
            continue
        if idx in moved:
            raise ValueError("Repeated direct read")
        moved.add(idx)
        parts.append(fallback)
        stats["partial_" + side] += 1
    for row in partial:
        idx = row[0]
        if idx in moved or idx in restored:
            raise ValueError("Conflicting evidence for a moved read")
        support = reviews.get(idx)
        result = _restore(row, support, preset) if support else None
        if result is None:
            parts.append(row)
        else:
            restored.add(idx)
            full.append(result)
            stats["recovered"] += 1
    if restored.intersection(r[0] for r in direct):
        raise ValueError("Restored read already has a direct call")
    return (
        sorted(full, key=lambda r: r[0]),
        sorted(parts),
        [r for r in extensions if r[0] not in restored],
        genes,
    ), dict(stats)
