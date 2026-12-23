"""Experimental RNA alignment review on the native checkpoint, before pairing.

The input rows follow immune_alignment_counts. Evidence at each read ID is
derived from the same original pair. Do not use this pass for DNA. Search
windows and short-overlap floors are candidates, not official preset values.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass

from . import immune_clonotypes as m


class EdgeJoining:
    def __init__(self, panel):
        self.seeds = defaultdict(list)
        self.preset = panel.preset
        self.scoring = panel.read_rules["J"].scoring
        for (_, kind), segments in panel.by_chain.items():
            if kind != "J":
                continue
            for seg in segments:
                if seg.anchor is None:
                    continue
                for offset in (0, 8, 16):
                    start = seg.anchor + offset
                    seed = seg.sequence[start : start + 8]
                    if len(seed) == 8:
                        self.seeds[seed].append((offset, seg))

    def on_target(self, idx, read, *, extended=False):
        seq = read.sequence
        candidates = {}
        for pos in range(min(112 if extended else 74, len(seq) - 7)):
            for offset, seg in self.seeds.get(seq[pos : pos + 8], ()):
                if 0 <= pos - offset <= (96 if extended else seg.anchor + 5):
                    candidates[seg.name] = seg
        best = None
        for seg in candidates.values():
            hit = m._align(seq if extended else seq[:95], seg, scoring=self.scoring)
            if hit is None or hit.score < 100 or hit.anchor is None:
                continue
            if hit.anchor + 3 > len(seq):
                continue
            if best is None or hit.score > best.score:
                best = hit
        if best is None or (not extended and best.start >= 5):
            return None
        return (
            idx,
            best.segment.chain,
            "J",
            seq,
            bytes(read.quality),
            best.start,
            best.segment.name,
            best.anchor + 3,
            best.score,
        )

    def pair(self, idx, reads):
        return max(
            (
                row
                for read in reads
                for target in (read, read.reverse())
                if (row := self.on_target(idx, target)) is not None
            ),
            key=lambda row: row[-1],
            default=None,
        )

    def alternate(self, idx, reads):
        """Check alternate targets when the primary partial screen found nothing.

        Call only for originally eligible pairs without filtered prior partials,
        after excluding direct, accepted partial and early-J candidates.
        """
        hit = max(
            (
                r
                for x in reads
                for s in (x, x.reverse())
                if (r := self.on_target(idx, s, extended=True)) is not None
            ),
            key=lambda row: row[-1],
            default=None,
        )
        if hit is None:
            return None
        merged = m._merge_mates(*reads, self.preset)
        if merged is None:
            return hit
        return max(
            (
                r
                for s in (merged, merged.reverse())
                if (r := self.on_target(idx, s, extended=True)) is not None
            ),
            key=lambda row: row[-1],
            default=hit,
        )


def resolve_overlap(raw_side, retained_side):
    """Only let the anchor on the opposite side be lost after merging."""
    if raw_side in (1, 3) and retained_side == "J":
        return "mergedJ"
    if raw_side in (0, 2) and retained_side == "V":
        return "mergedV"
    return None


def review_projection(row, original, local, upstream_v, projected_v, upstream, preset):
    """Check the validity of a promotion from one endpoint to direct evidence."""
    idx, chain, seq, *_ = row
    key, ch, side, target, _quality, _edge, _gene, anchor, _score = original
    if idx != key or ch != chain or not upstream or not local:
        return None
    if side == "J":
        if upstream_v or projected_v:
            return None
        if anchor >= len(seq) and target[anchor - len(seq) : anchor] == seq:
            return "keepJ"
        return None
    if side != "V":
        raise ValueError("Unsupported partial alignment")
    _, _, begin, end, _, _, j_end = local[0]
    if j_end is None or target[anchor:j_end] != seq:
        return None
    # A short read-end rescue applies to clipped, not full internal, J hits.
    tolerance = preset.alignment_boundary_tolerance
    if (
        len(target) - end <= tolerance
        and end - begin <= preset.read_hits[2].minimum_length + tolerance
    ):
        return None
    return "conflict"


@dataclass(frozen=True, slots=True)
class PairEvidence:
    """Independent evidence for evaluating a full call or an incomplete pair."""

    original: tuple | None = None
    projected: tuple | None = None
    upstream: bool = False
    consensus: tuple | None = None
    layout: tuple | None = None
    fallback_j: tuple | None = None


def _review_full(row, evidence, preset):
    idx, chain, sequence, *_ = row
    if evidence.consensus:
        raw_end, kind, partial = evidence.consensus
        action = resolve_overlap(raw_end, kind)
        if action:
            if partial[:3] != (idx, chain, kind):
                raise ValueError("Mismatched consensus")
            return action, partial
    if evidence.original and evidence.projected:
        local, up, projected, _ = evidence.projected
        action = review_projection(
            row, evidence.original, local, up, projected, evidence.upstream, preset
        )
        if action:
            return action, evidence.original if action == "keepJ" else None
    if evidence.layout and evidence.fallback_j:
        slots, overlap = evidence.layout
        fallback = evidence.fallback_j
        if (
            overlap
            and len(slots) == 1
            and slots[0][0] in (1, 3)
            and slots[0][3]
            and fallback[:3] == (idx, chain, "J")
            and fallback[7] >= len(sequence)
            and fallback[3].startswith(sequence, fallback[7] - len(sequence))
        ):
            return "reverseJ", fallback
    return "keep", row


def choose_recovery(observed, alternatives, preset):
    """Resolve equal-score V placements deterministically on the same target."""
    score, orientation, v_score, _, row = observed
    if score < preset.minimum_alignment_score:
        return None
    tied = [r for sc, _, r in alternatives if sc == v_score]
    if any(r[:2] != row[:2] for r in tied):
        raise ValueError("Mixed sources or chains in tied V candidates")
    if orientation not in (0, 2, 4, 5) and len({len(r[2]) for r in tied}) < 2:
        return None
    return min(tied, key=lambda r: r[5][0][1]) if tied else row


def supported_bridge(part, match):
    """Recover a partial J when the V-bearing mate spans its upstream edge."""
    length, _, overhang, full, mismatches, offset = match
    if part[2] != "J" or full[:2] != part[:2]:
        raise ValueError("Invalid J bridge")
    if offset > 0 or length + overhang < 7 or (mismatches and length < 8):
        return None
    return full


def refine(
    inputs, preset, *, evidence, bridges, unassigned, alternatives, supplemental
):
    """Apply each decision once. Never recycle a rejected call as a new read."""
    direct, parts, extensions, genes = inputs
    full = []
    partial = []
    seen = set()
    stats = Counter()

    def add(row, kind):
        if row is None:
            return
        i = row[0]
        if i in seen:
            raise ValueError("Duplicate input read")
        if len(row) not in (7, 9):
            raise ValueError("Unsupported alignment record")
        seq, quality = row[2:4] if len(row) == 7 else row[3:5]
        if len(seq) != len(quality):
            raise ValueError("Invalid quality length")
        seen.add(i)
        (full if len(row) == 7 else partial).append(row)
        stats[kind] += 1

    occupied = {r[0] for r in direct + parts}
    if len(occupied) != len(direct) + len(parts):
        raise ValueError("Overlapping initial evidence")
    for row in direct:
        key = row[0]
        reason, result = _review_full(row, evidence(key), preset)
        if result is None:
            stats[reason] += 1
        else:
            add(result, reason)
    for row in parts:
        idx = row[0]
        promoted = supported_bridge(row, bridges[idx]) if idx in bridges else None
        add(promoted or row, "promoted" if promoted else "partial")
    for idx, observed in unassigned.items():
        if idx in occupied:
            continue
        call = choose_recovery(observed, alternatives.get(idx, ()), preset)
        if call is not None:
            if call[0] != idx:
                raise ValueError("Mismatched recovered call")
            add(call, "recovered")
    for row in supplemental:
        if row[0] in occupied:
            continue
        if row[0] in seen:
            stats["already_recovered"] += 1
            continue
        if len(row) != 9:
            raise ValueError("Expected a supplemental partial")
        add(row, "added_partial")
    called = {r[0] for r in full}
    # Extension-only reads may have no initial partial. Preserve them.
    pending = [r for r in extensions if r[0] not in called]
    return (sorted(full, key=lambda r: r[0]), sorted(partial), pending, genes), dict(
        stats
    )


def constrain_mates(inputs, observations, preset):
    """Require same-chain upstream evidence and use V names for pairing."""
    direct, parts, extensions, prior = inputs
    genes = dict(prior or {})
    keep = []
    for row in parts:
        i, ch, side, _, _, _, gene, _, _ = row
        origin, hits = observations.get(i, (None, ()))
        if side == "V" or (side == "J" and origin == 2):
            names = {name for name, _, chain in hits if chain == ch}
            if side == "V":
                names.add(gene)
            elif (
                not names
                and hits
                and hits[0][1] >= preset.minimum_alignment_score
                and hits[0][2] != ch
            ):
                continue
            if names:
                genes[i,] = frozenset(names)
        keep.append(row)
    return direct, keep, extensions, genes


def review_partial_boundaries(inputs, observations, local_hits, preset):
    """Check the selected target before allowing it to pair.

    Origin 0 means we actually rechecked the V target. For J targets the two
    lists are forward and reverse-merged seed searches on this same sequence,
    restricted to the J chain. A V that begins at zero without a mapped anchor
    cannot justify a join if it extends too far into J. When it ends before J,
    require both searches to agree before rejecting the fragment.
    """
    direct, parts, extensions, genes = inputs

    def conflicts(hits, edge):
        if not hits:
            return False
        _, _, start, end, anchor = hits[0]
        return (
            anchor is None
            and start == 0
            and (end <= edge or end - edge > preset.vj_overlap_window)
        )

    def supported(row):
        idx, _, side, _, _, edge, *_ = row
        if side == "V":
            origin, hits = observations.get(idx, (None, ()))
            return origin != 0 or bool(hits)
        if side != "J":
            raise ValueError("Unknown partial fragment side")
        forward, reverse = local_hits.get(idx, ((), ()))
        return not (
            conflicts(forward, edge)
            and (forward[0][3] > edge or conflicts(reverse, edge))
        )

    return direct, [row for row in parts if supported(row)], extensions, genes


def peer_anchors(parts, mates, panel):
    """Only align an extra mate when its own J anchor was mapped.

    A C-only hit can occur far downstream and is insufficient to project a
    mate onto a joined target. Coordinates use the alignment export layout.
    """
    lengths = {
        (seg.chain, seg.name): len(seg.sequence) - seg.anchor - 3
        for (_, kind), values in panel.by_chain.items()
        if kind == "J"
        for seg in values
        if seg.anchor is not None
    }

    def points(start, anchor, end):
        return (None,) * 16 + (start, None, anchor, end)

    peers = {}
    for i, ch, side, seq, _, edge, gene, anchor, _ in parts:
        if side == "J":
            length = lengths.get((ch, gene))
            end = (
                anchor + length
                if length is not None and anchor + length <= len(seq)
                else None
            )
            peers[i, side, seq] = points(edge, anchor, end)
        elif i in mates:
            sequence, (start, ja, end) = mates[i]
            if ja is not None:
                peers[i, side, seq] = [(sequence, points(start, ja, end))]
    return peers


def project_v_overlap(part, reads, hits, preset, align_v):
    """Check a short paired overlap using two ungapped hits to one V allele.

    Require agreement on the observed bases and on the anchor after re-alignment.
    This recovery is restricted to overlaps below the ordinary merge threshold.
    """
    i, chain, side, seq, qual, edge, j_name, ja, _ = part
    if side != "J" or not 0 <= edge < ja <= len(seq) or len(qual) != len(seq):
        raise ValueError("Expected a valid J fragment")
    right = m.Read(seq, tuple(qual))
    other = next(m._disjoint_mates(right, reads), None)
    if not other or not other[1]:
        return None
    left = other[0]
    edge_limit = edge + preset.vj_overlap_window
    outcomes = []
    for name, score, ch in hits:
        if ch != chain or score < preset.minimum_alignment_score:
            continue
        a = align_v(left.sequence, ch, name)
        if (
            a is None
            or a.stop != len(left.sequence)
            or a.score < preset.minimum_alignment_score
            or a.anchor is None
        ):
            continue
        b = align_v(seq[:edge_limit], ch, name)
        if b is None or b.start != 0:
            continue
        overlap = a.ref_stop - b.ref_start
        if not 3 <= overlap < preset.minimum_mate_overlap or b.stop < overlap:
            continue
        if any(h.ref_stop - h.ref_start != h.stop - h.start for h in (a, b)):
            continue
        if left.sequence[-overlap:] != seq[:overlap]:
            continue
        shift = len(left.sequence) - overlap
        if a.anchor >= shift or a.stop > shift + edge_limit:
            continue
        length = shift + ja - a.anchor
        if not m._NATIVE_JUNCTION_FLOOR <= length <= m._NATIVE_JUNCTION_CEILING:
            continue
        target = m._merge_mate_overlap(left, right, overlap, preset)
        check = align_v(target.sequence[: shift + edge_limit], ch, name)
        if check is None or check.anchor != a.anchor or check.stop != shift + b.stop:
            continue
        span = slice(a.anchor, shift + ja)
        row = (
            i,
            ch,
            target.sequence[span],
            bytes(target.quality[span]),
            (check.stop - a.anchor, shift + edge - a.anchor),
            (("V", name), ("J", j_name)),
            False,
        )
        outcomes.append((check.score, overlap, row))
    if len({x[2][2] for x in outcomes}) != 1:
        return None
    return min(outcomes, key=lambda x: (-x[0], x[2][5]))


def apply_v_overlaps(inputs, placements):
    """Use each supported paired target once, before inter-read assembly."""
    d, parts, extensions, genes = inputs
    pending = {r[0] for r in extensions}
    chosen = {}
    keep = []
    for row in parts:
        i = row[0]
        if i not in placements or i in pending:
            keep.append(row)
            continue
        _, _, full = placements[i]
        if (
            row[2] != "J"
            or full[:2] != row[:2]
            or i in chosen
            or len(full[2]) != len(full[3])
            or full[5][1] != ("J", row[6])
        ):
            raise ValueError("Inconsistent paired V projection")
        chosen[i] = full
    if placements.keys() - chosen.keys() - pending or set(chosen).intersection(
        r[0] for r in d
    ):
        raise ValueError("Missing or previously assigned projected source")
    return (
        sorted(d + list(chosen.values()), key=lambda r: r[0]),
        keep,
        extensions,
        genes,
    )


def restore_partial_target(row, reads, preset):
    """Preserve both ends of a partial when the original pair can be merged.

    Coordinates are relative to the target sequence. A mate extending to the
    left changes both the junction edge and the anchor by the same amount.
    A fully merged target must not contribute a second, independent mate.
    """
    idx, chain, side, seq, quality, edge, gene, anchor, score = row
    if len(reads) != 2 or side not in ("V", "J") or len(seq) != len(quality):
        raise ValueError("Expected a V or J fragment and its two source reads")
    target = m.Read(seq, tuple(quality))
    support = next(m._disjoint_mates(target, reads), None)
    if not support:
        return row
    mate, upstream = support
    first, second = (mate, target) if upstream else (target, mate)
    merged = m._merge_mates(first, second.reverse(), preset)
    if merged is None:
        return row
    length = len(merged.sequence)
    shift = length - len(seq) if upstream else 0
    if not (0 <= edge + shift <= length and 0 <= anchor + shift <= length):
        return row
    return (
        idx,
        chain,
        side,
        merged.sequence,
        bytes(merged.quality),
        edge + shift,
        gene,
        anchor + shift,
        score,
    )


def restore_partial_pairs(inputs, reads, mates, preset):
    """Restore selected targets once, preserving the original fragment order."""
    direct, parts, ext, genes = inputs
    pending = {row[0]: row for row in parts}
    if len(pending) != len(parts):
        raise ValueError("Multiple primary partials for a source")
    restored = {}
    for idx, pair in reads:
        row = pending.pop(idx)
        new = restore_partial_target(row, pair, preset)
        if new != row:
            restored[idx] = new
    new_parts = [restored.get(row[0], row) for row in parts]
    remaining = {i: x for i, x in mates.items() if i not in restored}
    return (direct, new_parts, ext, genes), remaining, len(restored)
