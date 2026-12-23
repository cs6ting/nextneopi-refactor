"""Recover DNA TCR edges from observed pairs and the active germline panel.

The single and double source rules come from the native dna-single-extend
and dna995 experiments. All coordinates in a Junction refer to its target.
"""
from collections import defaultdict
from dataclasses import replace
from functools import lru_cache

from . import immune_clonotypes as m
from .immune_alignment_seed import alignment_seed_470
from .immune_seed_sampling import Well19937c
from .immune_seeded_alignment import _query_position


def _move(hit, distance):
    return replace(hit, start=hit.start + distance, stop=hit.stop + distance,
                   anchor=None if hit.anchor is None else hit.anchor + distance,
                   positions=tuple((r, q + distance) for r, q in hit.positions))


def _finish(panel, target, left, right, *, added_v=0, added_j=0, sources=1, mate=None):
    """Attach the observed scores, keeping imputed bases out of hit scores."""
    start, end = left.anchor, right.anchor + 3
    if not (0 <= start < end <= len(target.sequence)
            and m._NATIVE_JUNCTION_FLOOR <= end - start <= m._NATIVE_JUNCTION_CEILING):
        return None
    chain = left.segment.chain
    read = m.Read(target.sequence[start:end], target.quality[start:end])
    rank = left.score + right.score, min(left.score, right.score)
    calls = panel._optional_calls(target.sequence, chain, left, right, False)
    return m.Junction(
        chain, read, rank, calls, (left.stop - start, right.start - start), target, start,
        mate=mate, extended_bases=(added_v, added_j),
        imputed_joining_score=(right.segment.name, right.score) if added_j else None,
        joined_partials=sources > 1, source_bundles=sources,
    )


def _pad(panel, read, left="", right=""):
    q = (panel.preset.extension_quality,)
    return m.Read(left + read.sequence + right, q * len(left) + read.quality + q * len(right))


def joined_variable_mate(panel, junction, upstream):
    """Restore an upstream mate when the joined V target proves its placement.

    The exome partial overlap can be one base shorter than the initial mate
    overlap. Require a shared reference path as well as an exact suffix match.
    Reuse paired quality merging. This is not a third independent source.
    """
    v, j = junction.calls["V"], junction.calls["J"]
    target = junction.target
    if upstream is None or target is None or v.start or v.anchor is None:
        return junction
    scoring = panel.read_rules["V"].scoring
    lead = m._align(upstream.sequence, v.segment, scoring=scoring)
    if (lead is None or lead.start or lead.stop != len(upstream.sequence)
            or lead.ref_start >= v.ref_start or lead.ref_stop >= v.ref_stop):
        return junction
    overlap = m._reference_supported_overlap(lead, v, len(upstream.sequence))
    if not panel.preset.minimum_partial_overlap <= overlap <= v.anchor:
        return junction
    shared = upstream.sequence[-overlap:]
    if "N" in shared or len(set(shared)) < 3 or not target.sequence.startswith(shared):
        return junction
    assembled = m._merge_mate_overlap(upstream, target, overlap, panel.preset)
    shift = len(upstream.sequence) - overlap
    full = m._align(assembled.sequence[:v.stop + shift], v.segment, scoring=scoring)
    if (full is None or full.start != 0 or full.stop != v.stop + shift
            or full.ref_start != lead.ref_start or full.ref_stop != v.ref_stop
            or full.anchor != v.anchor + shift):
        return junction
    relocated = _move(j, shift)
    rank = full.score + j.score, min(full.score, j.score)
    return replace(junction, target=assembled, target_offset=full.anchor, rank=rank,
                   calls={**junction.calls, "V": full, "J": relocated})


class ShortEdges:
    """A short exact terminal hit still needs independent evidence on the observed strand."""

    def __init__(self, panel):
        self.panel = panel
        params = dict(panel.preset.external_parameters)
        self.minimum = {kind: int(params[f"align.parameters.{kind.lower()}Parameters.minSumScore"])
                        for kind in "VJ"}
        j_match = panel.read_rules["J"].scoring[0]
        self.j_width = (self.minimum["J"] + j_match - 1) // j_match
        # Same maximum missing V prefix as GermlinePanel._anchor_extension.
        self.v_width = 7
        self.prefix = defaultdict(list)
        self.suffix = defaultdict(list)
        for gene in panel.segments.values():
            if not gene.chain.startswith("TR") or gene.anchor is None:
                continue
            if gene.kind == "V":
                for missing in range(1, self.v_width + 1):
                    left = gene.anchor + missing
                    seed = gene.sequence[left:left + self.v_width]
                    if len(seed) == self.v_width:
                        self.prefix[seed].append((gene, left))
            elif gene.kind == "J":
                for end in range(self.j_width, gene.anchor + 3):
                    self.suffix[gene.sequence[end - self.j_width:end]].append((gene, end))

    def _opposite(self, sequence, chain, kind):
        rule = self.panel.read_rules[kind]
        for gene in self.panel.by_chain.get((chain, kind), ()):
            if gene.anchor is None:
                continue
            lo = max(0, gene.anchor - 16)
            hi = min(len(gene.sequence), gene.anchor + 20)
            if not any(gene.sequence[i:i + 9] in sequence for i in range(lo, hi - 8)):
                continue
            hit = m._align(sequence, gene, scoring=rule.scoring)
            if (hit is not None and hit.anchor is not None and hit.score >= self.minimum[kind]
                    and hit.stop - hit.start >= rule.minimum_length):
                yield hit

    def _candidates(self, read, mate):
        panel = self.panel
        seq = read.sequence
        rule = panel.read_rules["V"]
        for gene, left in self.prefix.get(seq[:self.v_width], ()):
            n = self.v_width
            while n < len(seq) and n + left < len(gene.sequence) and gene.sequence[left + n] == seq[n]:
                n += 1
            if n >= rule.minimum_length:
                continue
            support = n * rule.scoring[0]
            needs_mate = support < self.minimum["V"]
            if needs_mate:
                if (mate is None or len(mate.sequence) < rule.minimum_length
                        or gene.sequence.find(mate.sequence, 0, left) < 0):
                    continue
                support += len(mate.sequence) * rule.scoring[0]
            prefix = gene.sequence[gene.anchor:left]
            for j in self._opposite(seq, gene.chain, "J"):
                if (j.score + support < panel.preset.minimum_alignment_score
                        or j.start < n - panel.preset.vj_overlap_window or j.anchor + 3 > len(seq)):
                    continue
                # The mate contributes to eligibility and competition. Its
                # own projected V score is added once at disjoint export.
                v = m.Hit(gene, n * rule.scoring[0], len(prefix), n + len(prefix), 0, left, left + n)
                call = _finish(panel, _pad(panel, read, left=prefix), v, _move(j, len(prefix)),
                               added_v=len(prefix), mate=mate if needs_mate else None)
                if call is not None:
                    call.rank = support + j.score, min(support, j.score)
                    yield call, "V", n, needs_mate
        rule = panel.read_rules["J"]
        for gene, end in self.suffix.get(seq[-self.j_width:], ()):
            n = self.j_width
            while n < min(len(seq), end) and gene.sequence[end - n - 1] == seq[-n - 1]:
                n += 1
            if n >= rule.minimum_length:
                continue
            suffix = gene.sequence[end:gene.anchor + 3]
            support = n * rule.scoring[0]
            for v in self._opposite(seq, gene.chain, "V"):
                if (v.score + support < panel.preset.minimum_alignment_score
                        or v.stop > len(seq) - n + panel.preset.vj_overlap_window):
                    continue
                j = m.Hit(gene, support, len(seq) - n, len(seq), len(seq) + len(suffix) - 3, end - n, end)
                call = _finish(panel, _pad(panel, read, right=suffix), v, j, added_j=len(suffix))
                if call is not None:
                    yield call, "J", n, False

    def _supported(self, pair, read, call, kind, n):
        sequences = {read.sequence}
        for raw in pair:
            for strand in (raw, raw.reverse()):
                if read.sequence.startswith(strand.sequence):
                    sequences.add(strand.sequence)
        for seq in sequences:
            for gene, hit in self.panel.seeded_validator.variable_on_observed_target(seq):
                if gene.chain != call.chain or gene.anchor is None:
                    continue
                if kind == "J" and _query_position(hit, gene.anchor) == call.target_offset:
                    return True
                if kind == "V" and not hit.q0 and hit.q1 >= n and hit.r0 > gene.anchor:
                    observed = read.sequence[:len(call.read.sequence) - call.extended_bases[0]]
                    if gene.sequence[gene.anchor:hit.r0] + observed == call.read.sequence:
                        return True
        return False

    def _select_tied_variable(self, pair, merged, calls):
        """Use the original pair's seed stream to distinguish identical V prefixes."""
        first = calls[0]
        missing, suffix = first.extended_bases
        if merged is None or len(calls) == 1 or not missing or suffix:
            return first
        if any(call.extended_bases != first.extended_bases or call.target != first.target
               or call.calls["J"] != first.calls["J"] for call in calls[1:]):
            return first
        # The observed bases, excluding imputation, determine seed positions.
        # Both orientations consume the same stream, including intervening J calls.
        rng = Well19937c(alignment_seed_470(*(read.sequence for read in pair)))
        observed = first.target.sequence[missing:]
        for target in (merged, merged.reverse()):
            variable, _ = self.panel.seeded_validator._orientation_hits(target.sequence, rng)
            if target.sequence != observed:
                continue
            compatible = {
                gene for gene, hit in variable
                if gene.chain == first.chain and not hit.q0 and hit.score == first.calls["V"].score
                and hit.q1 == first.calls["V"].stop - missing and gene.anchor is not None
                and hit.r0 == gene.anchor + missing
            }
            supported = [call for call in calls if call.calls["V"].segment in compatible]
            if len(supported) == 1:
                return supported[0]
            break
        return first

    def recover(self, pair, merged):
        if not any(r.sequence[:self.v_width] in self.prefix or r.sequence[-self.j_width:] in self.suffix
                   for x in pair for r in (x, x.reverse())):
            return None
        if merged is None:
            targets = [(r, mate.reverse()) for r, mate in (pair, pair[::-1])]
            targets.extend((r.reverse(), mate) for r, mate in (pair, pair[::-1]))
        else:
            targets = [(merged, None), (merged.reverse(), None)]
        best = {}
        score = -1
        for read, mate in targets:
            for call, kind, n, needs_mate in self._candidates(read, mate):
                if call.rank[0] < score or not (needs_mate or self._supported(pair, read, call, kind, n)):
                    continue
                if call.rank[0] > score:
                    best.clear()
                    score = call.rank[0]
                best.setdefault(call.key, []).append(call)
        if len(best) == 1:
            selected = self._select_tied_variable(pair, merged, next(iter(best.values())))
            return m._recover_extended_mate(self.panel, pair, selected)
        return None


def _terminal_joining(panel, suffix, chain):
    # The best hit may be internal. Do not choose a weaker exact suffix
    # merely because it could be padded into a complete CDR3.
    hits = []
    for gene in panel.by_chain.get((chain, "J"), ()):
        if gene.anchor is None:
            continue
        hit = m._align(suffix, gene, scoring=panel.read_rules["J"].scoring, terminal=True)
        if hit and hit.score >= panel.preset.minimum_extend_j_score:
            hits.append(hit)
    if not hits:
        return None
    score = max(hit.score for hit in hits)
    winners = [hit for hit in hits if hit.score == score]
    if len(winners) != 1:
        return None
    hit = winners[0]
    if hit.stop == len(suffix) and hit.ref_stop < hit.segment.anchor + 3:
        return hit
    return None


def _bridge_candidates(panel, rows):
    overlap = panel.preset.minimum_partial_overlap
    match = panel.read_rules["J"].scoring[0]
    width = (panel.preset.minimum_extend_j_score + match - 1) // match
    suffixes = {
        gene.sequence[end - width:end]
        for gene in panel.segments.values()
        if gene.kind == "J" and gene.chain.startswith("TR") and gene.anchor is not None
        for end in range(width, gene.anchor + 3)
    }
    index = defaultdict(list)
    merged_targets = []
    for source, pair, merged in rows:
        if merged is not None:
            for read in (merged, merged.reverse()):
                if read.sequence[-width:] in suffixes:
                    merged_targets.append((source, read))
            continue
        for a, b in (pair, pair[::-1]):
            last = b.reverse()
            if len(last.sequence) >= overlap:
                index[last.sequence[:overlap]].append((source, a, last))
    for right, middle in merged_targets:
        target = middle.sequence
        for start in range(overlap, len(target) - overlap + 1):
            for left, first, last in index.get(target[start:start + overlap], ()):
                if left == right or not target.startswith(last.sequence, start):
                    continue
                for k in range(min(start, len(first.sequence)), overlap - 1, -1):
                    if first.sequence.endswith(target[:k]):
                        yield left, right, first, last, middle, start, len(first.sequence) - k
                        break


def _merge_bridge(panel, first, last, middle, start, shift, variable, joining):
    seq = first.sequence[:shift] + middle.sequence
    quality = list(first.quality[:shift] + middle.quality)
    for offset, phred in ((shift, first.quality[shift:]), (start + shift, last.quality)):
        for i, q in enumerate(phred, offset):
            quality[i] = min(q + quality[i], panel.preset.max_partial_quality)
    suffix = joining.segment.sequence[joining.ref_stop:joining.segment.anchor + 3]
    target = _pad(panel, m.Read(seq, tuple(quality)), right=suffix)
    v = _move(variable, shift)
    # The V alignment on the merged middle read certifies the boundary,
    # but the observed prefix on the other source contributes to its score.
    full = m._align(seq, v.segment, scoring=panel.read_rules["V"].scoring)
    if (full is not None and full.anchor == v.anchor and full.stop == v.stop
            and full.ref_stop == v.ref_stop and full.score > v.score):
        v = full
    j = replace(_move(joining, v.stop), anchor=len(target.sequence) - 3)
    return _finish(panel, target, v, j, added_j=len(suffix), sources=2)


def bridges(panel, rows):
    """Join a truncated V to a second pair spanning the same V end, once per source."""
    @lru_cache(maxsize=32768)
    def variables(sequence):
        groups = panel._groups_for(sequence, paired=False)
        hits = [hit for chain, kind in groups.candidates if kind == "V" and chain.startswith("TR")
                for hit in groups.get((chain, kind)) if hit.anchor is not None]
        best = max((hit.score for hit in hits), default=0)
        return tuple(hit for hit in hits if hit.score == best >= panel.preset.minimum_alignment_score)

    alternatives = defaultdict(dict)
    for left, right, first, last, middle, start, shift in _bridge_candidates(panel, rows):
        for v in variables(first.sequence):
            boundary = dict(v.segment.points).get("VEnd")
            if boundary is None or v.stop != len(first.sequence) or v.anchor < shift:
                continue
            for w in variables(middle.sequence):
                if (v.segment != w.segment or not v.ref_stop < boundary <= w.ref_stop
                        or w.anchor != v.anchor - shift or start <= w.stop):
                    continue
                j = _terminal_joining(panel, middle.sequence[w.stop:], w.segment.chain)
                if j is not None:
                    call = _merge_bridge(panel, first, last, middle, start, shift, w, j)
                    if call is not None:
                        alternatives[left, right][call.key] = call
    used = set()
    for (left, right), calls in sorted(alternatives.items()):
        if left not in used and right not in used and len(calls) == 1:
            used.update((left, right))
            yield left, right, next(iter(calls.values()))
