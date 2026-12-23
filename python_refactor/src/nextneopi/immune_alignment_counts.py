"""Experimental clone counts from an alignment or partial-assembly export.

Track original read IDs across the declared partial assembly boundary. Does not export contig annotations.
"""

import csv
import re
from collections import defaultdict, deque
from dataclasses import replace
from functools import lru_cache

from . import immune_clonotypes as m
from .immune_extend_isolate import MISSING, _qualities, extend_alignment
from .immune_source_order import restore_order


def loses_anchor(raw, point):
    """Approximate V/J remapping when a gap exceeds maxAdjacentIndels=2.

    Score fragments separated by a long indel using the input's linear
    penalties. This approximates re-alignment, it is not a full realigner.
    """
    fields = raw.split("|")
    if len(fields) < 6:
        return False
    ref, stop, _, at, end = map(int, fields[:5])
    ops = []
    for kind, coord in re.findall(r"([DIS])[A-Z]?(\d+)", fields[5]):
        pos = int(coord)
        if (
            ops
            and kind in "DI"
            and ops[-1][0] == kind
            and ops[-1][1] + (kind == "D") * ops[-1][2] == pos
        ):
            ops[-1][2] += 1
        else:
            ops.append([kind, pos, 1])
    if not any(length > 2 for _, _, length in ops):
        return False
    chunks = []
    start, score = at, 0
    for kind, pos, length in ops:
        score += 5 * (pos - ref)
        at += pos - ref
        step = 0 if kind == "D" else length
        if length > 2:
            chunks.append((score, start, at))
            start, score = at + step, 0
        else:
            score -= length * (11 if kind == "S" else 21)
        at += step
        ref = pos + (0 if kind == "I" else length)
    chunks.append((score + (stop - ref) * 5, start, end))
    _, low, high = max(chunks)
    return not low <= point <= high


def read_alignment_rows(rows, p, genes, breaks, *, groups=None, peers=None):
    direct = []
    partial = []
    extension = []
    seen = set()
    n = 0
    for r in rows:
        n += 1
        bundle = tuple(map(int, r["readId"].split(",")))
        if groups is None and len(bundle) != 1:
            raise ValueError("Grouped read IDs require a partial assembly input stage")
        if not seen.isdisjoint(bundle) or len(bundle) != len(set(bundle)):
            raise ValueError("Repeated read ID in alignment export")
        seen.update(bundle)
        i = bundle[0]
        if groups is not None and len(bundle) > 1:
            groups[i] = bundle
        ch = r["topChains"]
        z = extend_alignment(r, p) if r["nSeqCDR3"] == MISSING else r

        def names(g, row=z):
            return row["all" + g + "HitsWithScore"].split("(")[0]

        ss = z["targetSequences"].split(",")
        qq = _qualities(ss, z["targetQualities"])
        pts = [
            [int(q) if q else None for q in pt.split(":")]
            for pt in z["refPoints"].split(",")
        ]
        gs = tuple((g, names(g)) for g in "VJ" if names(g))
        if z["nSeqCDR3"] != MISSING:
            for s, q, t in zip(ss, qq, pts, strict=True):
                a, b = t[9], t[18]
                if a is None or b is None or s[a:b] != z["nSeqCDR3"]:
                    continue
                rec = (
                    i,
                    ch,
                    s[a:b],
                    bytes(ord(c) - 33 for c in q[a:b]),
                    (
                        (a if t[11] is None else t[11]) - a,
                        (b if t[16] is None else t[16]) - a,
                    ),
                    gs,
                    False,
                )
                (direct if z is r else extension).append(rec)
                break
            else:
                raise ValueError("CDR3 not covered in any target")
            if z is r:
                continue
        # For a potential extension, assemble on the unextended input first.
        if z is not r:
            z = r
            ss = r["targetSequences"].split(",")
            qq = _qualities(ss, r["targetQualities"])
            pts = [
                [int(q) if q else None for q in pt.split(":")]
                for pt in r["refPoints"].split(",")
            ]
        genes[i,] = frozenset(
            x.split("(")[0] for x in r["allVHitsWithScore"].split(",") if x
        )
        for index, point in enumerate(pts):
            for kind, coord in (("V", 9), ("J", 18)):
                if point[coord] is None:
                    continue
                spans = r["all" + kind + "Alignments"].split(";")[0].split(",")
                if index < len(spans) and loses_anchor(spans[index], point[coord]):
                    breaks.add(((i,), kind))
        for side, anchor, edge, opposite in [("V", 9, 11, 16), ("J", 18, 16, 11)]:
            if any(
                t[anchor] is not None
                and t[edge] is not None
                and t[opposite] is not None
                and t[11] <= t[16]
                for t in pts
            ):
                continue
            for index, (s, q, t) in enumerate(zip(ss, qq, pts, strict=True)):
                if t[anchor] is not None and t[edge] is not None:
                    if peers is not None:
                        if side == "V" and len(ss) > 1:
                            peers[i, side, s] = [
                                (seq, pt)
                                for j, (seq, pt) in enumerate(zip(ss, pts, strict=True))
                                if j != index
                            ]
                        elif side == "J":
                            peers[i, side, s] = t
                    partial.append(
                        (
                            i,
                            ch,
                            side,
                            s,
                            bytes(ord(c) - 33 for c in q),
                            t[edge],
                            names(side, r),
                            t[anchor],
                            0,
                        )
                    )

    return direct, partial, extension, n


def d_locator(jar, preset):
    try:
        import parasail
    except ImportError:
        parasail = None

    refs = defaultdict(list)
    for _, segment in m._reference_segments(jar, m.load_clonotype_preset(preset)):
        if segment.kind == "D":
            refs[segment.chain].append(segment)
    matrix = parasail.matrix_create("ACGTN", 5, -11) if parasail else None

    @lru_cache(maxsize=50000)
    def locate(chain, seq):
        if len(seq) < 5 or chain not in refs:
            return 0, 0
        best = None
        if parasail is None:
            for segment in refs[chain]:
                hit = m._align(seq, segment, scoring=(5, -11, -21, None))
                if (
                    hit is not None
                    and hit.score >= 25
                    and (best is None or hit.score > best.score)
                ):
                    best = hit
            return (0, 0) if best is None else (best.start, best.stop)
        for ref in refs[chain]:
            hit = parasail.sw_trace_striped_16(seq, ref.sequence, 21, 21, matrix)
            if hit.score >= 25 and (best is None or hit.score > best.score):
                best = hit
        if best is None:
            return 0, 0
        stop = best.end_query + 1
        return stop - len(best.traceback.query.replace("-", "")), stop

    return locate


def supports_n(chain, target, edge, tail, right_edge, overlap, locate):
    """Check coverage of non-template bases after subtracting the D hit."""
    span = tail + right_edge - overlap
    if span < 0:
        return True
    start, end = locate(chain, target[edge : edge + span])
    lo, hi = max(0, tail - overlap), min(tail, span)
    if hi < lo:
        return False
    shared = hi - lo - max(0, min(hi, end) - max(lo, start))
    total = span - (end - start)
    if total == 0:
        # A fully templated junction requires the overlap to cover both boundaries.
        return overlap > max(tail, right_edge)
    return shared >= min(7, total) and shared >= 0.65 * total


def mate_compatible(peers, jpoints, v, j, overlap):
    """Validate an extra J or C mate anchored on the assembled fragment."""
    target = v + j[overlap:]
    for seq, points in peers:
        idx = next(
            (
                i
                for i in (18, 19, 16)
                if points[i] is not None and jpoints[i] is not None
            ),
            None,
        )
        if idx is None:
            continue
        shift = len(v) - overlap + jpoints[idx] - points[idx]
        start, stop = max(0, shift), min(len(target), shift + len(seq))
        if stop - start < 20:
            continue
        diff = sum(
            a != b
            for a, b in zip(target[start:stop], seq[start - shift : stop - shift])
        )
        if diff * 100 > 15 * (stop - start):
            return False
    return True


def project(left, right, locate, emit, genes=None, breaks=None, *, peers=None):
    genes = genes or {}
    breaks = breaks or set()
    # These 13-base and 6-base cutoffs are hypotheses from the overlap
    # distributions for the k=12, kOffset=-7 preset, not verified CLI internals.
    # Query only suffix lengths that exist for this chain and prefix.
    # Keep the longest-first search and input order within each bucket.
    lengths = {(c, s[:13]): set() for _, c, s, _, _ in right}
    active = defaultdict(lambda: defaultdict(deque))
    for num, (ids, chain, seq, _, edge) in enumerate(left):
        tail = len(seq) - edge
        if tail < 6:
            continue
        for ch in ("TRA", "TRD") if chain == "TRAD" else (chain,):
            for start in range(len(seq) - 13, -1, -1):
                sizes = lengths.get((ch, seq[start : start + 13]))
                if sizes is not None:
                    sizes.add(len(seq) - start)
                    active[ch, seq[start:]][tail].append((num, ids))
    ordered = {
        key: sorted(sizes, reverse=True) for key, sizes in lengths.items() if sizes
    }
    used = set()
    retries = {}
    for order, (ids, ch, seq, anchor, edge) in enumerate(right, 1):
        if ids in used:
            continue
        best = None
        fallback = None
        for k in ordered.get((ch, seq[:13]), ()):
            if k > len(seq):
                continue
            options = active.get((ch, seq[:k]))
            if not options:
                continue
            for tail, candidates in options.items():
                if tail + edge - k < -6:
                    continue
                while candidates and candidates[0][1] in used:
                    candidates.popleft()
                for num, other in candidates:
                    if other == ids or other in used:
                        continue
                    if (
                        genes.get(ids)
                        and genes.get(other)
                        and genes[ids].isdisjoint(genes[other])
                    ):
                        continue
                    if peers:
                        v = left[num][2]
                        mates = peers.get((other[0], "V", v))
                        if mates and not mate_compatible(
                            mates, peers[ids[0], "J", seq], v, seq, k
                        ):
                            continue
                    # Longest overlap first, then earliest admissible k-mer
                    # in the J target, then V file position as stable tiebreak.
                    offset = max(0, k - tail - 7)
                    seed = (num, k - offset)
                    retry = retries.get(seed, 0)
                    rank = (offset, retry, num)
                    if hasattr(peers, "accepts") and not peers.accepts(
                        left[num], ids, seq, k, anchor
                    ):
                        # A shorter exact match still wins over a longer rescue.
                        if (
                            hasattr(peers, "rescue")
                            and peers.rescue(left[num], ids, seq, k, anchor)
                            and (fallback is None or (-k, rank) < (-fallback[2], fallback[0]))
                        ):
                            fallback = rank, other, k
                        continue
                    if best is None or rank < best[0]:
                        best = rank, other, k
                    # Candidates in a bucket have identical offsets and
                    # increasing read order. A retried head may be overtaken.
                    if not retry:
                        break
            if best:
                break
        if best is None:
            best = fallback
        if not best:
            continue
        (offset, _, num), other, overlap = best
        # A failed remap rejects the current join without consuming either read.
        if (other, "V") in breaks or (ids, "J") in breaks:
            # Keep both sources available, but let an untried tie go first.
            retries[num, overlap - offset] = order
            continue
        _, _, v, va, ve = left[num]
        target = v + seq[overlap:]
        if not supports_n(ch, target, ve, len(v) - ve, edge, overlap, locate):
            retries[num, overlap - offset] = order
            continue
        cdr = target[va : len(v) - overlap + anchor]
        if not cdr:
            continue
        used.update((other, ids))
        emit(other, ids, ch, v, seq, va, ve, anchor, edge, overlap, cdr)


def pair(parts, used, locate, genes=None, breaks=None, *, peers=None):
    eligible = [x for x in parts if x[0] not in used]
    lookup = {(i, kind, s): (q, g) for i, ch, kind, s, q, edge, g, a, score in eligible}
    left = [
        ((i,), ch, s, a, edge)
        for i, ch, kind, s, q, edge, g, a, score in eligible
        if kind == "V"
    ]
    right = [
        ((i,), ch, s, a, edge)
        for i, ch, kind, s, q, edge, g, a, score in eligible
        if kind == "J"
    ]
    records = []

    def emit(li, ri, ch, v, s, va, ve, a, b, k, cdr):
        vq, vg = lookup[li[0], "V", v]
        jq, jg = lookup[ri[0], "J", s]
        qm = (
            vq[:-k]
            + bytes(min(45, u + w) for u, w in zip(vq[-k:], jq[:k], strict=True))
            + jq[k:]
        )
        qual = qm[va : len(v) - k + a]
        if hasattr(peers, "reconcile"):
            cdr, qual = peers.reconcile(ri[0], cdr, qual)
        if len(cdr) != len(qual) or li[0] in used or ri[0] in used:
            raise ValueError("Invalid or reused pair")
        used.update((li[0], ri[0]))
        records.append(
            (
                (li[0], ri[0]),
                ch,
                cdr,
                qual,
                (ve - va, len(v) - k + b - va),
                (("V", vg), ("J", jg)),
                False,
            )
        )

    project(left, right, locate, emit, genes, breaks, peers=peers)
    return records


class _CountClone(m.Clone):
    """Only fields consumed by sequence-only mapping and count clustering."""

    def add(self, junction, *, corrected_cdr3=None, mapped=False):
        self.observe(
            junction.read.quality,
            junction.n_region,
            junction.source_bundles,
            junction.read.sequence,
            corrected_cdr3,
        )

    def observe(self, quality, region, bundles, sequence, corrected=None):
        self.record_observation(bundles)
        self.n_regions[region] += 1
        if corrected is not None:
            quality = tuple(
                q if a == b else 0
                for q, a, b in zip(quality, sequence, corrected, strict=True)
            )
        self.quality = (
            tuple(map(max, self.quality, quality)) if self.quality else tuple(quality)
        )


def assemble(items, p):
    counts = defaultdict(dict)
    low = []
    for i, ch, s, q, region, genes, terminal in items:
        if len(s) < p.min_clone_length:
            continue
        bundles = len(i) if isinstance(i, tuple) else 1
        read = m.Read(s, tuple(q))
        bad = m._low_quality_positions(read, p.bad_quality)
        if bad:
            if len(bad) <= p.max_bad_fraction * len(s):
                low.append(
                    (
                        m.Junction(
                            ch, read, (0, 0), {}, region, source_bundles=bundles
                        ),
                        bad,
                    )
                )
            continue
        clones = counts[ch]
        if s not in clones:
            clones[s] = _CountClone()
        clones[s].observe(q, region, bundles, s)
    m._rescue_low_quality(low, counts, p.mapping_variant_budget, sequence_mapping=True)
    pre = {(ch, k): c.source_count for ch, g in counts.items() for k, c in g.items()}
    for g in counts.values():
        for k in list(g):
            if min(g[k].quality) < p.min_clone_quality:
                del g[k]
        m._cluster_corrections(g, p, merge_counts=False)
    return pre, {
        (ch, k): c.source_count for ch, g in counts.items() for k, c in g.items()
    }


def predict(
    direct,
    parts,
    extensions,
    preset,
    locate,
    genes=None,
    breaks=None,
    *,
    groups=None,
    peers=None,
):
    """Consume each source once, first for partial pairing and then for extension."""
    # An empty group map also signals resumed assembly. Preserve its stream order.
    if preset.name == "rna-seq" and preset.partial_rounds and groups is None:
        parts = restore_order(parts)
    used = set()
    records = list(direct)
    rounds = []
    for _ in range(preset.partial_rounds):
        joins = pair(parts, used, locate, genes, breaks, peers=peers)
        rounds.append(len(joins))
        records.extend(joins)
        if not joins:
            break
    records.extend(x for x in extensions if x[0] not in used)
    if groups:
        records = [_expand_sources(row, groups) for row in records]
    ids = set()
    for i, *_ in records:
        group = i if isinstance(i, tuple) else (i,)
        if not ids.isdisjoint(group) or len(set(group)) != len(group):
            raise ValueError("Original source counted more than once")
        ids.update(group)
    pre, counts = assemble(
        records,
        replace(preset, poisson_clustering=True, cluster_mutation_probability=None),
    )
    return counts, {
        "direct": len(direct),
        "joins": rounds,
        "extensions": len(records) - len(direct) - sum(rounds),
        "unique_ids": len(ids),
        "before_filter": len(pre),
        "clones": len(counts),
        "reads": sum(counts.values()),
    }


def _expand_sources(row, groups):
    """A previous merge can contribute multiple original observations to a new join."""
    key = row[0]
    members = key if isinstance(key, tuple) else (key,)
    if not any(i in groups for i in members):
        return row
    sources = tuple(j for i in members for j in groups.get(i, (i,)))
    return (sources, *row[1:])


def replay(source, reference, name, *, completed_rounds=0, terminal_insertion_evidence=False):
    rna = name == "rna-seq"
    if not rna and name != "exome-seq":
        raise ValueError("Unsupported preset")
    preset = m.load_clonotype_preset(name)
    if terminal_insertion_evidence:
        if not rna:
            raise ValueError("Terminal insertion evidence is only supported for RNA")
        preset = replace(preset, terminal_insertion_evidence=True)
    if (
        type(completed_rounds) is not int
        or not 0 <= completed_rounds <= preset.partial_rounds
    ):
        raise ValueError("Invalid number of completed partial assembly rounds")
    groups = {} if completed_rounds else None
    panel = m.GermlinePanel(
        reference,
        preset,
        anchor_screen=not rna,
        seeded_dna_validation=not rna,
        seeded_dna_export=not rna,
    )
    genes, breaks, peers = {}, set(), {}
    with source.open(newline="") as f:
        d, parts, extensions, n = read_alignment_rows(
            csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE),
            panel,
            genes,
            breaks,
            groups=groups,
            peers=peers,
        )
    preset = replace(preset, partial_rounds=preset.partial_rounds - completed_rounds)
    counts, stats = predict(
        d,
        parts,
        extensions,
        preset,
        d_locator(reference, name) if preset.partial_rounds else None,
        genes,
        breaks,
        groups=groups,
        peers=peers,
    )
    return counts, dict(
        stats,
        input_rows=n,
        completed_rounds=completed_rounds,
        grouped_inputs=len(groups or {}),
    )
