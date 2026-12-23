"""Count resolved RNA junctions in input order and project singleton J contigs."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from functools import lru_cache
from math import isqrt

from .. import immune_clonotypes as engine
from ..immune_quality import MAX_CLONE_SUPPORT
from .contig_projection import project
from .ordered_cluster import MeanQuality
from .runtime_counts_cluster import prune
from .runtime_quality import passes_minimum


@dataclass(slots=True)
class _Observation(engine.Junction):
    names: tuple = ()
    j_stop: int | None = None
    spans: tuple = ()
    paths: tuple = ()
    additional: tuple = ()

    def attach(self, evidence, panel):
        # Older evidence has the same seven fields without the reference spans.
        target, quality, begin, mate, scores, hits, stop = evidence[:7]
        if len(evidence) in (8, 9, 10):
            self.spans = evidence[7]
            if len(evidence) >= 9:
                self.paths = evidence[8]
            if len(evidence) == 10:
                self.additional = evidence[9]
        elif len(evidence) != 7:
            raise ValueError("Invalid target evidence")
        end = begin + len(self.read.sequence)
        if (
            begin < 0
            or target[begin:end] != self.read.sequence
            or tuple(quality[begin:end]) != self.read.quality
            or len(target) != len(quality)
            or len(mate) != len(scores)
        ):
            raise ValueError("Alignment evidence disagrees with the counted CDR3")
        self.target = engine.Read(target, tuple(quality))
        self.target_offset = begin
        self.mate = engine.Read(mate, tuple(scores)) if mate else None
        self.j_stop = stop
        # A competing hit from a different locus cannot annotate this chain.
        self.names = tuple(
            (k, n, score)
            for k, n, score in hits
            if (self.chain, k, n) in panel.segments
        )


@dataclass(slots=True)
class ResolvedClone(engine.Clone):
    """An assembled CDR3 with its own V/J interval and observed C alignments."""

    # Cluster descendants contribute competing observations, never additional
    # clone support. Store them apart from the counted fragments and gene hits.
    core_votes: Counter = field(default_factory=Counter)
    satellite_fragments: Counter = field(default_factory=Counter)
    mapped_fragments: Counter = field(default_factory=Counter)
    # Recovered reads with the same junction are annotation evidence. Reads
    # mapped from a neighbouring sequence affect support but not V/J scores.
    export_vj_scores: dict[str, Counter] = field(default_factory=dict)
    export_c_scores: Counter = field(default_factory=Counter)
    constant_observations: int = 0
    resolved_rna = True

    def constant_scores(self, rule):
        from .runtime_constant import scores

        return scores(self.export_c_scores, self.constant_observations, rule)


@lru_cache(maxsize=8)
def _reference_id(reference, name):
    """Use a verified gene-ID hash only for a recognized reference library."""
    from .runtime_search_engine import library_id

    try:
        return library_id(reference, name)
    except (KeyError, ValueError):
        # Custom panels need not have a corresponding JVM library identity.
        return None


def _score_order(names, base):
    """Iterate distinct gene keys in the score accumulator's bucket order."""
    from .paired_order import string_hash

    # The Trove accumulator starts at ten entries and a 0.5 load factor.
    # Its first prime capacity is 23. Each resize reinserts in descending
    # bucket order, including the key that triggered the resize.
    def insert(table, name):
        value = (31 * base + string_hash(name)) & 0x7FFFFFFF
        index = value % len(table)
        step = 1 + value % (len(table) - 2)
        while table[index] is not None:
            index = (index - step) % len(table)
        table[index] = name

    table = [None] * 23
    for size, name in enumerate(names, 1):
        insert(table, name)
        if size * 2 > len(table):
            capacity = len(table) * 2 + 1
            while any(capacity % i == 0 for i in range(3, isqrt(capacity) + 1, 2)):
                capacity += 2
            previous, table = table, [None] * capacity
            for item in reversed(previous):
                if item is not None:
                    insert(table, item)
    return (name for name in reversed(table) if name is not None)


def limit_vj_hits(selected, rule, panel):
    """Apply the pre-sort limit only when the eligible set exceeds the cap."""
    from ..immune_seeded_alignment import float32

    totals = Counter()
    for (name, score), n in selected.items():
        if n > 0:
            totals[name] += n * score
    if len(totals) <= rule.max_hits:
        return selected
    cutoff = float32(float32(max(totals.values())) * float32(rule.relative_score))
    eligible = {name for name, total in totals.items() if total > cutoff}
    if len(eligible) <= rule.max_hits:
        return selected
    reference = getattr(panel, "reference", None)
    library = getattr(getattr(panel, "preset", None), "library_name", None)
    if not reference or not library:
        return selected
    base = _reference_id(reference, library)
    if base is None:
        return selected
    keep = set()
    # Even names below the threshold have occupied buckets in the table.
    for name in _score_order(totals, base):
        if name in eligible:
            keep.add(name)
            if len(keep) == rule.max_hits:
                break
    return {hit: n for hit, n in selected.items() if hit[0] in keep}


def guide_coverage(clone):
    """Union the reference intervals of all observations assigned to a contig.

    The annotation score uses exact junctions. The guide for tracing a contig
    instead uses every projected observation, including rescued neighbours
    and clustered satellites. Keep the original coverage of targets for which
    the compact path list contains only the junction and first mate.
    """
    coverage = dict(clone.guide_coverage)
    for observation, count in getattr(clone, "mapped_fragments", {}).items():
        if count <= 0:
            continue
        paths = observation[2]
        if len(observation) == 4:
            paths += tuple(p for _, _, _, extra in observation[3][1] for p in extra)
        for kind, name, _, left, right, *_ in paths:
            if not 0 <= left <= right:
                raise ValueError("Invalid reference coverage span")
            key = kind, name
            mask = ((1 << (right - left)) - 1) << left
            coverage[key] = coverage.get(key, 0) | mask
    return coverage


class _Aggregate:
    """Keep the minimum-quality gate separate from mean-quality clustering."""

    __slots__ = ("clone", "mean")

    def __init__(self, size):
        self.clone = ResolvedClone()
        self.mean = MeanQuality(size)

    def add(self, junction, *, corrected_cdr3=None, mapped=False):
        # Even a corrected observation contributes its original base qualities
        # to the mean. Clone.add masks corrected bases in the per-site maxima.
        self.mean.add(junction.read.quality, junction.source_bundles)
        clone = self.clone
        clone.core_votes[junction.read.sequence] += min(junction.read.quality)
        clone.add(junction, corrected_cdr3=corrected_cdr3, mapped=mapped)
        if junction.paths and junction.target is not None:
            begin = junction.target_offset
            end = begin + len(junction.read.sequence)
            seq = junction.target
            anchored = (
                (seq.sequence, seq.quality, begin, end)
                if begin or end < len(seq.sequence)
                else None
            )
            mate = (
                (junction.mate.sequence, junction.mate.quality)
                if junction.mate
                else None
            )
            if anchored or mate:
                observation = anchored, mate, junction.paths
                if junction.additional:
                    observation += (junction.additional,)
                clone.mapped_fragments[observation] += 1
        if mapped:
            if corrected_cdr3 is None:
                clone.rescued_same_sequence += 1
            else:
                clone.rescued_neighbor += 1
        if corrected_cdr3 is None and junction.j_stop is not None:
            suffix = junction.target.sequence[junction.j_stop :]
            other = junction.mate.sequence if junction.mate else ""
            if suffix or other:
                clone.constant_reads[suffix, other] += 1
        if corrected_cdr3 is None:
            for kind, name, left, right in junction.spans:
                if not 0 <= left <= right:
                    raise ValueError("Invalid reference coverage span")
                key = kind, name
                mask = ((1 << (right - left)) - 1) << left
                clone.guide_coverage[key] = clone.guide_coverage.get(key, 0) | mask
        has_constant = False
        for kind, name, score in junction.names:
            if name:
                clone.genes[kind][name, score] += 1
                if corrected_cdr3 is None and kind == "C":
                    has_constant = True
                    clone.export_c_scores[name, score] += 1
                if not mapped and kind in ("V", "J"):
                    clone.core_vj_scores.setdefault(kind, Counter())[name, score] += 1
                if corrected_cdr3 is None and kind in ("V", "J"):
                    clone.export_vj_scores.setdefault(kind, Counter())[name, score] += 1
        clone.constant_observations += has_constant


def _collect(rows, preset, panel, evidence, stats):
    groups = defaultdict(dict)
    deferred = []
    used = set()
    owners = {}
    for source, chain, sequence, qualities, region, names, _terminal in rows:
        ids = source if isinstance(source, tuple) else (source,)
        if not ids or any(type(i) is not int for i in ids):
            raise ValueError("Expected an integer or a flat tuple of source IDs")
        for i in ids:
            if i in used:
                raise ValueError("Original source counted more than once")
            used.add(i)
        if len(sequence) != len(qualities):
            raise ValueError("Inconsistent junction quality length")
        if len(sequence) < preset.min_clone_length:
            continue
        key = chain, sequence
        # Ownership is determined before rescue, including discarded rows
        # that share the observed sequence with a surviving singleton.
        owners[key] = ids[0] if len(ids) == 1 and key not in owners else None
        read = engine.Read(sequence, tuple(qualities))
        bad = engine._low_quality_positions(read, preset.bad_quality)
        if bad and len(bad) > preset.max_bad_fraction * len(sequence):
            if stats is not None:
                stats.rejected_low_quality += 1
            continue
        entry = _Observation(
            chain,
            read,
            (0, 0),
            {},
            region,
            source_bundles=len(ids),
            names=tuple((kind, name, 0) for kind, name in names),
        )
        if evidence is not None and source in evidence:
            entry.attach(evidence[source], panel)
        if stats is not None and bad:
            stats.deferred_junctions += 1
        if bad:
            deferred.append((entry, bad))
            continue
        per_chain = groups[chain]
        if sequence not in per_chain:
            per_chain[sequence] = _Aggregate(len(sequence))
        per_chain[sequence].add(entry)
    engine._rescue_low_quality(
        deferred, groups, preset.mapping_variant_budget, sequence_mapping=True
    )
    if stats is not None:
        for group in groups.values():
            for item in group.values():
                stats.rescued_same_sequence += item.clone.rescued_same_sequence
                stats.rescued_neighbor += item.clone.rescued_neighbor
        stats.rescued_junctions = stats.rescued_same_sequence + stats.rescued_neighbor
    return groups, owners, len(used)


def _filter(groups, preset):
    quality = Counter(
        records=0,
        sources=0,
        corrected_records=0,
        before_reads=0,
        chains=0,
        before=0,
        kept=0,
        kept_reads=0,
    )
    retained = {}
    for chain, items in groups.items():
        per_chain = {}
        means = {}
        for sequence, item in items.items():
            clone = item.clone
            if clone.source_count != item.mean.sources or clone.count != item.mean.n:
                raise ValueError("Inconsistent observation weights")
            quality["records"] += clone.count
            quality["sources"] += clone.source_count
            quality["corrected_records"] += clone.rescued_neighbor
            if not passes_minimum(clone, preset):
                continue
            per_chain[sequence] = clone
            means[sequence] = item.mean.mean()
            quality["before_reads"] += clone.source_count
        quality["chains"] += 1
        quality["before"] += len(per_chain)
        prune(per_chain, means, preset, quality)
        quality["kept"] += len(per_chain)
        for sequence, clone in per_chain.items():
            quality["kept_reads"] += clone.source_count
            retained[chain, sequence] = clone
    return retained, quality


def _coalesce(existing, other):
    """Combine two retained keys after projection, preserving export evidence."""
    existing.merge(other)
    existing.core_votes.update(other.core_votes)
    existing.satellite_fragments.update(other.satellite_fragments)
    existing.mapped_fragments.update(other.mapped_fragments)
    existing.export_c_scores.update(other.export_c_scores)
    existing.constant_observations += other.constant_observations
    existing.n_regions.update(other.n_regions)
    existing.quality = tuple(
        max(a, b) for a, b in zip(existing.quality, other.quality, strict=True)
    )
    existing.beta_reads += other.beta_reads
    existing.beta_support = bytearray(
        min(MAX_CLONE_SUPPORT, a + b)
        for a, b in zip(existing.beta_support, other.beta_support, strict=True)
    )
    for kind, support in other.core_vj_scores.items():
        existing.core_vj_scores.setdefault(kind, Counter()).update(support)
    for kind, support in other.export_vj_scores.items():
        existing.export_vj_scores.setdefault(kind, Counter()).update(support)


def _extend_quality(clone, extra):
    scores = (0,) * len(extra)
    if clone.fragments:
        ((target, mate),) = clone.fragments
        if target is not None:
            bases, quality, begin, end = target
            if bases[end : end + len(extra)] != extra:
                raise ValueError("Contig projection lacks matching target evidence")
            scores = quality[end : end + len(extra)]
            clone.fragments = Counter(
                {((bases, quality, begin, end + len(extra)), mate): 1}
            )
            # Projection changed the endpoint. Rebuild the alignment against
            # the new junction instead of reusing obsolete coordinates.
            clone.mapped_fragments.clear()
    clone.quality += scores
    weights = engine.beta_quality_weights()
    clone.beta_support.extend(
        min(MAX_CLONE_SUPPORT, weights[min(q, len(weights) - 1)]) if q else 0
        for q in scores
    )


def _project(retained, owners, suffixes, panel, preset):
    if not preset.assemble_contigs:
        return retained, {}
    policy = preset.read_hits[2]
    if policy.scoring[3] is not None or policy.floating_right:
        raise ValueError("RNA projection requires linear, fixed-right J scoring")
    segments = {s.name: s for s in panel.segments.values() if s.kind == "J"}
    stats = Counter()
    result = {}
    for key, clone in retained.items():
        if clone.source_count == 1:
            stats["singletons"] += 1
            source = owners.get(key)
            if source is None:
                stats["ambiguous_owner"] += 1
            else:
                extra, why = project(suffixes.get(source), segments, policy.scoring[:3])
                stats[why] += 1
                if extra:
                    key = key[0], key[1] + extra
                    _extend_quality(clone, extra)
        if key in result:
            _coalesce(result[key], clone)
        else:
            result[key] = clone
    stats["coalesced"] = len(retained) - len(result)
    return result, dict(stats)


def calculate(rows, suffixes, panel, preset, *, clones=None, evidence=None, stats=None):
    """Return RNA source counts and aggregate statistics for resolved rows.

    Each row contains a single source ID or tuple of original IDs, chain, CDR3,
    qualities, N-region endpoints, gene names and the terminal flag. The optional
    empty output mapping receives export Clone objects under the final keys.
    """
    if clones:
        raise ValueError("Expected an empty clone output mapping")
    groups, owners, total = _collect(rows, preset, panel, evidence, stats)
    before_filter = sum(map(len, groups.values()))
    retained, quality = _filter(groups, preset)
    final, contig = _project(retained, owners, suffixes, panel, preset)
    counts = {key: clone.source_count for key, clone in final.items()}
    reads = sum(counts.values())
    if reads != quality["kept_reads"] or reads > total:
        raise ValueError("Invalid support after RNA contig projection")
    if clones is not None:
        clones.update(final)
    return counts, {
        "unique_ids": total,
        "before_filter": before_filter,
        "clones": len(counts),
        "reads": reads,
        "quality": dict(quality),
        "contig": contig,
    }
