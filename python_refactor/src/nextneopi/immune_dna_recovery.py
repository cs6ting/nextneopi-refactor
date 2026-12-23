"""Recover additional evidence for paired exome reads before clonal assembly.

Read IDs are ordinals in the current input only. A source assigned to a direct
observation, rejected direct observation or bridge cannot re-enter via a partial.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from functools import lru_cache
from itertools import islice

from . import immune_clonotypes as m
from .immune_dna_annotation import resolve_wildcard_flanks
from .immune_dna_edges import ShortEdges, bridges
from .immune_dna_evidence import reject
from .immune_dna_screen import AnchorScreen


@dataclass(frozen=True, slots=True)
class DnaPartial(m.Partial):
    source_id: int = field(default=-1, repr=False, compare=False)
    extra_variable: bool = field(default=False, repr=False, compare=False)
    upstream_mate: m.Read | None = field(default=None, repr=False, compare=False)


@dataclass(slots=True)
class _Selected:
    evidence: object
    pair: tuple
    merged: m.Read | None


class Classifier:
    def __init__(self, panel):
        self.panel = panel
        self.screen = AnchorScreen(panel)
        self.edges = ShortEdges(panel)

    def review(self, pair, evidence):
        if isinstance(evidence, (m.Junction, m._ConsensusChoice)):
            return (reject(self.panel, evidence, pair)
                    or resolve_wildcard_flanks(self.panel.preset, evidence, pair))
        if not (self.screen.matches(pair[0]) or self.screen.matches(pair[1])):
            return evidence
        if isinstance(evidence, m.ExtensionCandidate):
            merged = evidence.merged
        else:
            merged = m._merge_mates(*pair, self.panel.preset)
            short = self.edges.recover(pair, merged)
            if short is not None:
                return short
        return _Selected(evidence, pair, merged)

    def classify(self, pair):
        return self.review(pair, m._read_evidence(self.panel, pair, defer_quality=True))


@lru_cache(maxsize=1)
def _worker(panel):
    return Classifier(panel)


def _classify_fastq(chunk):
    """Decode the same validated FASTQ strings inside the workers, before classification."""
    worker = _worker(m._read_worker_panel)
    preset = worker.panel.preset
    stats = m.AssemblyCounts()
    values = []
    for seq1, qual1, seq2, qual2 in chunk:
        pair = m._decode_read(seq1, qual1, preset), m._decode_read(seq2, qual2, preset)
        stats.record_reads(pair)
        values.append(worker.classify(pair))
    # The result iterator flattens a batch by one level. Keep the per-end
    # totals with their batch; register source ordinals only in the parent.
    return ((stats.read_trimming, values),)


def _additional_variables(panel, rows, partials):
    """Lookup exact V suffixes against high-score J prefixes before realignment."""
    width = panel.preset.partial_seed_length + 1
    # A prefix of length k must end with the last width bases of the V target.
    # Index the possible overlaps by that short suffix to skip unrelated reads.
    ends = defaultdict(dict)
    seen = set()
    for part in partials:
        h = part.hit
        if part.target is None:
            continue
        seq = part.target.sequence
        if h.segment.kind == "J" and h.score >= panel.preset.minimum_alignment_score:
            for k in range(width, h.anchor + 4):
                ends[seq[k - width:k]].setdefault(h.segment.chain, set()).add(seq[:k])
        elif h.segment.kind == "V" and h.score >= panel.preset.minimum_alignment_score:
            seen.add((part.source_id, h.segment.chain, seq))
    if not ends:
        return
    threshold = min(100, panel.preset.minimum_alignment_score)
    for source, pair, merged in rows:
        for raw in (merged,) if merged is not None else pair:
            for read in (raw, raw.reverse()):
                seq = read.sequence
                possible = ends.get(seq[-width:])
                if not possible:
                    continue
                for chain, prefixes in possible.items():
                    key = source, chain, seq
                    if key in seen:
                        continue
                    size = min((len(s) for s in prefixes if seq.endswith(s)), default=0)
                    if not size:
                        continue
                    groups = panel._groups_for(seq, paired=False)
                    if (chain, "V") not in groups.candidates:
                        continue
                    for hit in groups.get((chain, "V")):
                        if (hit.anchor is None or hit.score < threshold or len(seq) - hit.stop < 6
                                or len(seq) - hit.anchor < size):
                            continue
                        piece = m.Read(seq[hit.anchor:], read.quality[hit.anchor:])
                        seen.add(key)
                        upstream = None
                        if merged is None:
                            upstream = next((mate for mate, before in m._disjoint_mates(read, pair) if before), None)
                        yield DnaPartial(piece, hit, hit.stop - hit.anchor, read,
                                         source_id=source, extra_variable=True, upstream_mate=upstream)
                        break


def _number(part, source):
    return DnaPartial(part.read, part.hit, part.template_edge, part.target, part.fallback,
                      part.source_bundles, source_id=source)


class Recovery:
    def __init__(self, panel):
        self.panel = panel
        self.rows = []
        self.extension_ids = {}
        self.summary = Counter()
        self.stats = None

    def packed_pairs(self, sources, stats):
        self.stats = stats
        return ((a.sequence, a.quality, b.sequence, b.quality)
                for a, b in m._validated_records(sources, self.panel.preset))

    def _decoded(self, chunks, pool, workers):
        for totals, values in m._ordered_read_chunks(chunks, pool, workers, task=_classify_fastq):
            if self.stats is not None:
                for end, counts in totals.items():
                    self.stats.read_trimming.setdefault(end, Counter()).update(counts)
            yield from values

    def results(self, sequences, workers, pool):
        if workers == 1:
            classifier = Classifier(self.panel)
            yield from self.collect(map(classifier.classify, sequences))
            return
        chunks = iter(lambda: tuple(islice(sequences, 256)), ())
        if pool is None:
            with m._read_pool(self.panel, workers) as pool:
                yield from self.collect(self._decoded(chunks, pool, workers))
        else:
            yield from self.collect(self._decoded(chunks, pool, workers))

    def collect(self, items):
        for source, value in enumerate(items):
            yield self.register(source, value)

    def register(self, source, value):
        if value is None:
            return None
        if isinstance(value, str):
            self.summary[value] += 1
            return None
        if isinstance(value, _Selected):
            self.rows.append((source, value.pair, value.merged))
            value = value.evidence
        if isinstance(value, m.Partial):
            return _number(value, source)
        if isinstance(value, m.ExtensionCandidate):
            if value.partial is not None:
                value = replace(value, partial=_number(value.partial, source))
            self.extension_ids[id(value)] = source
        elif isinstance(value, m.Junction) and any(value.extended_bases):
            self.summary["short_edges"] += 1
        return value

    def prepare(self, observed, partials, stats):
        """Reserve both bridge sources before ordinary alignments compete for them."""
        merged = list(bridges(self.panel, self.rows))
        used = {i for left, right, _ in merged for i in (left, right)}
        partials[:] = [p for p in partials if p.source_id not in used]
        available = (row for row in self.rows if row[0] not in used)
        extra = list(_additional_variables(self.panel, available, partials))
        self.summary.update(screened_unassigned=len(self.rows), bridges=len(merged),
                            additional_variables=len(extra))
        self.rows.clear()
        partials.extend(extra)
        partials.sort(key=lambda p: p.source_id)
        additional = {part.source_id: part for part in extra}
        for i, entry in enumerate(observed):
            if not isinstance(entry, m.ExtensionCandidate):
                continue
            source = self.extension_ids[id(entry)]
            if source in used:
                observed[i] = None
                if stats is not None:
                    stats.extension_consumed += 1
                    stats.extension_only -= int(entry.partial is None)
            elif source in additional and entry.partial is None:
                # If this source is later joined, suppress the pending extension.
                observed[i] = replace(entry, partial=additional[source])
                if stats is not None:
                    stats.extension_only -= 1
        self.extension_ids.clear()
        for _, _, call in merged:
            observed.append(call)
        if stats is not None:
            for entry in observed:
                if isinstance(entry, m.Junction) and any(entry.extended_bases):
                    if entry.source_bundles == 1:
                        stats.complete -= 1
                        stats.extension_only += 1
                    stats.extension_candidates += 1
                    stats.extension_attempts += 1
                    m._record_extension(entry, stats)
            stats.dna_recovery = dict(self.summary)
            stats.dna_recovery["alternative_partials"] = len(partials) - len({p.source_id for p in partials})
        return len(merged)
