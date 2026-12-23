"""RNA mapper state shared by initial alignment and assembly-time searches."""

from copy import deepcopy
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

from nextneopi import immune_seeded_alignment as kernel
from nextneopi.immune_alignment_seed import alignment_seed_470
from nextneopi.immune_offsets_fast import accelerated_mapper
from nextneopi.immune_seed_fast import Well19937c, mapper_seed_positions

from . import fixed_edge, mapper_reference, paired_filter, paired_order, projected_pair
from .bounded_path import align_bounded

# Public RepSeq.io library identity used for the Java gene-ID bucket order.
# The raw library checksum selects the ID, independently of the archive name.
_LIBRARY_IDS = {
    "38ce47e0611e57437c450306f62f79a6ce64087baea7667fbfecf3db66dd2036": 309391912,
}


def library_id(reference, name):
    """Identify the human 4.7 reference in a JSON, compressed JSON or JAR."""
    path = Path(reference)
    if path.suffix == ".jar":
        with ZipFile(path) as archive:
            alias = f"libraries/{name}.alias"
            if alias in archive.namelist():
                name = (
                    archive.read(alias)
                    .decode()
                    .strip()
                    .removesuffix(".gz")
                    .removesuffix(".json")
                )
            member = f"libraries/{name}.json"
            if member not in archive.namelist():
                member += ".gz"
            payload = archive.read(member)
    else:
        payload = path.read_bytes()
    if payload.startswith(b"\x1f\x8b"):
        payload = decompress(payload)
    digest = sha256(payload).hexdigest()
    if digest not in _LIBRARY_IDS:
        raise ValueError(
            "Expected the human RNA RepSeq.io v5.1 reference shipped with 4.7.0"
        )
    return _LIBRARY_IDS[digest]


class Survey:
    """Build private full V and J indices and a fixed-end mapper per C locus."""

    def __init__(self, panel, preset, reference):
        self.pan = panel
        self.opt = dict(preset.external_parameters)
        self.gap = panel.read_rules["V"].scoring[2]
        self.val = panel.seeded_export_validator
        mapper_reference.install(self, preset, reference)
        # Accelerate only this instance. Its input order and alignment cache
        # remain local, avoiding changes to exome or other reference panels.
        mapper = accelerated_mapper(kernel._CandidateMapper, kernel._Candidate)
        if mapper is not kernel._CandidateMapper:
            self.val.mappers = {
                kind: mapper(index.sequences, kind)
                for kind, index in self.val.mappers.items()
            }
        self.distances = {}
        for kind in "VJC":
            prefix = f"align.parameters.{kind.lower()}Parameters.parameters.mapper"
            self.distances[kind] = (
                self.opt[prefix + "MinSeedsDistance"],
                self.opt[prefix + "MaxSeedsDistance"],
            )
        self.constants = {}
        self.constant_refs = {}
        for (chain, kind), segments in panel.by_chain.items():
            if kind != "C":
                continue
            refs = [s for s in segments if set(s.sequence) <= set("ACGT")]
            index = kernel._CandidateMapper(tuple(s.sequence for s in refs), "C")
            index.relative_cutoff = kernel.float32(
                self.opt[
                    "align.parameters.cParameters.parameters.mapperRelativeMinScore"
                ]
            )
            self.constant_refs.update((g.name, g) for g in refs)
            self.constants[chain] = (index, refs)

    def search(self, kind, seq, rng, start=0, allowed=None):
        """Per-target V/J search at the nested mapper cutoffs, in score order."""
        rule = self.pan.read_rules[kind]
        seeds = mapper_seed_positions(seq, start, rng, *self.distances[kind])
        segments = self.val.segments[kind]
        hits = []
        for candidate in self.val.mappers[kind].map(seq, seeds, start, allowed):
            gene = segments[candidate.ref_id]
            hit = kernel.align_from_seeds(
                gene.sequence, seq, candidate.anchors, query_begin=start, gene_kind=kind
            )
            if hit.score >= rule.minimum_score:
                hits.append((gene, hit))
        if not hits:
            return {}
        hits.sort(key=lambda item: -item[1].score)
        # Mapper fractions are binary32, but the comparison uses the full
        # binary64 product. Rounding it first can admit an extra candidate.
        minimum = hits[0][1].score * kernel.float32(rule.relative_score)
        if len(hits) > rule.max_hits:
            minimum = max(minimum, hits[rule.max_hits - 1][1].score)
        return {s: h for s, h in hits if h.score >= minimum}

    def single(self, kind, seq, start, rng, allowed):
        seeds = mapper_seed_positions(seq, start, rng, *self.distances[kind])
        scope = None if allowed is None else frozenset(allowed)
        return list(self.val._sampled_hits(kind, seq, start, tuple(seeds), scope))

    def bounded(self, seq, start, rng, chain):
        seeds = mapper_seed_positions(seq, start, rng, *self.distances["C"])
        if chain not in self.constants:
            return {}
        index, refs = self.constants[chain]
        rule = self.pan.read_rules["C"]
        hits = {}
        for candidate in fixed_edge.fixed_map(index, seq, seeds, start):
            gene = refs[candidate.ref_id]
            h = align_bounded(gene.sequence, seq, candidate.anchors, start, kernel)
            if h.score >= rule.minimum_score:
                hits[gene.name] = h
        if not hits:
            return {}
        names = sorted(hits, key=lambda name: (-hits[name].score, name))
        floor = hits[names[0]].score * kernel.float32(rule.relative_score)
        if len(names) > rule.max_hits:
            floor = max(floor, hits[names[rule.max_hits - 1]].score)
        return {name: hits[name] for name in names if hits[name].score >= floor}


class Rebind:
    """Expose the same seed and locus selection to the assembly pass."""

    def __init__(self, survey):
        self.survey = survey

    @staticmethod
    def rng(*sequences):
        return Well19937c(alignment_seed_470(*sequences))

    def scope(self, genes):
        groups = self.survey.val.joining_by_chain
        return set().union(*(groups[g.chain] for g in genes))


class Engine:
    """State for one worker. Searches within a pair share their random stream."""

    def __init__(self, survey, preset, reference_hash):
        self.survey = survey
        self.rules = paired_filter.FilterRules.from_profile(
            preset, survey.pan.read_rules
        )
        self.window = self.rules.window
        self.retries = survey.opt["align.parameters.retriesForPartialAlignments"]
        self.rank = projected_pair.gene_order(paired_order.pair_order(reference_hash))
        self._first = True
        self.surfaces = []

    @staticmethod
    def position(rng):
        return (-rng.index) % len(rng.pool)

    @staticmethod
    def orientations(mates):
        if len(mates) == 1:
            x = mates[0]
            return ((x.sequence,), (x.reverse().sequence,))
        a, b = mates
        return ((a.sequence, b.reverse().sequence), (b.sequence, a.reverse().sequence))

    def _fixed(self, seq, rng):
        return fixed_edge.fixed_right(seq, rng, self.survey, self.rules, align_bounded)

    def search(self, phase, kind, seq, begin, end, rng, allowed):
        query = seq[:end]
        if kind == "C":
            if not self.chains:
                mapper_seed_positions(query, begin, rng, *self.survey.distances["C"])
                return []
            # Every locus sees the same seed positions. Only the first search
            # consumes draws for the following target.
            saved = deepcopy(rng) if len(self.chains) > 1 else None
            for n, chain in enumerate(self.chains):
                hits = self.survey.bounded(
                    query, begin, deepcopy(saved) if n else rng, chain
                )
                self.surfaces[-1][self.slot].update(hits)
            return []
        if phase == "paired":
            if kind == "V" and self.rules.first_is_v and self._first:
                self._first = False
                return list(self._fixed(query, rng).items())
            return list(self.survey.search(kind, query, rng, begin, allowed).items())
        return self.survey.single(kind, query, begin, rng, allowed)

    def mask(self, kind, hits):
        if kind == "J" and hits and len(hits[0]) == 4:
            if self.rules.allow_chimeras:
                return None
            chains = paired_filter._scope(hits)
        else:
            chains = {s.chain for s, *_ in hits}
        ref = self.survey.val.joining_by_chain if kind == "J" else self.survey.vscope
        return set().union(*(ref.get(c, ()) for c in chains)) or None

    def combine_variable(self, targets, hits, rng):
        self._first = True
        rules = self.rules
        left, right = map(dict, hits)
        first = second = False
        if rules.smart and not rules.first_is_v:
            first, second = paired_filter.force_sides(left, right, len(targets[0]))
            if first:
                left = self._fixed(targets[0], rng)
            if second:
                right = self.survey.search("V", targets[1], rng)
        split = paired_filter.separate(left, right, "V", rules.chimera)
        edges = paired_filter._Edges(targets[0])
        for gene, hit in left.items():
            if gene in right or hit.q1 < len(targets[0]) - rules.tolerance:
                continue
            origin = self.survey.fr3.get(gene, -1)
            if origin < 0:
                continue
            extension = paired_filter.variable_prefix(
                gene, targets[1], origin, self.survey.gap
            )
            if extension.score >= rules.edge_v:
                edges[gene] = right[gene] = extension
        return self.rank(left, right, rules.variable), edges, (first, second, split)

    def junction_start(self, v, edge, side, seq):
        hit = v[0][side + 1] if v else None
        if not hit:
            return 0
        gene = v[0][0]
        if hit.r1 <= self.survey.fr3[gene] or hit.q1 == len(seq):
            return None
        return max(0, hit.q1 - self.window)

    def combine_joining(self, v, edge, flags, groups):
        left, right = map(dict, groups)
        split = paired_filter.separate(left, right, "J", self.rules.chimera)
        top = v[0][1] if v else None
        start = max(0, top.q1 - self.window) if top else 0
        for gene, hit in right.items():
            if gene in left or hit.q0 > self.rules.tolerance:
                continue
            extension = paired_filter.joining_suffix(
                gene.sequence, edge.left, start, self.survey.gap
            )
            if extension.score >= self.rules.edge_j:
                left[gene] = extension
        joining = self.rank(left, right, self.rules.joining)
        if not self.rules.allow_chimeras:
            v, joining = paired_filter.compatible(v, joining)
        return v, joining, edge, (*flags, split)

    def constant_starts(self, phase, lane):
        self.surfaces.append([{}, {}])
        self.chains = projected_pair.lane_chains(lane)
        variable, joining = lane[:2]
        if phase == "single":
            if joining:
                self.slot = 0
                yield 0, joining[0][1].q1
        elif joining:
            for side, hit in enumerate(joining[0][1:3]):
                if hit or side:
                    self.slot = side
                    yield side, hit.q1 if hit else 0
        elif variable and variable[0][1] and not variable[0][2]:
            self.slot = 1
            yield 1, 0


def diversity(panel, lane, targets):
    """Compute paired D support only over the open V/J interval."""
    variable, joining = lane[:2]
    if not variable or not joining:
        return 0, 0
    scores = []
    for side, target in enumerate(targets, 1):
        x, y = variable[0][side], joining[0][side]
        top = 0
        if x and y and x.q1 < y.q0:
            for chain in projected_pair.lane_chains(lane):
                d = panel._optional_calls(
                    target.sequence,
                    chain,
                    SimpleNamespace(stop=x.q1),
                    SimpleNamespace(start=y.q0),
                    False,
                ).get("D")
                if d:
                    top = max(top, d.score)
        scores.append(top)
    return tuple(scores)
