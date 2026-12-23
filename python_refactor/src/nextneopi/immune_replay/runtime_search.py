"""Classify a raw RNA mate pair into direct, partial or unused evidence.

Initialize one search object per worker. It retains reference indices and
bounded alignment caches, never a read ledger or a previous run's decisions.
"""

from dataclasses import dataclass

from nextneopi.immune_seeded_alignment import _query_position

from . import (
    contig_capture,
    merged_roles,
    normalize_hits,
    paired_direct,
    paired_order,
    paired_projection,
    paired_roles,
    paired_routing,
    projected_pair,
    read_consensus,
    search,
    single_constant,
    single_diversity,
    trimmed_roles,
)
from .runtime_search_engine import Engine, Rebind, Survey, diversity, library_id
from .runtime_search_reads import consensus, overlap, prepare


@dataclass(frozen=True, slots=True)
class Inspection:
    """The accepted orientation and normalized alignments for one input pair.

    Partial and direct calls carry exclusive context and suffix outputs.
    An unassigned but oriented lane is retained for downstream extension.
    """

    reason: str
    targets: tuple = ()
    lane: tuple | None = None
    role: paired_roles.Roles | None = None
    context: paired_projection.Context | None = None
    suffix: tuple | None = None
    direct_target: int | None = None
    constant_scores: tuple = ()


def project(a, b):
    """A common reference interval must give a unique shift at both ends."""
    first, last = max(a.r0, b.r0), min(a.r1, b.r1)
    if last <= first:
        return None
    x, y, u, v = (_query_position(hit, pos) for pos in (first, last) for hit in (a, b))
    if None not in (x, y, u, v) and x - y == u - v:
        return x - y
    return None


def _single_lane(groups):
    variable, joining = groups
    common = {s.chain for s, _ in variable} & {s.chain for s, _ in joining}

    def expand(rows):
        return [
            (s, h, None, h.score) for s, h in rows if not common or s.chain in common
        ]

    return expand(variable), expand(joining), {}, ()


class Search:
    def __init__(self, survey, preset, reference_hash):
        self.survey = survey
        self.rebind = Rebind(survey)
        self.preset = preset
        self.engine = Engine(survey, preset, reference_hash)
        self.minimum = preset.minimum_alignment_score
        self.relative = self.engine.rules.variable.relative
        self.limits = (
            self.engine.rules.variable.limit,
            self.engine.rules.joining.limit,
        )
        self.single_d = single_diversity.single_scorer(survey.pan)

    def _constant_scores(self, targets, constants):
        """Keep oriented C scores before the worker reuses its search buffers."""
        if len(targets) == 1:
            constants = (single_constant.screen(constants[0], self.preset),)
        names = sorted(set().union(*constants))
        return tuple(
            (
                "C",
                name,
                int(sum(side[name].score for side in constants if name in side)),
            )
            for name in names
        )

    def _result(self, reason, targets, lane, role, constants):
        ctx = suffix = direct_target = None
        scores = ()
        if role.direct:
            suffix = contig_capture.capture(
                role, targets, lane, paired_direct=paired_direct, fr3=self.survey.fr3
            )
            direct_target = 0
            if len(targets) == 2:
                direct_target = paired_direct.inspect_lane(
                    role.source, targets, lane, minimum=0, fr3=self.survey.fr3
                ).target
            scores = self._constant_scores(targets, constants)
        elif role.parts:
            ctx = paired_projection.capture(
                role.source,
                lane,
                targets,
                role,
                constant_hits=constants,
                constant_refs=self.survey.constant_refs,
            )
            ctx = single_constant.context(ctx, self.preset)
        else:
            if role.status == "terminal" and lane[0] and len(lane[1]) == 1:
                scores = self._constant_scores(targets, constants)
            return Inspection(role.status, targets, lane, constant_scores=scores)
        return Inspection(
            reason, targets, lane, role, ctx, suffix, direct_target, scores
        )

    def _single(self, i, merged, rng, reason):
        engine = self.engine
        engine.surfaces.clear()
        hits = search.replay((merged,), engine, None, rng).merged
        views = (merged, merged.reverse())
        scored = []
        for groups, view, cs in zip(hits, views, engine.surfaces, strict=True):
            lane = _single_lane(groups)
            constant = paired_routing.top_constant(cs)[0]
            d = self.single_d(lane, view, cs)
            scored.append(
                (paired_routing.score_lane(lane, constant, d), constant, d, lane)
            )
        role = merged_roles.decide(i, views, scored, self.minimum, limits=self.limits)
        winner = max(range(2), key=lambda k: scored[k][0])
        total, _, _, lane = scored[winner]
        targets = (views[winner],)
        if role.status in {"low", "no_hits", "no_point"}:
            return Inspection(role.status, targets)
        groups = tuple(
            paired_order.single_hits(rows, total, self.minimum, n)
            for rows, n in zip(lane[:2], self.limits, strict=True)
        )
        lane = normalize_hits.postprocess((*groups, {}, ()), targets)
        if role.status == "unresolved":
            role = trimmed_roles._recover(
                role, lane, targets, paired=paired_roles, kinds="VJ"
            )
        return self._result(reason, targets, lane, role, engine.surfaces[winner])

    def inspect(self, i, seq1, qual1, seq2, qual2, *, stats=None):
        """Expose the normalized V/J lane, selected target(s) and assembly inputs."""
        a = prepare(seq1, qual1, self.preset)
        b = prepare(seq2, qual2, self.preset)
        if stats is not None:
            stats.record_reads((a, b))
        rng = self.rebind.rng(a.sequence, b.sequence)
        merged = overlap(a, b, self.preset)
        if merged is not None:
            return self._single(i, merged, rng, "early")

        engine = self.engine
        engine.surfaces.clear()
        lanes = search.replay((a, b), engine, lambda *_: None, rng).paired
        if not any(v or j for v, j, _, _ in lanes):
            return Inspection("empty")
        views = ((a, b.reverse()), (b, a.reverse()))
        ds = tuple(
            diversity(self.survey.pan, lane, pair)
            for lane, pair in zip(lanes, views, strict=True)
        )
        route, lane = paired_routing.route(
            lanes,
            views,
            engine.surfaces,
            ds,
            self.survey.fr3,
            project,
            read_consensus.identity,
            minimum=self.minimum,
            relative=self.relative,
            threshold=self.preset.minimum_mate_identity,
        )
        targets = views[route.index]
        if route.reason == "merged":
            merged = projected_pair.projected_consensus(
                targets, route.offset, consensus
            )
            # This search continues the same random stream after both V/J/C passes.
            return self._single(i, merged, rng, "project_" + route.family)
        if route.reason not in {"paired", "conflict"}:
            if route.reason == "unsupported":
                raise ValueError("Missing full coordinates on paired evidence")
            return Inspection(route.reason, targets)
        lane = normalize_hits.postprocess(lane, targets)
        role = paired_roles.classify(i, lane, targets, fr3=self.survey.fr3)
        if role.unanchored:
            role = trimmed_roles._recover(
                role,
                lane,
                targets,
                paired=paired_roles,
                kinds="VJ",
                fr3=self.survey.fr3,
            )
        constants = engine.surfaces[route.index]
        if route.reason == "conflict" and route.family == "C":
            constants = [dict(row) for row in constants]
            constants[route.discard].pop(paired_routing.constant_winner(constants))
        return self._result(route.reason, targets, lane, role, constants)

    def classify(self, i, seq1, qual1, seq2, qual2):
        """Accept zero-based IDs, str bases and decoded Phred bytes."""
        out = self.inspect(i, seq1, qual1, seq2, qual2)
        return out.role, out.context, out.suffix


def build_search(panel, preset, reference):
    """Build the human RNA mapper from the selected reference only."""
    key = library_id(reference, preset.library_name)
    return Search(Survey(panel, preset, reference), preset, key)
