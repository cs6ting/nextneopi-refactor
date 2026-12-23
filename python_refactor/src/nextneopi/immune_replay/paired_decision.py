"""Resolve only unmerged pairs after orientation and overlap competition."""

from dataclasses import dataclass

from . import normalize_hits, paired_projection, paired_roles
from .paired_routing import Route, constant_winner


@dataclass(frozen=True)
class Decision:
    route: Route
    roles: paired_roles.Roles
    context: paired_projection.Context | None


def resolve(i, route, lane, targets, *, fr3, constants=None, constant_refs=None):
    """Preserve raw alignments for scoring, then normalize the selected lane once.

    The returned context contains full mates, including any unanchored side.
    Only the numeric fragment rows may be indexed as assembly candidates.
    A successful overlap must pass through the single-target search instead.
    """
    if route.reason in {"low", "empty", "points"}:
        return Decision(
            route, paired_roles.classify(i, None, None, accepted=False), None
        )
    if route.reason not in {"paired", "conflict"}:
        raise ValueError(f"Cannot classify a {route.reason} route as unmerged")
    if route.reason == "conflict" and route.family == "C" and constants is not None:
        if route.discard not in (0, 1):
            raise ValueError("A conflict must identify the weaker mate")
        constants = [dict(side) for side in constants]
        gene = constant_winner(constants)
        if gene is None or any(gene not in side for side in constants):
            raise ValueError("No shared constant alignment to withdraw")
        del constants[route.discard][gene]
    final = normalize_hits.postprocess(lane, targets)
    roles = paired_roles.classify(i, final, targets, fr3=fr3)
    ctx = None
    if roles.parts:
        ctx = paired_projection.capture(
            i,
            final,
            targets,
            roles,
            constant_hits=constants,
            constant_refs=constant_refs,
        )
    return Decision(route, roles, ctx)
