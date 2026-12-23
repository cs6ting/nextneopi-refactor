"""Filter single-target C hits before partial assembly.

The single-target aligner clones the C mapper and overrides its absolute
and relative score cutoffs. Paired alignments still use the nested mapper
settings. This adapter supports existing RNA caches when the nested search
is at least as permissive as the single-target settings. It cannot recover
hits excluded by the mapper, alter the seed draws, or re-evaluate directions.
"""

from dataclasses import replace

from nextneopi.immune_seeded_alignment import float32


def _minimum(best, preset):
    settings = dict(preset.external_parameters)
    absolute = settings["align.parameters.cParameters.minSumScore"]
    relative = settings["align.parameters.cParameters.relativeMinScore"]
    # Mapper scores and the configured fraction are JVM floats. Both are
    # widened to double before multiplication and compared without rounding.
    return max(float32(absolute), float32(best) * float32(relative))


def screen(hits, preset):
    """Keep ordered C mapper output for one target, preserving cutoff ties."""
    if not hits:
        return {}
    minimum = _minimum(max(h.score for h in hits.values()), preset)
    return {name: h for name, h in hits.items() if h.score >= minimum}


def context(ctx, preset):
    """Apply the single-target threshold to a captured partial before assembly."""
    if ctx is None or len(ctx.targets) != 1:
        return ctx
    (target,) = ctx.targets
    top = max((h.alignment.score for h in target.hits if h.kind == "C"), default=None)
    if top is None:
        return ctx
    minimum = _minimum(top, preset)
    keep = tuple(
        h for h in target.hits if h.kind != "C" or h.alignment.score >= minimum
    )
    if len(keep) == len(target.hits):
        return ctx
    return replace(ctx, targets=(replace(target, hits=keep),))
