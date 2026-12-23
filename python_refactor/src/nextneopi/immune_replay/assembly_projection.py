"""Project accepted RNA assembly hits after canonicalizing their indel paths.

The o.va assembler queries o.vb first. Only after the N-overlap checks does
it call VDJCAlignments.a(Set) on linear-scoring genes. The current RNA
adapter uses raw V/J trim ends for those checks and reads the projected
feature coordinates only afterwards. Keep those two coordinate sets separate.
"""

from functools import lru_cache


def project(targets, center, result, boundary, *, normalize_hits, linear=("V", "J")):
    """Return the normal nine fields, preserving original trim ends and rank."""
    variables, joining, v, j = result
    if not v or not j:
        return ()
    a, b = v[0], j[0]
    x = variables[center].get(a)
    y = joining[center].get(b)
    if x is None or y is None:
        return ()
    sequence = targets[center]

    def normalized(kind, gene, hit):
        if kind not in linear or not ("D" in hit.path or "I" in hit.path):
            return hit
        return normalize_hits._normalize(gene, hit, sequence)

    begin = boundary(normalized("V", a, x), a.anchor) if a.anchor is not None else None
    end = (
        boundary(normalized("J", b, y), b.anchor + 3) if b.anchor is not None else None
    )
    return (
        a.name,
        b.name,
        x.q1,
        y.q0,
        begin,
        end,
        a.anchor is not None and x.r1 >= a.anchor - 3,
        b.anchor is not None and y.r0 <= b.anchor + 6,
        tuple(s.name for s in v),
    )


def make_realign(
    rebind, edges, preset, boundary, *, assembly_realign, normalize_hits, search=None
):
    """Drop-in replacement for assembly_realign.make_realign in the audit worker."""
    survey = rebind.survey
    rules = tuple(assembly_realign.Rule.read(preset, survey, k) for k in "VJ")
    linear = tuple(k for k in "VJ" if survey.pan.read_rules[k].scoring[3] is None)
    lookup = survey.search if search is None else search

    @lru_cache(maxsize=60000)
    def realign(targets, center):
        result = assembly_realign.query(
            targets,
            rebind.rng,
            lookup,
            rebind.scope,
            survey=survey,
            edges=edges,
            rules=rules,
        )
        return project(
            targets,
            center,
            result,
            boundary,
            normalize_hits=normalize_hits,
            linear=linear,
        )

    return realign
