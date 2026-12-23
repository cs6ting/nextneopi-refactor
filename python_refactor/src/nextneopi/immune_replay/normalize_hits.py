"""Normalize indels on the final linear-scored V and J alignments.

This is the alignment export step. Call once the winning orientation, mate
merger and all alignment filters have finished, before projecting features
or extracting assembly inputs. Candidate search uses the original paths.
"""

from copy import copy
from dataclasses import replace


def _shift_path(hit, reference, query):
    """Slide individual gap bases within equal runs, in mutation order."""
    r, q = hit.r0, hit.q0
    limit = r
    pieces = []
    for op in hit.path:
        if op != "=":
            pos = r
            if op in "ID":
                base = query[q] if op == "I" else reference[r]
                while pos > limit and reference[pos - 1] == base:
                    pos -= 1
            elif op != "X":
                raise ValueError("Unexpected alignment operation")
            pieces.extend(("=" * (pos - limit), op))
            # An insertion leaves the reference position available.
            limit = pos + (op != "I")
        r += op != "I"
        q += op != "D"
    if (r, q) != (hit.r1, hit.q1):
        raise ValueError("Inconsistent alignment path length")
    pieces.append("=" * (r - limit))
    return "".join(pieces)


def _anchor(hit, path, position):
    """Recompute the optional cached V prefix anchor under its original semantics."""
    if position is None or not hit.r0 <= position < hit.r1:
        return None
    r, q = hit.r0, hit.q0
    for op in path:
        if op != "I" and r == position:
            return None if op == "D" else q
        r += op != "I"
        q += op != "D"
    return None


def _normalize(gene, hit, target):
    if hit is None:
        return None
    if target is None:
        raise ValueError("Missing oriented target for alignment")
    if "I" not in hit.path and "D" not in hit.path:
        return hit
    path = _shift_path(hit, gene.sequence, target)
    if path == hit.path:
        return hit
    if hasattr(hit, "reference_end") and hasattr(hit, "anchor"):
        return replace(hit, path=path, anchor=_anchor(hit, path, gene.anchor))
    return replace(hit, path=path)


def _sequence(target):
    if isinstance(target, str):
        return target
    return target.sequence if hasattr(target, "sequence") else target[0]


def postprocess(lane, targets):
    """Copy a winning (V, J, edges, flags) lane for downstream annotation.

    targets holds one oriented merged read or two oriented mates. Each target
    can be a read object, a sequence or a (sequence, quality) pair. Each hit
    row holds (gene, left alignment, right alignment or None, total score).
    Coordinates, scores, flags and ordering are preserved.
    """
    v, j, edges, flags = lane
    if len(targets) not in (1, 2):
        raise ValueError("Expected one or two oriented targets")
    first = _sequence(targets[0])
    second = _sequence(targets[1]) if len(targets) == 2 else None

    def normalized(rows):
        return [
            (gene, _normalize(gene, a, first), _normalize(gene, b, second), total)
            for gene, a, b, total in rows
        ]

    variables = normalized(v)
    updated = copy(edges)
    for gene, _, right, _ in variables:
        if right is not None and gene in updated:
            updated[gene] = right
    return variables, normalized(j), updated, flags
