"""Resolve competing orientations after a successful alignment-based mate merge."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Support:
    v: int | None = None
    j: int | None = None
    c: int = 0
    d: int = 0
    v_point: bool = False
    j_point: bool = False

    def total(self, include_c=True, include_d=True):
        value = (self.v or 0) + (self.j or 0)
        if include_c and self.j is not None:
            value += self.c
        if include_d and self.v is not None and self.j is not None:
            value += self.d
        return value


@dataclass(frozen=True)
class Decision:
    index: int | None
    score: int
    outcome: str


def resolve(options, minimum, *, include_c=True, include_d=True, require_part=True):
    """Keep the first maximum, then reject an ineligible winner without fallback."""
    winner = None
    score = 0
    for index, option in enumerate(options):
        current = option.total(include_c, include_d)
        if winner is None or current > score:
            score = current
            winner = index
    if winner is None:
        return Decision(None, 0, "no_hits")
    selected = options[winner]
    if selected.v is None and selected.j is None:
        return Decision(None, 0, "no_hits")
    if score < minimum:
        return Decision(winner, score, "below_minimum")
    if require_part and not (selected.v_point or selected.j_point):
        return Decision(winner, score, "no_cdr3_part")
    return Decision(winner, score, "accepted")


def projection_role(begin, end, v_end, j_start):
    """Classify a sole target. A complete junction cannot serve as a donor."""
    if begin is not None and end is not None:
        return "direct" if begin < end else "invalid"
    if v_end is not None and j_start is not None and v_end <= j_start:
        return "terminal"
    if end is not None and j_start is not None and j_start <= end:
        return "J"
    if begin is not None and v_end is not None and begin <= v_end:
        return "V"
    return "unresolved"


def ranked_hits(hits, *, score, reference):
    """Order exported evidence by score and reference ID within one library.

    This changes the selected annotation after scoring. It does not rearrange
    the V/J queries or alter which draws the search engine consumes.
    """
    return sorted(hits, key=lambda hit: (-score(hit), reference(hit)))


def paired_points(v_stop, v_anchor, j_start, j_anchor):
    """Check paired reference limits. j_anchor is the start of the conserved codon."""
    return (v_stop is not None and v_anchor is not None and v_stop >= v_anchor + 3) or (
        j_start is not None and j_anchor is not None and j_start <= j_anchor
    )
