"""Recheck discordant end-only complete calls against recoverable mate consensus."""

from nextneopi.immune_seed_fast import Well19937c, merged_read_seed
from nextneopi.immune_seed_sampling import REVERSAL
from nextneopi.immune_seeded_alignment import _query_position


def consensus_conflict(row, original, targets, validator):
    side, merged, _trim, ends, _raw, consensus = original
    if not merged or not targets or not consensus:
        return False
    j, v = targets[-2:]
    if (
        j[:2] != row[:2]
        or v[:2] != row[:2]
        or v[3] != j[3]
        or v[3][v[7] : j[7]] != row[2]
    ):
        return False
    reverse = consensus.translate(REVERSAL)[::-1]
    if side < 0:
        if v[3] in (consensus, reverse):
            return False
        x, y = ends
        choices = [x, y.translate(REVERSAL)[::-1], y, x.translate(REVERSAL)[::-1]]
        matches = [i for i, z in enumerate(choices) if z == v[3]]
        if len(matches) != 1:
            return False
        side = matches[0]
    if side not in (0, 1, 2, 3):
        return False
    rng = Well19937c(merged_read_seed(consensus))
    variable, joining = validator._orientation_hits(consensus, rng)
    if side in (2, 3):
        variable, joining = validator._orientation_hits(reverse, rng)
    valid = [(s, h) for s, h in variable if s.chain == row[1]]
    if not valid or any(
        s.anchor is not None and _query_position(h, s.anchor) is not None
        for s, h in valid
    ):
        return False
    right = [h for s, h in joining if s.chain == row[1]]
    return not right or valid[0][1].q1 <= right[0].q0
