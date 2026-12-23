"""Restore deterministic observation order at the boundary between alignment and assembly."""

from operator import itemgetter


def restore_order(parts, *, completed_rounds=0, ordinal=None):
    """Restore source order after asynchronous fragment extraction.

    At the initial checkpoint, read IDs identify original input order. Keep
    same-source fragments in target order. After a merge, read IDs no longer
    identify stream position. Keep stream order for every completed-round input.
    """
    if completed_rounds:
        return parts
    if ordinal is not None:
        if len(ordinal) != len(parts):
            raise ValueError("One (alignment row, target index) per fragment required")
        if len(set(ordinal)) != len(parts):
            raise ValueError("Nonunique ordering metadata")
        return [
            row
            for _, row in sorted(zip(ordinal, parts, strict=True), key=itemgetter(0))
        ]
    if any(parts[i - 1][0] > row[0] for i, row in enumerate(parts) if i):
        return sorted(parts, key=itemgetter(0))
    return parts
