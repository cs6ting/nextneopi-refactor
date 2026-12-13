"""Project candidate indel paths into the SNV pileup."""

from copy import copy
from functools import lru_cache
from itertools import combinations
from math import comb, log

from .strelka_indel_path import (
    IndelEdit, IndelPath, cigar_indel_edits, compound_alt_paths, joint_alt_paths, mapped_path_score, paths_with_background,
    pinned_path,
)


def _match_blocks(path: IndelPath, begin: int, end: int):
    """Yield reference and query starts of consecutive projected matches."""
    if path.projection is None and path.cigar is not None and not path.background:
        ref, query = path.start, 0
        for op, length in path.cigar:
            if op in (0, 7, 8):
                left = max(query, begin)
                right = min(query + length, end, query + path.end - ref)
                if left < right:
                    yield ref + left - query, left, right - left
            if op in (0, 1, 4, 7, 8):
                query += length
            if op in (0, 2, 3, 7, 8):
                ref += length
        return
    points = {path.start, path.end}
    for index, edit in enumerate(path.background):
        left, right = edit.start, edit.end
        for previous in reversed(path.background[:index]):
            left, right = previous.unproject(left), previous.unproject(right)
        points.update((left, right))
    if path.projection is not None:
        _, _, cut, deleted, _ = path.projection
        right = cut + deleted
        for edit in reversed(path.background):
            cut, right = edit.unproject(cut), edit.unproject(right)
        points.update((cut, right))
    cuts = sorted(point for point in points if path.start <= point <= path.end)
    for ref, stop in zip(cuts, cuts[1:]):
        query = path.query_offset(ref)
        # A projected deletion has no corresponding query coordinates.
        if query < 0:
            continue
        left, right = max(query, begin), min(query + stop - ref, end)
        if left < right:
            yield ref + left - query, left, right - left


def project_cigar(path: IndelPath, query_length: int, bounds: tuple[int, int] | None = None
                  ) -> tuple[int, list[tuple[int, int]]] | None:
    """Convert a chosen haplotype projection to an aligned reference CIGAR."""
    cigar: list[tuple[int, int]] = []

    def append(op: int, length: int) -> None:
        if length:
            if cigar and cigar[-1][0] == op:
                cigar[-1] = op, cigar[-1][1] + length
            else:
                cigar.append((op, length))

    begin, end = bounds if bounds is not None else (0, query_length)
    start = previous_ref = previous_query = -1
    for position, query, length in _match_blocks(path, begin, end):
        if start < 0:
            start = position
            append(4, query)
        else:
            if query <= previous_query:
                return None
            append(2, position - previous_ref - 1)
            append(1, query - previous_query - 1)
        append(0, length)
        previous_ref, previous_query = position + length - 1, query + length - 1
    if start < 0:
        return None
    append(4, query_length - previous_query - 1)
    return start, cigar


def _unambiguous_bounds(path: IndelPath, placements: tuple[IndelPath, ...], query_length: int) -> tuple[int, int] | None:
    # Keep conflicts within the alignment and clip conflicting ends.
    if len(placements) <= 1:
        return None
    shared = list(_match_blocks(path, 0, query_length))
    for other in placements:
        if other is path:
            continue
        matches = list(_match_blocks(other, 0, query_length))
        intersected = []
        for ref, query, length in shared:
            for other_ref, other_query, other_length in matches:
                if query - ref != other_query - other_ref:
                    continue
                left, right = max(ref, other_ref), min(ref + length, other_ref + other_length)
                if left < right:
                    intersected.append((left, query + left - ref, right - left))
        if not intersected:
            return None
        shared = intersected
    return (min(query for _, query, _ in shared),
            max(query + length for _, query, length in shared)) if shared else None


def _alignment_preference(cigar, candidate_count):
    # Candidate membership belongs to the enumerated allele even when a
    # read has a base error in its inserted sequence.
    query = indel_positions = inserted = deleted = segments = 0
    for operation, length in cigar:
        if operation not in (0, 7, 8):
            segments += 1
        if operation in (1, 2):
            indel_positions += query
            inserted += length if operation == 1 else 0
            deleted += length if operation == 2 else 0
        if operation in (0, 1, 4, 7, 8):
            query += length
    return segments, -candidate_count, inserted, deleted, indel_positions


def _unroll_edges(start, cigar):
    matches = [index for index, (op, _) in enumerate(cigar) if op in (0, 7, 8)]
    if not matches:
        return None
    normalized = []
    for index, (op, length) in enumerate(cigar):
        leading = index < matches[0]
        if leading or index > matches[-1]:
            if op == 2:
                if leading:
                    start += length
                continue
            if op in (1, 4):
                if leading:
                    start -= length
                op = 0
        if op in (0, 7, 8):
            op = 0
        if normalized and normalized[-1][0] == op:
            normalized[-1] = op, normalized[-1][1] + length
        else:
            normalized.append((op, length))
    return start, tuple(normalized)


@lru_cache(maxsize=512)
def _bounded_compounds(ordered: tuple[IndelEdit, ...], read_length: int):
    """Generate compatible compound candidates under the release's search limits."""
    count = len(ordered)
    if not 3 <= count <= read_length * .15:
        return ()
    limit = 1 + 2 * count + 4 * comb(count, 2)
    compatible = []
    for length in range(3, min(5, count) + 1):
        limit += 2 ** length * comb(count, length)
        if limit > 5000:
            break
        compatible.extend(group for group in combinations(ordered, length)
                          if not any(left.conflicts(right) for left, right in zip(group, group[1:])))
    return tuple(compatible)


def _has_overlong_indel(cigar):
    return any(op in (1, 2) and length > 49 for op, length in cigar[1:-1])


def realign_read(read, reference: bytes, offset: int, edits: tuple[IndelEdit, ...], *,
                 required_edit: IndelEdit | None = None, include_compound_pins: bool = False,
                 realignment_range: tuple[int, int] | None = None):
    """Select a pileup alignment or the top-scoring alignment for a reachable indel."""
    input_cigar = read.cigartuples
    if not input_cigar or any(op not in (0, 1, 2, 4, 5, 7, 8) for op, _ in input_cigar):
        return None
    if _has_overlong_indel(input_cigar):
        return None
    bases = read.query_sequence.upper().encode()
    qualities = bytes(read.query_qualities)
    normalized = _unroll_edges(read.reference_start - offset, input_cigar)
    if normalized is None:
        return None
    start, normalized_cigar = normalized
    end = start + sum(length for op, length in normalized_cigar if op in (0, 2))
    if not 0 <= start < end <= len(reference):
        return None
    original = tuple(cigar_indel_edits(start + offset, normalized_cigar, bases))
    if required_edit is None and not original and any(op == 1 for op, _ in normalized_cigar):
        unfiltered = tuple(cigar_indel_edits(start + offset, normalized_cigar, bases, keep_ambiguous=True))
        if len(unfiltered) == 1 and unfiltered[0].inserted == b"N" and not unfiltered[0].deleted:
            original = unfiltered
    known = set(edits)
    normal_edits = {edit: edit.left_normalize(reference, offset) for edit in original
                    if offset <= edit.start <= edit.end <= offset + len(reference)}
    unknown = sum(edit not in known for edit in normal_edits.values())
    # The input zone extends to a full read length on both ends. An internal
    # insertion can shorten the mapped span and otherwise hide a candidate.
    zone_start, zone_end = min(start, end - len(bases)), max(end, start + len(bases))
    relevant = [edit for edit in edits if edit.start < zone_end + offset and edit.end > zone_start + offset]
    if not relevant:
        return None
    best_score = mapped_path_score(reference, start, normalized_cigar, bases, qualities) + unknown * log(1e-5)
    original_path = IndelPath(best_score, start, end, 0, cigar=normalized_cigar)
    best = original_path
    placements = [original_path]
    known_counts = {id(original_path): len(original) - unknown}
    parent_anchors = {}
    parent_paths = {}

    def remember(paths, candidate_count):
        for path in paths:
            known_counts[id(path)] = candidate_count
        placements.extend(paths)

    def save_anchor(members, choices):
        if required_edit is not None and required_edit not in members:
            parent_paths.setdefault(members, []).extend(choices)
        candidate = max(choices, key=lambda path: path.score, default=None)
        previous = parent_anchors.get(members)
        if candidate is not None and (previous is None or candidate.score > previous.score):
            parent_anchors[members] = candidate

    observed_insertion = 0
    if len(original) == 1 and not original[0].deleted and all(op in (0, 1, 7, 8) for op, _ in input_cigar):
        observed_insertion = len(original[0].inserted)
    for index, edit in enumerate(relevant):
        local = IndelEdit(edit.start - offset, edit.deleted, edit.inserted)
        allele_placements = []
        crosses_start = local.start < start < local.end
        # Removing the input insertion while holding the start can move the
        # right anchor used by a deletion that crosses the input start.
        right_anchor = end + observed_insertion if crosses_start else end
        # Keeping the original end pinned is a separate valid toggle.
        original_anchor = ((start, end),) if required_edit is None and right_anchor != end else ()
        if (required_edit is None and len(original) == 1 and original[0].inserted
                and not original[0].deleted and edit.inserted and not edit.deleted
                and original[0].start == edit.start and original[0] != edit):
            # Remove the observed insertion with the end pinned, then add the
            # competing insertion with the parent alignment's start pinned.
            original_anchor += ((end - len(bases), end),)
        alt = pinned_path(bases, qualities, local.apply(reference), start, right_anchor, local.start,
                          local.deleted, len(local.inserted), placements=allele_placements,
                          other_anchors=original_anchor)
        remember(allele_placements, 1)
        if required_edit is not None:
            save_anchor((edit,), allele_placements)
        paths = [alt]
        if original:
            for breakpoint in {local.start, local.end}:
                paths.append(pinned_path(bases, qualities, reference, start, end, breakpoint, 0, 0,
                                         placements=placements))
        for background, normalized in normal_edits.items():
            if background.conflicts(edit) or normalized.conflicts(edit):
                continue
            _, with_background = paths_with_background(
                bases, qualities, reference, start, end, local,
                IndelEdit(background.start - offset, background.deleted, background.inserted),
                (0, 0), 0.0 if normalized in known else log(1e-5))
            paths.append(with_background)
            if with_background is not None:
                remember((with_background,), 1 + (normalized in known))
                edit_pair = tuple(sorted((edit, normalized if normalized in known else background)))
                save_anchor(edit_pair, (with_background,))
            if required_edit is None and normalized != background and normalized in known:
                normalized_local = IndelEdit(normalized.start - offset, normalized.deleted, normalized.inserted)
                canonical = joint_alt_paths(bases, qualities, reference, start, end, local, normalized_local)
                paths.extend(canonical)
                remember(canonical, 2)
        for upstream in relevant[:index]:
            if upstream.conflicts(edit) or upstream in normal_edits:
                continue
            other = IndelEdit(upstream.start - offset, upstream.deleted, upstream.inserted)
            pair_anchor = end + observed_insertion if crosses_start or other.start < start < other.end else end
            joint = joint_alt_paths(bases, qualities, reference, start, pair_anchor, local, other)
            if required_edit is None and pair_anchor != end and other.deleted and local.deleted:
                # Replacing the input insertion with two deletions can keep
                # the original right pin rather than the insertion-free pin.
                joint += joint_alt_paths(bases, qualities, reference, start, end, local, other)
            if required_edit is None and original and (other.deleted or local.deleted):
                # Applying the later change first retains the alternate pin
                # produced while replacing the input alignment's edits.
                joint += joint_alt_paths(bases, qualities, reference, start, pair_anchor, other, local)
            if (required_edit is None and len(original) == 1 and other.deleted and not other.inserted
                    and not local.deleted and local.inserted and not original[0].deleted
                    and original[0].start == edit.start and original[0] != edit):
                # Replacing a competing insertion may expose the reference
                # start from its ungapped parent to the adjacent deletion.
                joint += compound_alt_paths(bases, qualities, reference, start, end, (other, local), 0.0,
                                            other_anchors=((end - len(bases), end),))
            # An insertion next to the left anchor can move the first toggle's right anchor.
            # Keep the original endpoint available when scoring the combined path.
            if (include_compound_pins and other.inserted and not other.deleted and local.deleted
                    and 0 < other.start - start <= len(other.inserted)):
                joint += compound_alt_paths(bases, qualities, reference, start, end, (other, local), 0.0)
            paths.extend(joint)
            remember(joint, 2)
            save_anchor((upstream, edit), joint)
        for path in paths:
            if path is not None and path.score > best_score + 1e-7:
                best, best_score = path, path.score
    # An alignment pinned at one end can extend far enough to reach another edit.
    first = min(path.start for path in placements) + offset
    last = max(path.end for path in placements) + offset
    discovered = {edit for edit in known.difference(relevant) if first < edit.end and edit.start < last}
    for edit in sorted(discovered):
        target = IndelEdit(edit.start - offset, edit.deleted, edit.inserted)
        for parent in relevant:
            if parent.conflicts(edit):
                continue
            background = IndelEdit(parent.start - offset, parent.deleted, parent.inserted)
            grown = joint_alt_paths(bases, qualities, reference, start, end, target, background,
                                    require_intersection=edit == required_edit)
            remember(grown, 2)
            save_anchor(tuple(sorted((edit, parent))), grown)
            for path in grown:
                if path.score > best_score + 1e-7:
                    best, best_score = path, path.score
    private = {edit for edit, normalized in normal_edits.items() if normalized not in known}
    compound_scores = {}
    available = tuple(sorted(set(relevant) | discovered | private))
    new_required_edit = required_edit is not None and required_edit in discovered
    compounds = _bounded_compounds(available, len(bases))
    if required_edit is None and 3 <= len(original) <= 5:
        # Keep the observed alignment edits while testing one or two additional toggles.
        retained = tuple(sorted(original))
        compatible = tuple(edit for edit in available if all(not edit.conflicts(other) for other in retained))
        expansions = (
            tuple(sorted((*retained, *added)))
            for count in (1, 2)
            for added in combinations(compatible, count)
            if all(not left.conflicts(right) for left, right in zip(added, added[1:]))
        )
        compounds = tuple(dict.fromkeys((*compounds, *expansions)))
    for compound_edits in compounds:
        if new_required_edit and required_edit in compound_edits:
            # Adjacency to one endpoint permits removal of a present edit.
            # Adding a newly reached edit requires a breakpoint inside a parent path.
            parent = tuple(edit for edit in compound_edits if edit != required_edit)
            if not any(path.start < point - offset < path.end
                       for path in parent_paths.get(parent, ())
                       for point in (required_edit.start, required_edit.end)):
                continue
        if all(edit in private for edit in compound_edits):
            continue
        local_edits = tuple(IndelEdit(edit.start - offset, edit.deleted, edit.inserted) for edit in compound_edits)
        penalty = sum(edit in private for edit in compound_edits) * log(1e-5)
        # Toggling another edit may use an endpoint reached by its parent alignment.
        anchors = {(start, end)}
        for subset in combinations(compound_edits, len(compound_edits) - 1):
            if parent := parent_anchors.get(subset):
                anchors.add((parent.start, parent.end))
        (left, right), *other_anchors = sorted(anchors)
        compound = compound_alt_paths(bases, qualities, reference, left, right, local_edits, penalty,
                                      other_anchors=tuple(other_anchors), scores=compound_scores)
        save_anchor(compound_edits, compound)
        remember(compound, sum(edit in known for edit in compound_edits))
        for path in compound:
            if path.score > best_score + 1e-7:
                best, best_score = path, path.score
    if (required_edit is not None and required_edit not in original
            and not any(required_edit in members for members in parent_anchors)):
        # A path can cross the requested breakpoint only after acquiring two or more other edits.
        for parent, paths in parent_paths.items():
            if len(parent) >= 5 or any(edit.conflicts(required_edit) for edit in parent):
                continue
            anchors = {(path.start, path.end) for path in paths
                       if any(path.start < point - offset < path.end
                              for point in (required_edit.start, required_edit.end))}
            if not anchors:
                continue
            members = tuple(sorted((*parent, required_edit)))
            local_edits = tuple(IndelEdit(edit.start - offset, edit.deleted, edit.inserted) for edit in members)
            penalty = sum(edit in private for edit in members) * log(1e-5)
            for left, right in sorted(anchors):
                for candidate in compound_alt_paths(bases, qualities, reference, left, right, local_edits,
                                                    penalty, scores=compound_scores):
                    save_anchor(members, (candidate,))
                    if candidate.score > best_score + 1e-7:
                        best, best_score = candidate, candidate.score
        if not any(required_edit in members for members in parent_anchors):
            return None
    if (required_edit is None and len(original) == 1 and unknown == 1
            and ((original[0].deleted and not original[0].inserted)
                 or (not original[0].deleted and original[0].inserted == b"N"))):
        # A private deletion or unresolved inserted base can be removed while
        # keeping either alignment endpoint pinned.
        for left in (start, end - len(bases)):
            right = left + len(bases)
            if 0 <= left < right <= len(reference):
                cigar = ((0, len(bases)),)
                score = mapped_path_score(reference, left, cigar, bases, qualities)
                placement = IndelPath(score, left, right, 0, cigar=cigar)
                remember((placement,), 0)
                if score > best_score + 1e-7:
                    best, best_score = placement, score
    if required_edit is None and 2 <= len(original) <= 5 and unknown == len(original):
        # A candidate can trigger search even when every input gap is private.
        # Dropping one private event still permits the others to explain the read.
        for retained in combinations(original, len(original) - 1):
            local = tuple(IndelEdit(edit.start - offset, edit.deleted, edit.inserted) for edit in retained)
            choices = compound_alt_paths(bases, qualities, reference, start, end, local, len(retained) * log(1e-5),
                                         scores=compound_scores)
            remember(choices, 0)
            for path in choices:
                if path.score > best_score + 1e-7:
                    best, best_score = path, path.score
    bounds = None
    if required_edit is None:
        if realignment_range is not None:
            left, right = realignment_range
            placements = [path for path in placements if left <= path.start + offset and path.end + offset <= right]
            if not placements:
                return None
            if best not in placements:
                best = max(placements, key=lambda path: path.score)
                best_score = best.score
        # Only the pileup alignment uses smoothing and ambiguous-end clipping.
        threshold = best_score - log(10)
        unique = {}
        for path in placements:
            if path.score < threshold:
                continue
            geometry = path.start, path.end, path.projection, path.background, path.cigar
            previous = unique.get(geometry)
            if previous is None or known_counts.get(id(path), 0) >= known_counts.get(id(previous), 0):
                unique[geometry] = path
        members = tuple(unique.values())
        if len(members) > 1:
            scored = []
            for path in members:
                projected = (start, normalized_cigar) if path is original_path else project_cigar(path, len(bases))
                if projected is not None:
                    preferred = _alignment_preference(projected[1], known_counts.get(id(path), 0))
                    scored.append((preferred, path))
            if scored:
                best = min(scored, key=lambda item: item[0])[1]
        bounds = _unambiguous_bounds(best, members, len(bases))
    if (projected := project_cigar(best, len(bases), bounds)) is None:
        return None
    new_start, cigar = projected
    if input_cigar[0][0] == 5:
        cigar.insert(0, input_cigar[0])
    if input_cigar[-1][0] == 5:
        cigar.append(input_cigar[-1])
    if new_start + offset == read.reference_start and cigar == input_cigar:
        return None
    aligned = copy(read)
    aligned.reference_start = new_start + offset
    aligned.cigartuples = cigar
    return aligned
