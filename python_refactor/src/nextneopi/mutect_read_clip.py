"""Remove end-repair artifacts before Mutect2 activity and local assembly."""

from copy import copy


_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
_MATCH_BASES = 5


def _cigar_offset(read, coordinate):
    position = read.reference_start - read.query_alignment_start
    offset = 0
    for operator, size in read.cigartuples:
        consumes_query = operator in (0, 1, 4, 7, 8)
        if operator in (0, 2, 3, 4, 7, 8):
            if position <= coordinate < position + size:
                return offset + (coordinate - position if consumes_query else 0), operator
            position += size
        if consumes_query:
            offset += size
    return None


def mate_overlap(mate, read):
    """Return the overlapping query slices in soft-start order."""
    first, second = mate, read
    if mate.reference_start - mate.query_alignment_start >= read.reference_start - read.query_alignment_start:
        first, second = read, mate
    start = _cigar_offset(first, second.reference_start)
    if first.reference_end <= second.reference_start or start is None or start[1] == 4:
        return None
    offset1, offset2 = start[0], second.query_alignment_start
    size = min(first.query_alignment_end - offset1, second.query_alignment_end - offset2)
    return (first, second, offset1, offset2, size) if size > 0 else None


def clip_palindromic_end(read, fetch_reference, contig: str, length: int):
    if (not read.is_paired or not read.is_proper_pair or not read.template_length or read.mate_is_unmapped
            or read.is_reverse == read.mate_is_reverse):
        return read
    cigar = read.cigartuples
    upstream = read.template_length > 0
    tail = 0 if upstream else -1
    op, clipped = cigar[tail]
    if op not in (1, 4):
        return read
    if read.is_reverse:
        if read.reference_end <= read.next_reference_start + 1:
            return read
        boundary = read.next_reference_start - 1
    else:
        if read.reference_start > read.next_reference_start + read.template_length:
            return read
        boundary = read.reference_start + abs(read.template_length)
    compare_length = min(clipped + _MATCH_BASES, read.query_length)
    if upstream:
        start, stop = boundary - compare_length, boundary
        sequence = read.query_sequence[:compare_length]
        if start < read.reference_start:
            return read
    else:
        start, stop = boundary + 1, boundary + 1 + compare_length
        sequence = read.query_sequence[-compare_length:]
        if stop > read.reference_end:
            return read
    if start < 0 or stop > length:
        return read
    expected = fetch_reference(contig, start, stop).upper().translate(_COMPLEMENT)
    matches = sum(a == b for a, b in zip(sequence[::-1], expected, strict=True))
    if 10 * matches < 9 * compare_length:
        return read

    trimmed = copy(read)
    selected = slice(clipped, None) if upstream else slice(None, -clipped)
    trimmed.query_sequence = read.query_sequence[selected]
    trimmed.query_qualities = read.query_qualities[selected]
    cigar[tail] = (5, clipped)
    trimmed.cigartuples = cigar
    for field in ("BI", "BD", "OQ"):
        if read.has_tag(field):
            original = read.get_tag(field)
            if len(original) == read.query_length:
                trimmed.set_tag(field, original[selected])
    return trimmed
