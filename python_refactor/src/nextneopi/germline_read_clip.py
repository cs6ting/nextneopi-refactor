"""Finalize the germline assembly reads and account for overlapping fragments."""

from dataclasses import replace

from .local_assembly import AssemblyRead, ReadFeatures
from .mutect_shards import _assembly_read_order, _indel_qualities, _source_reads


def _aligned_span(positions, first, last):
    for start_index in range(first, last):
        start = positions[start_index]
        if start is not None:
            break
    else:
        return None
    for stop_index in range(last - 1, start_index - 1, -1):
        if (stop := positions[stop_index]) is not None:
            return start, stop + 1
    return None


def _bounds_by_reference(positions, first, last, start, stop):
    # An insertion at a reference clipping boundary remains on the uncut side.
    for index in range(first, last):
        position = positions[index]
        if position is None:
            continue
        if position < start:
            first = index + 1
        elif position >= stop:
            return first, index
    return first, last


def _has_fragment_size(read, start, stop):
    return (read.template_length and read.is_paired and not read.mate_is_unmapped
            and read.is_reverse != read.mate_is_reverse
            and (stop > read.next_reference_start + 1 if read.is_reverse
                 else start <= read.next_reference_start + read.template_length))


def _clip_assembly_read(read, sample, start, stop):
    cigar = read.cigartuples
    contiguous = len(cigar) == 1 and cigar[0][0] in (0, 7, 8)
    if contiguous:
        positions = range(read.reference_start, read.reference_end)
        first, last = 0, len(positions)
    else:
        positions = read.get_reference_positions(full_length=True)
        first, last = read.query_alignment_start, read.query_alignment_end
    qualities = read.query_qualities
    # Restore soft clips for a defined fragment, then trim the low-quality tails
    # before recalculating the adaptor boundary at the new alignment start.
    if not contiguous and _has_fragment_size(read, read.reference_start, read.reference_end):
        positions[:first] = range(read.reference_start - first, read.reference_start)
        positions[last:] = range(read.reference_end, read.reference_end + len(positions) - last)
        first, last = max(0, first - read.reference_start), len(positions)
    while first < last and qualities[first] <= 9:
        first += 1
    while first < last and qualities[last - 1] <= 9:
        last -= 1
    if contiguous:
        if first >= last:
            return None
        left, right = positions.start + first, positions.start + last
    else:
        span = _aligned_span(positions, first, last)
        if span is None:
            return None
        left, right = span
    if _has_fragment_size(read, left, right):
        if read.is_reverse:
            boundary = read.next_reference_start - 1
            if left <= boundary < right:
                start = max(start, boundary + 1)
        else:
            boundary = left + abs(read.template_length)
            if left <= boundary < right:
                stop = min(stop, boundary)
    if left < start or right > stop:
        if contiguous:
            left, right = max(left, start), min(right, stop)
            if left >= right:
                return None
            first, last = left - positions.start, right - positions.start
        else:
            first, last = _bounds_by_reference(positions, first, last, start, stop)
            span = _aligned_span(positions, first, last)
            if span is None:
                return None
            left, right = span
    retained_qualities = bytes(qualities[first:last])
    first_operation, first_count = cigar[0]
    last_operation, last_count = cigar[-1]
    kept = positions[first:last]
    if not contiguous:
        kept = tuple(kept)
    features = ReadFeatures(read.mapping_quality, read.template_length, read.is_reverse,
                            int(read.is_read1 == read.is_reverse), read.reference_start, read.next_reference_start,
                            kept, retained_qualities, read.flag, read.next_reference_id,
                            first + (first_count if first_operation == 5 else 0),
                            len(positions) - last + (last_count if last_operation == 5 else 0))
    indels = None
    if read.has_tag("BI") or read.has_tag("BD"):
        indels = tuple(_indel_qualities(read, tag)[first:last] for tag in ("BI", "BD"))
    return AssemblyRead(read.query_sequence[first:last].upper().encode(), retained_qualities,
                        sample, read.query_name, left, right, features, indels)


def _adjust_fragment_qualities(reads):
    pending = {}
    for index, read in enumerate(reads):
        features = read.features
        # A nominal mate start beyond the clipped end cannot form a fragment pair.
        if (features.flags & 9) != 1 or not 0 <= features.mate_start < read.stop:
            continue
        key = read.sample, read.name
        partner = pending.pop(key, None)
        if partner is None:
            pending[key] = index
            continue
        left, right = (partner, index) if reads[partner].start < read.start else (index, partner)
        first, second = reads[left], reads[right]
        if first.stop <= second.start:
            continue
        first_offset, _ = first.features.reference_offset(second.start)
        second_offset, _ = second.features.reference_offset(second.start)
        first_stop, _ = first.features.reference_offset(first.stop - 1)
        second_stop, _ = second.features.reference_offset(second.stop - 1)
        shared_length = min(first_stop - first_offset, second_stop - second_offset) + 1
        first_qualities, second_qualities = bytearray(first.qualities), bytearray(second.qualities)
        for offset in range(shared_length):
            i, j = first_offset + offset, second_offset + offset
            if first.bases[i] == second.bases[j]:
                first_qualities[i] = min(first_qualities[i], 20)
                second_qualities[j] = min(second_qualities[j], 20)
            else:
                first_qualities[i] = second_qualities[j] = 0
        reads[left] = replace(first, qualities=bytes(first_qualities))
        reads[right] = replace(second, qualities=bytes(second_qualities))


def germline_assembly_reads(source, sample, contig, start, stop, length):
    """Return the sorted, clipped reads for one padded assembly region."""
    clipped = []
    for read in _source_reads(source, contig, start, stop, length, 1):
        if (assembly_read := _clip_assembly_read(read, sample, start, stop)) is not None:
            clipped.append(assembly_read)
    clipped.sort(key=_assembly_read_order)
    _adjust_fragment_qualities(clipped)
    return tuple(clipped)
