"""Target-coordinate overlap, consensus and N coverage for RNA partial assembly."""

from .assembly import Conflict, Match, Target


def align_offset(a, b):
    """Each alignment is (ref_start, ref_stop, map_reference_point)."""
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    if hi <= lo:
        return None
    start = a[2](lo), b[2](lo)
    end = a[2](hi), b[2](hi)
    if None in start or None in end:
        return None
    offset = start[0] - start[1]
    return offset if offset == end[0] - end[1] else None


def merge_at(first, second, offset, identity, cap=45):
    """Offset is the start of second in first. Preserve the physical left side on ties."""
    if offset < 0:
        return merge_at(second, first, -offset, identity, cap)
    n = min(len(first.seq) - offset, len(second.seq))
    if n <= 0:
        return None
    x, y = first.seq[offset : offset + n], second.seq[:n]
    errors = sum(a != b for a, b in zip(x, y))
    if 1.0 - errors / n < identity:
        raise Conflict("aligned targets have insufficient identity")
    seq = list(first.seq + second.seq[n:])
    q = bytearray(first.quality + second.quality[n:])
    for j in range(n):
        i = offset + j
        if seq[i] == second.seq[j]:
            q[i] = min(cap, q[i] + second.quality[j])
        else:
            if second.quality[j] > q[i]:
                seq[i] = second.seq[j]
            q[i] = max(1, abs(second.quality[j] - q[i]))
    marker = first.overlap
    if second.overlap is not None:
        if marker is not None:
            raise ValueError("two current overlap markers")
        marker = tuple(p + offset for p in second.overlap)
    return Match(Target("".join(seq), bytes(q), overlap=marker), 2 * n - 7 * errors)


def n_covered(target, v_end, j_begin, d_interval=None, minimum=7, share=0.65):
    """Subtract the D interval, then count only N bases inside the tracked overlap."""
    if target.overlap is None:
        return False
    lo, hi = target.overlap

    def covered(a, b):
        return max(0, min(hi, b) - max(lo, a))

    size = max(0, j_begin - v_end)
    inside = covered(v_end, j_begin)
    if d_interval is not None:
        x = max(v_end, d_interval[0])
        y = min(j_begin, d_interval[1])
        size -= max(0, y - x)
        inside -= covered(x, y)
    need = min(size, minimum)
    if inside < need or inside < size * share:
        return False
    return bool(need or (lo <= v_end - 1 < hi and lo <= j_begin < hi))


def quality_slice(left, right, shift, start, end, cap):
    """Coverage in donor coordinates, including a query with negative origin."""
    if not 0 <= start < end <= shift + len(right):
        raise ValueError("Invalid consensus bounds")
    output = bytearray()
    for pos in range(start, end):
        if pos < shift:
            output.append(left[pos])
        elif pos >= len(left):
            output.append(right[pos - shift])
        else:
            output.append(min(cap, left[pos] + right[pos - shift]))
    return bytes(output)
