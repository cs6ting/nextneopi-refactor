"""Accumulate a same-base secondary observation once before conflict resolution."""


def add_mate_quality(peers, vi, ji, left, right, cdr, quality):
    if not hasattr(peers, "allowed"):
        return quality
    if vi == ji or len(cdr) != len(quality):
        raise ValueError("Invalid overlap")
    result = None
    for i, source, marker, side in (
        (ji, right, peers.upstream, "V"),
        (vi, left, peers.downstream, "J"),
    ):
        if i not in peers.allowed:
            continue
        target = marker[i]
        if target[0] != i or target[2] != side:
            raise ValueError("Conflicting secondary source")
        seq, q, anchor = target[3], target[4], target[7]
        if seq == source or len(seq) != len(q) or not 0 <= anchor <= len(seq):
            continue
        shift = anchor if side == "V" else anchor - len(cdr)
        lo = max(0, -shift)
        hi = min(len(cdr), len(seq) - shift)
        if hi <= lo or cdr[lo:hi] != seq[lo + shift : hi + shift]:
            continue
        if result is None:
            result = bytearray(quality)
        for k in range(lo, hi):
            result[k] = min(45, result[k] + q[k + shift])
    return bytes(result) if result is not None else quality
