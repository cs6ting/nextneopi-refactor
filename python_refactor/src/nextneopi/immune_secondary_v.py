"""Allow a second V observation to resolve a conflict only after strict search."""

from .immune_rna_anchors import PairedTargets


class SecondaryV(PairedTargets):
    def __init__(self, peers, parts):
        super().__init__(peers, peers.upstream, peers.downstream)
        dual = self.upstream.keys() & self.downstream.keys()
        eligible = {}
        for row in parts:
            if row[0] in dual:
                eligible.setdefault(row[0], []).append(row)
        self.allowed = {
            i
            for i, rows in eligible.items()
            if rows == [self.upstream[i], self.downstream[i]]
        }

    def rescue(self, left, ids, right, overlap, anchor):
        i = ids[0]
        if i not in self.allowed:
            return False
        other, _, v, start, _ = left
        junction = (v + right[overlap:])[start : len(v) - overlap + anchor]
        down = self.downstream.get(other[0])
        if down is not None:
            end = down[7]
            if not junction.endswith(down[3][max(0, end - len(junction)) : end]):
                return False
        up = self.upstream[i]
        obs = up[3][up[7] : up[7] + len(junction)]
        errors = sum(a != b for a, b in zip(obs, junction[: len(obs)], strict=True))
        return 0 < errors and errors * 100 <= 15 * len(obs)

    def reconcile(self, i, cdr, quality):
        if i not in self.allowed:
            return cdr, quality
        up = self.upstream[i]
        start = up[7]
        bases = up[3][start : start + len(cdr)]
        if cdr.startswith(bases):
            return cdr, quality
        result = list(cdr)
        scores = bytearray(quality)
        for k, (base, score) in enumerate(
            zip(bases, up[4][start : start + len(cdr)], strict=True)
        ):
            if base != result[k] and score >= scores[k]:
                result[k] = base
                scores[k] = score
        return "".join(result), bytes(scores)
