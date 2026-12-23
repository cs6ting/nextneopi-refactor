"""Short tandem duplication rescue using the retained split-read lists."""

from ctypes import c_float


class DuplicationRate:
    """Count physical alignments once, before one alignment expands into several gene pairs."""

    def __init__(self, external):
        self.external = external
        self.pending = {}
        self.seen = set()
        self.total = self.duplicates = 0

    def add(self, first, second, marked):
        self.total += 1
        if self.external:
            self.duplicates += marked
        else:
            key = (second, first) if second[1] < first[1] else (first, second)
            self.duplicates += key in self.seen
            self.seen.add(key)

    def record(self, duplicate):
        """Count the actual physical filter outcome before annotation expansion."""
        self.total += 1
        self.duplicates += bool(duplicate)

    def observe_pair(self, hit, first, endpoint, duplicate):
        mate = self.pending.pop((hit, not first), None)
        if mate is None:
            self.pending[hit, first] = endpoint, duplicate
        else:
            self.add(endpoint, mate[0], duplicate or mate[1])

    def fraction(self):
        return c_float(self.duplicates / self.total).value if self.total else 0.0


def recover_tandem(evidence, reason, coverage, duplication_rate, limit, *, cleared=None):
    """Mutate a candidate only after both the support and corrected coverage gates pass."""
    if reason not in {"relative_support", "intragenic_exonic", "hairpin", "inconsistently_clipped", "mismatches"}:
        return False
    restored = evidence.itd_recovery or {}
    if evidence.itd_lists is None:
        count = len(evidence.split_reads.keys() - (evidence.count_only_splits or set())) + len(restored)
    else:
        # The gate counts vector entries. Clearing a shared object's filter
        # adds just one vote, even when several entries refer to it.
        count = sum(name in evidence.split_reads or (role, name) in restored
                    for role, group in enumerate(evidence.itd_lists) for name in group)
    if count < 10:
        return False
    depth = max(coverage)
    if count < limit and (depth < 0 or (depth > 0 and duplication_rate < 1
            and count / depth / c_float(1 - duplication_rate).value <= c_float(0.07).value)):
        return False
    for (role, name), (filter_name, anchors, spans) in restored.items():
        if cleared is not None:
            if (name, filter_name) in cleared:
                # An earlier gene assignment already cleared this filter.
                # The physical entry stays in the list with no second vote.
                continue
            cleared.add((name, filter_name))
        evidence.add(name, *anchors, spans=spans)
        evidence.filtered_fragments.discard((role, name))
        if evidence.duplicate_members:
            evidence.duplicate_members.discard((role, name))
        copies = evidence.itd_lists[role].count(name) if evidence.itd_lists is not None else 1
        evidence.discarded_reads[filter_name] -= copies
        if evidence.discarded_reads[filter_name] == 0:
            del evidence.discarded_reads[filter_name]
    if restored:
        evidence.split_rejections = [
            r for r in evidence.split_rejections if r[:2] not in restored or restored[r[:2]][0] != r[2]
            or r[:2] in evidence.filtered_fragments]
        evidence.itd_recovery = None
    evidence.exonic_support = True
    return True
