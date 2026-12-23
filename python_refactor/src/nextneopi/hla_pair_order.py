"""Orient a resolved diploid pair using the original exon rank keys.

This does not participate in allele selection. Coverage and weights come from
the Python aligner, so a rank can differ from the external aligner's rank.
"""
from collections import defaultdict

from .hla_hd_dictionary import Region


class PrimaryRanks:
    def __init__(self, initial, regions=None):
        self.panels = defaultdict(list)
        if regions is not None:
            for region in regions:
                if region.kind == "exon" and region.gene in initial:
                    self.panels[region.gene].append(region)
        tracked = set(r for group in initial.values() for r in group)
        tracked.update(r for group in self.panels.values() for r in group)
        self.counts = {region: defaultdict(lambda: [0, 0, 0]) for region in tracked}
        self.extended = {r: defaultdict(lambda: [0, 0, 0]) for r in tracked} if regions is not None else {}

    def observe(self, hits, weights, lengths):
        if not any(exons for _, exons in hits) and not any(raw for raw, _ in hits):
            return
        self._count(self.counts, [raw for raw, _ in hits], weights, lengths)
        if self.extended and any(exons for _, exons in hits):
            # The native mapper also reports exact end matches supported by
            # the neighboring intron. Keep this evidence separate so it can
            # corroborate the direct calls without changing allele selection.
            self._count(self.extended, [{**raw, **exons} for raw, exons in hits], weights, lengths)

    @staticmethod
    def _count(counts, placements, weights, lengths):
        # Count.h accumulates each mate's integer-weighted read length,
        # not the aligned bases or the diploid union score. Each covered
        # base counts once even if several fragments hit the same position.
        for side, raw in enumerate(placements):
            mate = placements[1 - side] if len(placements) == 2 else {}
            for region in raw.keys() & counts.keys():
                gene = region.gene
                weight = weights[side].get(gene, 0)
                if not weight:
                    continue
                paired = len(placements) == 2 and weights[1 - side].get(gene, 0) > 0
                adjacent = paired and any(Region(gene, "intron", i) in mate
                                          for i in (region.number - 1, region.number))
                same = mate.get(region, {})
                amount = int(weight * lengths[side])
                for allele, (start, stop) in raw[region].items():
                    stat = counts[region][allele]
                    mask = ((1 << (stop - start)) - 1) << start
                    stat[0] |= mask
                    if paired and (adjacent or allele in same):
                        stat[1] |= mask
                    stat[2] += amount

    def rank(self, allele, targets, regions, *, extended=False, retry=False):
        counts = self.extended if extended else self.counts
        total = covered = paired = support = 0
        for region in targets:
            stat = counts[region].get(allele)
            if not stat or not stat[0] or allele not in regions[region]:
                return None
            total += len(regions[region][allele])
            covered += stat[0].bit_count()
            paired += stat[1].bit_count()
            support += stat[2]
        if not total or (2 * covered < total if retry else 4 * covered < 3 * total):
            return None
        return total - covered, total - paired, -support

    def expanded_pair(self, calls, targets, regions):
        """Recover the next rank panel only for a uniquely resolved two-level tree.

        Tree.h intersects the exons represented in every sequence-equivalent
        entry on both sides, then reranks on that larger panel. Stop here
        unless both child lists shrink to a single dictionary entry.
        """
        if not targets or len(calls) != 2 or calls[0] == calls[1]:
            return None
        panel = self.panels.get(targets[0].gene, ())
        if len(panel) <= len(targets):
            return None
        common = set.intersection(*(set(regions[r]) for r in targets))
        labels = {label: [] for label in calls}
        for allele in common:
            label = ":".join(allele.split(":")[:3])
            if label in labels:
                labels[label].append(allele)
        if any(len(names) != 1 for names in labels.values()):
            return None
        sides = tuple(labels[label][0] for label in calls)

        def signature(name, active):
            return tuple(regions[r][name] for r in active)

        parent = {signature(name, targets) for name in sides}
        if len(parent) != 2:
            return None
        linked = [name for name in common if signature(name, targets) in parent]
        if len(linked) == 2:
            return None
        active = tuple(sorted(r for r in panel if all(name in regions[r] for name in linked)))
        if len(active) <= len(targets):
            return None
        child = {signature(name, active) for name in sides}
        if sum(signature(name, active) in child for name in linked) != 2:
            return None
        return active, sides

    def _supplement(self, calls, targets, regions, left, right):
        """Return a direction only when all suballeles support one rank."""
        if not self.extended or not targets:
            return calls
        common = set.intersection(*(set(regions[r]) for r in targets))
        members = {name: [] for name in calls}
        for allele in common:
            name = ":".join(allele.split(":")[:3])
            if name in members:
                members[name].append(allele)
        if not all(members.values()):
            return calls

        def ranks(active, *, extended=True, retry=False):
            unique = []
            for names in members.values():
                values = {self.rank(a, active, regions, extended=extended, retry=retry) for a in names}
                if len(values) != 1 or None in values:
                    return None
                unique.extend(values)
            return tuple(unique)

        if not left or not right:
            # Tree.h retries at 50% coverage only when no first-pass
            # candidate qualifies. Do not lower the bar for just one side.
            evidence = ranks(targets)
            if evidence is None and not any(self.rank(a, targets, regions, extended=True) for a in common):
                evidence = ranks(targets, retry=True)
            raw = ranks(targets, extended=False, retry=True)
            if evidence and raw and evidence[1][0] < evidence[0][0] and raw[1][0] < raw[0][0]:
                return calls[::-1]
            return calls

        if len(left) != 1 or len(right) != 1:
            return calls
        a, b = next(iter(left)), next(iter(right))
        if a[0] != b[0]:
            return calls
        projected = ranks(targets)
        if not projected:
            return calls
        # Rank.h compares paired coverage before weighted support. Require
        # a matching preference in direct and intron-supported evidence.
        if a[1] != b[1]:
            if b[1] < a[1] and projected[0][0] == projected[1][0] and projected[1][1] < projected[0][1]:
                return calls[::-1]
            return calls
        if a != b or projected[0] != projected[1]:
            return calls

        # If both calls map to the very same parent sequence, Tree.h may
        # separate them only in the next shared panel. Require an unambiguous
        # child rank for each whole label, even with collapsed suballeles.
        def signature(name):
            return tuple(regions[r][name] for r in targets)
        parents = {signature(allele) for names in members.values() for allele in names}
        if len(parents) != 1:
            return calls
        linked = {a for a in common if signature(a) in parents}
        active = tuple(r for r in self.panels[targets[0].gene] if linked <= regions[r].keys())
        if len(active) > len(targets):
            child = ranks(active)
            if child and child[1] < child[0]:
                return calls[::-1]
        return calls

    def orient(self, calls, targets, regions):
        if len(calls) != 2 or calls[0] == calls[1] or not all(x.startswith("HLA-") for x in calls):
            return calls
        expanded = self.expanded_pair(calls, targets, regions)
        if expanded:
            active, sides = expanded
            left, right = (self.rank(name, active, regions) for name in sides)
            # Require agreement with direct support. Paired-only differences
            # are not sufficiently reliable in the projected native mapping.
            if left and right:
                keys = (left[0], left[2]), (right[0], right[2])
                if left < right and keys[0] < keys[1]:
                    return calls
                if right < left and keys[1] < keys[0]:
                    return calls[::-1]
        # A reported label may collapse multiple dictionary entries. Never
        # infer direction from an arbitrary member of an unresolved label.
        ranks = {label: set() for label in calls}
        for allele in self.counts[targets[0]] if targets else ():
            label = ":".join(allele.split(":")[:3])
            if label in ranks and (key := self.rank(allele, targets, regions)) is not None:
                ranks[label].add(key)
        left, right = (ranks[x] for x in calls)
        # The native aligner projects adjacent-intron support. The release
        # counts actual paired placements. A direction decided only by that
        # projection is not reliable if direct support disagrees or is tied.
        def direct(values):
            return [(missing, support) for missing, _, support in values]

        if (left and right and max(right) < min(left)
                and max(direct(right)) < min(direct(left))):
            return calls[::-1]
        return self._supplement(calls, targets, regions, left, right)
