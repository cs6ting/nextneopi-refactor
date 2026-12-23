"""Score physical chimeric alignments before resolving their gene annotations."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field

from .fusion_reference import COMPLEMENT


def segment_score(segment, forward_bases, reference, genes, is_spliced):
    """Walk CIGAR in reference order. The caller supplies the full original read."""
    if segment.chrom not in reference.references:
        return 0
    bases = forward_bases.translate(COMPLEMENT)[::-1] if segment.reverse else forward_bases
    position, query, score = segment.start, 0, 0
    for size, op in segment.operations:
        if op in "SH":
            query += size
        elif op == "I":
            score -= 1
            query += size
        elif op == "D":
            score -= 1
            position += size
        elif op == "N":
            if not (is_spliced(segment.chrom, position, "downstream", genes)
                    and is_spliced(segment.chrom, position + size, "upstream", genes)):
                score -= 1
            position += size
        elif op in "M=X":
            if op == "=":
                score += size
            elif op == "M":
                target = reference.fetch(segment.chrom, position, position + size).upper()
                observed = bases[query:query + size]
                score += len(target) if observed == target else sum(a == b for a, b in zip(observed, target))
            query += size
            position += size
    return score


def alignment_score(reference, is_spliced, mate, primary, supplement=None):
    """Each main end is (segment, forward sequence, assigned genes)."""
    score = 0
    for arm in (mate, primary):
        if arm is not None:
            segment, bases, genes = arm
            score += segment_score(segment, bases, reference, genes, is_spliced)
    if supplement is not None:
        segment, genes = supplement
        split, bases, split_genes = primary
        score += segment_score(segment, bases, reference, genes, is_spliced)
        other, own = segment.edge(first=False), split.edge(first=True)
        if not (is_spliced(other.chrom, other.position, other.direction, genes)
                and is_spliced(own.chrom, own.position, own.direction, split_genes)):
            score -= 1
    return score


@dataclass(slots=True)
class AlignmentHit:
    score: int
    # A previously filtered alignment participates in scoring but cannot regain support.
    assignments: dict = field(default_factory=dict)
    pair: tuple | None = None
    # Reconstructed ITD segments have no separate supplementary BAM record.
    tandem: tuple | None = None
    side: int | None = None


def ranked_hits(clusters, support, rank):
    """Resolve each read by score, its strongest associated fusion, then the map's HI order."""
    counts = Counter(support)
    for hits in clusters.values():
        for hit in hits.values():
            counts.update(key for key, member in hit.assignments.items() if member is not None)

    for name, hits in clusters.items():
        def priority(item):
            hit_id, hit = item
            best = min((rank(key, counts[key]) for key in hit.assignments), default=None)
            return -hit.score, best is None, best, hit_id

        winner = min(hits.items(), key=priority)[0]
        for hit_id, hit in hits.items():
            yield name, int(hit_id.removesuffix("ITD")), hit, hit_id == winner


def original_qname(name):
    """Drop only the internal HI suffix. QNAME itself can contain commas."""
    return name.partition("\0")[0]


def physical_label(name, hit=1):
    if name.endswith("\0"):
        return name[:-1]
    qname, _, suffix = name.partition("\0")
    return f"{qname},{suffix or hit}"


class FusionHitGroups:
    """Keep HI and artificial ITD identities through recruitment and adjacent merging."""

    def __init__(self):
        self.hits = {}
        self.groups = defaultdict(list)
        self.references = ()
        self.unique_pairs = []
        self.rejected_mates = defaultdict(list)
        self.read_lengths = {}

    def pairs(self):
        yield from self.unique_pairs
        for token, (_, hi, hit) in self.hits.items():
            if hit.pair is not None:
                yield token, hi, hit

    def stage(self, clusters, candidates, references):
        self.references = tuple(references)
        for name, hits in clusters.items():
            for suffix, hit in hits.items():
                # BAM QNAMEs cannot contain NUL. Temporary keys preserve the
                # upstream QNAME,HI sorting and never leave the scoring stage.
                token = f"{name},{suffix}\0"
                self.hits[token] = name, int(suffix.removesuffix("ITD")), hit
                self.groups[name].append(token)
                if hit.pair is not None:
                    continue
                for key, member in hit.assignments.items():
                    if member is None:
                        continue
                    anchors, spans, _, _ = member
                    candidates[key].add(token, *anchors, spans=spans)

    def winners(self, candidates, rank):
        # A physical alignment can belong to more than one candidate. In
        # particular, a discordant pair can be recruited beyond its own seed.
        associated = defaultdict(set)
        counts = {}
        for key, evidence in candidates.items():
            counts[key] = evidence.split_total() + len(evidence.discordant_mates)
            for token in evidence.split_reads:
                if token in self.hits and token not in (evidence.count_only_splits or ()):
                    associated[token].add(key)
            for token in evidence.discordant_mates:
                if token in self.hits:
                    associated[token].add(key)
            # This is a physical-list lookup, including already filtered
            # members but excluding alignments removed by subsampling.
            for _, token in evidence.filtered_fragments or ():
                if token in self.hits:
                    associated[token].add(key)

        def priority(token):
            hit = self.hits[token][2]
            best = min((rank(key, counts[key]) for key in associated[token]), default=None)
            return -hit.score, best is None, best, token

        return {min(tokens, key=priority) for tokens in self.groups.values()}

    def resolve(self, candidates, merged, rank, *, filter_hits=True):
        canonical = self.winners(candidates, rank) if filter_hits else {min(group) for group in self.groups.values()}
        winners = canonical if filter_hits else set(self.hits)
        self.names = {}
        for token, (name, hi, hit) in self.hits.items():
            suffix = str(hi) + ("ITD" if hit.tandem else "")
            self.names[token] = name if token in canonical else f"{name}\0{suffix}"
        for key, evidence in candidates.items():
            initial = evidence.split_total() + len(evidence.discordant_mates)
            already_filtered = key in merged or evidence.premerge_filter is not None
            self._restore_metadata(evidence)
            copies = Counter(name for group in evidence.itd_lists for name in group) if evidence.itd_lists else {}
            for token in tuple(evidence.split_reads):
                if token not in self.hits:
                    continue
                _, hi, hit = self.hits[token]
                name = self.names[token]
                anchors = evidence.split_reads.pop(token)
                spans = evidence.anchor_spans.pop(token, None)
                role = anchors[2]
                transferred = token in (evidence.count_only_splits or ())
                if evidence.merged_split_names and token in evidence.merged_split_names:
                    evidence.merged_split_names.remove(token)
                    evidence.merged_split_names.add(name)
                if transferred:
                    evidence.count_only_splits.remove(token)
                    evidence.count_only_splits.add(name)
                if token in winners or transferred or already_filtered:
                    evidence.add(name, *anchors, spans=spans)
                    if transferred:
                        evidence.anchor_spans.pop(name, None)
                if transferred:
                    continue
                evidence.physical_multihits += copies.get(name, 1)
                evidence.select_hit(role, name, hi)
                if hit.tandem:
                    evidence.retain_tandem(role, name, hit.tandem)
                if token in winners:
                    member = hit.assignments.get(key)
                    if member is not None:
                        evidence.exonic_support |= member[2]
                    else:
                        evidence.exonic_support |= any(m and m[2] for m in hit.assignments.values())
                else:
                    if not already_filtered and copies.get(name, 1) > 1:
                        extra = list(evidence.extra_split_votes)
                        extra[role] -= copies[name] - 1
                        evidence.extra_split_votes = tuple(extra)
                    for _ in range(copies.get(name, 1)):
                        evidence.discard("multimappers", name, role)
            for token in tuple(evidence.discordant_mates):
                if token not in self.hits:
                    continue
                _, hi, _ = self.hits[token]
                name = self.names[token]
                evidence.discordant_mates.remove(token)
                evidence.physical_multihits += 1
                if token in winners or already_filtered:
                    evidence.discordant_mates.add(name)
                evidence.select_hit(2, name, hi)
                if token not in winners:
                    evidence.discard("multimappers", name, 2)
            if initial and not evidence.split_total() and not evidence.discordant_mates and not already_filtered:
                evidence.multimapper_exhausted = True
        return winners

    def _restore_metadata(self, evidence):
        names = self.names
        if evidence.itd_lists is not None:
            for group in evidence.itd_lists:
                # The first copy of a filtered token is counted below.
                filtered = [n for n in group if n in names and n not in evidence.split_reads]
                evidence.physical_multihits += len(filtered) - len(set(filtered))
            evidence.itd_lists = tuple(tuple(names.get(n, n) for n in group) for group in evidence.itd_lists)
        if evidence.readthrough_splits:
            evidence.readthrough_splits = {names.get(n, n) for n in evidence.readthrough_splits}
        if evidence.duplicate_members:
            evidence.duplicate_members = {(role, names.get(n, n)) for role, n in evidence.duplicate_members}
        if evidence.filtered_fragments:
            for role, token in evidence.filtered_fragments:
                if token in names:
                    _, hi, hit = self.hits[token]
                    evidence.physical_multihits += 1
                    evidence.select_hit(role, names[token], hi)
                    if hit.tandem:
                        evidence.retain_tandem(role, names[token], hit.tandem)
            evidence.filtered_fragments = {(role, names.get(n, n)) for role, n in evidence.filtered_fragments}
        if evidence.split_rejections:
            evidence.split_rejections = [(role, names.get(n, n), cause)
                                         for role, n, cause in evidence.split_rejections]
        for attr in ("strand_votes", "seed_spans", "itd_recovery", "readthrough_hits"):
            entries = getattr(evidence, attr)
            if entries:
                setattr(evidence, attr, {(role, names.get(n, n)): value for (role, n), value in entries.items()})
