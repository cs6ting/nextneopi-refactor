"""Weighted HLA allele-pair scoring over dictionary sequence units."""

from collections import Counter, defaultdict
from contextlib import ExitStack
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import ceil, fsum, isclose, prod
from pathlib import Path

from pysam import FastxFile

from .hla_diploid import _frequency_table, _name_key, _UNTYPED
from .hla_pair_order import PrimaryRanks
from .hla_hd_dictionary import Region, load_hla_regions, split_gene_targets


_K = 8
_LONG_K = 16
_REVERSE = bytes.maketrans(b"ACGTN", b"TGCAN")


def _has_padded_exon_overlap(covered, read_length):
    # The release allows up to 70% reference padding and uses --ml 25.
    return covered >= 25 and 10 * covered >= 3 * read_length


def _complete_short_exon(covered, exon_length, read_length):
    return covered == exon_length and _has_padded_exon_overlap(covered, read_length)


class RegionAligner:
    """Find majority-length exon or intron matches with free flanking bases."""

    def __init__(self, regions):
        self.regions = regions
        self.phase_retry_genes = frozenset()
        sequence_regions = defaultdict(lambda: defaultdict(set))
        self.terminal_templates = {}
        for region, records in regions.items():
            for allele, sequence in records.items():
                sequence_regions[sequence][region].add(allele)
            lengths = {len(sequence) for sequence in records.values()} if region.kind == "exon" else set()
            if len(lengths) > 1:
                by_length = {length: defaultdict(list) for length in lengths}
                for allele, sequence in records.items():
                    by_length[len(sequence)][sequence].append(allele)
                self.terminal_templates[region] = sorted(by_length.items())
        self.sequence_regions = sequence_regions
        self.targets = tuple(sequence_regions)
        self.members = tuple(sequence_regions.values())
        self.seed_indexes = lru_cache(maxsize=2)(self._seed_index)
        self.index = self.seed_indexes(_K)
        self.best = lru_cache(maxsize=256)(self._best)

    def _seed_index(self, size):
        index = defaultdict(list)
        for number, sequence in enumerate(self.targets):
            for position in range(len(sequence) - size + 1):
                seed = sequence[position:position + size]
                if not seed.translate(None, b"ACGT"):
                    index[seed].append((number, position))
        return index

    def _candidate_offsets(self, query):
        overlap = (len(query) + 1) // 2
        # An overlap of four tile widths contains at least three complete
        # tiles. With at most two mismatches, one of those tiles is exact.
        if overlap >= 4 * _LONG_K:
            size = stride = _LONG_K
        else:
            # A qualifying shorter overlap contains one of three exact runs.
            size, stride = min(_K, overlap // 3), 1
        if not size:
            return ((target, offset) for target, reference in enumerate(self.targets) if len(reference) >= overlap
                    for offset in range(overlap - len(query), len(reference) - overlap + 1))
        index = self.index if size == _K else self.seed_indexes(size)
        return sorted({(target, position - offset) for offset in range(0, len(query) - size + 1, stride)
                       for target, position in index.get(query[offset:offset + size], ())})

    def _best(self, read: bytes):
        best_scores = {}
        matches = defaultdict(dict)
        flanks = {}
        for query in dict.fromkeys((read, read.translate(_REVERSE)[::-1])):
            for target, offset in self._candidate_offsets(query):
                reference = self.targets[target]
                first = max(0, offset)
                last = min(len(reference), offset + len(query))
                length = last - first
                majority = 2 * length > len(query)
                if 2 * length < len(query) and not _complete_short_exon(length, len(reference), len(query)):
                    continue
                target_bases, read_bases = reference[first:last], query[first - offset:last - offset]
                mismatches = 0
                if target_bases != read_bases or b"N" in target_bases:
                    for a, b in zip(target_bases, read_bases, strict=True):
                        mismatches += a != b or a == ord("N")
                        if mismatches > 2:
                            break
                if mismatches > 2:
                    continue
                for region, alleles in self.members[target].items():
                    if (region.kind == "exon" and mismatches) or (region.kind == "intron" and not majority):
                        continue
                    score = length - 6 * mismatches, -mismatches
                    for allele in alleles:
                        key = region, allele
                        previous = best_scores.get(key)
                        if previous is not None and score < previous:
                            continue
                        if previous is None or score > previous:
                            best_scores[key] = score
                            matches[region][allele] = first, last
                            flanks.pop(key, None)
                        if region.kind == "intron":
                            if offset < 0:
                                left = Region(region.gene, "exon", region.number)
                                exon = self.regions.get(left, {}).get(allele, b"")
                                boundary = -offset
                                clipping = query[:boundary]
                                if query[boundary:boundary + 2] == b"GT" and exon.endswith(clipping):
                                    _extend_supported_exon(flanks.setdefault(key, {}), left,
                                                           len(exon) - len(clipping), len(exon))
                            if offset + len(query) > len(reference):
                                right = Region(region.gene, "exon", region.number + 1)
                                exon = self.regions.get(right, {}).get(allele, b"")
                                boundary = len(reference) - offset
                                clipping = query[boundary:]
                                if query[boundary - 2:boundary] == b"AG" and exon.startswith(clipping):
                                    _extend_supported_exon(flanks.setdefault(key, {}), right, 0, len(clipping))
        self._restore_short_exon_matches(matches, len(read))
        exons = {region: alleles.copy() for region, alleles in matches.items() if region.kind == "exon"}
        clipped_ends = set()
        for (intron, allele), mapped in flanks.items():
            for region, (first, last) in mapped.items():
                if allele not in matches.get(region, ()):
                    _extend_supported_exon(exons.setdefault(region, {}), allele, first, last)
                template = self.regions[region][allele]
                # The observed flank identifies this exon sequence even for
                # alleles whose neighboring intron has not been deposited.
                if region.gene in self.phase_retry_genes:
                    for equivalent in self.sequence_regions[template][region] - self.regions[intron].keys():
                        if equivalent not in matches.get(region, ()):
                            _extend_supported_exon(exons.setdefault(region, {}), equivalent, first, last)
                if first == 0:
                    clipped_ends.add((region, False, template[:last]))
                if last == len(template):
                    clipped_ends.add((region, True, template[first:]))
        for region, suffix, clip in sorted(clipped_ends):
            self._project_shared_exon_end(region, suffix, clip, matches.get(region, {}), exons)
        return matches, exons

    def _restore_short_exon_matches(self, matches, read_length):
        # An exact hit on a longer exon can also reach the same end of a
        # shorter template, with additional reference padding at that end.
        for region in matches.keys() & self.terminal_templates.keys():
            mapped = matches[region]
            templates = self.regions[region]
            anchors = {(templates[allele], first, last) for allele, (first, last) in mapped.items()}
            for template, first, last in sorted(anchors):
                for length, by_sequence in self.terminal_templates[region]:
                    if length >= len(template):
                        break
                    for offset in (0, len(template) - length):
                        start, stop = max(0, first - offset), min(length, last - offset)
                        if _has_padded_exon_overlap(stop - start, read_length):
                            for allele in by_sequence.get(template[offset:offset + length], ()):
                                _extend_supported_exon(mapped, allele, start, stop)

    def _project_shared_exon_end(self, region, suffix, clip, direct_matches, exons):
        # Rematch the intron-anchored clipped bases against exon templates
        # at the same boundary, even if their adjacent intron did not map.
        templates = self.regions[region]
        sizes = {len(template) for template in templates.values()}
        if len(sizes) != 1:
            return
        length = next(iter(sizes))
        start, stop = (length - len(clip), length) if suffix else (0, len(clip))
        for allele in templates.keys() - direct_matches.keys():
            if templates[allele][start:stop] == clip:
                _extend_supported_exon(exons.setdefault(region, {}), allele, start, stop)


def _extend_supported_exon(flanks, region, start, stop):
    old_start, old_stop = flanks.get(region, (0, 0))
    if stop - start > old_stop - old_start:
        flanks[region] = start, stop


def _read_alignments(aligner, read, min_length, trim_ratio):
    sequence = read.sequence.upper().encode("ascii")
    if len(sequence) < min_length:
        return {}, {}
    matches = aligner.best(sequence)
    if matches[0] or trim_ratio == 1:
        return matches
    shortest = max(min_length, ceil(len(sequence) * trim_ratio))
    for remaining in range(len(sequence) - 1, shortest - 1, -1):
        trimmed = len(sequence) - remaining
        hits, exons = defaultdict(dict), defaultdict(dict)
        for start in range(trimmed + 1):
            aligned, supported = aligner.best(sequence[start:start + remaining])
            for target, source in ((hits, aligned), (exons, supported)):
                for region, intervals in source.items():
                    for allele, (first, last) in intervals.items():
                        _extend_supported_exon(target[region], allele, first, last)
        if hits:
            return hits, exons
    return matches


def _recover_opposite_terminal_mates(aligner, mates, hits):
    """Complete a short exon when one read already anchors it to an adjacent intron."""
    result = list(hits)
    for side, read in enumerate(mates):
        mapped, supported = hits[side]
        other_mapped, other_supported = hits[1 - side]
        candidates = {}
        for region, alleles in other_supported.items():
            if region.gene not in aligner.phase_retry_genes or region in mapped:
                continue
            adjacent = {Region(region.gene, "intron", region.number - 1),
                        Region(region.gene, "intron", region.number)}
            if not adjacent.intersection(other_mapped):
                continue
            additions = {}
            overlaps = {}
            sequence = read.sequence.upper().encode("ascii")
            reverse = sequence.translate(_REVERSE)[::-1]
            for allele, (start, stop) in alleles.items():
                reference = aligner.regions[region][allele]
                if len(reference) >= len(sequence) or (not start and stop == len(reference)):
                    continue
                if allele in other_mapped.get(region, {}):
                    continue
                prefix = stop == len(reference) and start > 0
                if not prefix and start != 0:
                    continue
                key = reference, prefix
                if key not in overlaps:
                    cap = min((len(sequence) - 1) // 2, len(reference))
                    overlaps[key] = next((size for size in range(cap, 24, -1)
                                          if _has_padded_exon_overlap(size, len(sequence))
                                          and any((oriented.endswith(reference[:size]) if prefix
                                                   else oriented.startswith(reference[-size:]))
                                                  for oriented in (sequence, reverse))), 0)
                size = overlaps[key]
                needed = start if prefix else len(reference) - stop
                if size > needed:
                    additions[allele] = (0, size) if prefix else (len(reference) - size, len(reference))
            if additions:
                candidates[region] = additions
        if candidates:
            new_support = supported.copy()
            for region, alleles in candidates.items():
                new_support[region] = {**supported.get(region, {}), **alleles}
            result[side] = {**mapped, **candidates}, new_support
    return result


def _weights(hits, region_sizes):
    per_gene = defaultdict(list)
    for region, alleles in hits.items():
        per_gene[region.gene].append(len(alleles) / region_sizes[region])
    values = {gene: prod(proportions) for gene, proportions in per_gene.items()}
    total = fsum(values.values())
    return {gene: value / total for gene, value in values.items()} if total else {}


def _mate_scores(hits, paired: bool, region_sizes, *, gene_weights=None, references=None, read_lengths=()):
    weights = (gene_weights if gene_weights is not None else [_weights(mapped, region_sizes) for mapped, _ in hits])
    for region in sorted(set().union(*(exons for _, exons in hits))):
        if paired:
            weight = min(side.get(region.gene, 0.0) for side in weights)
        else:
            weight = weights[0].get(region.gene, 0.0)
        if not weight:
            # Keep a full, exact short-exon match from one end when its mate
            # has no match at this locus.
            if paired and references is not None:
                for side, (raw, _) in enumerate(hits):
                    side_weight = weights[side].get(region.gene, 0.0)
                    if not side_weight:
                        continue
                    read_length = read_lengths[side]
                    direct = {
                        allele: side_weight * last
                        for allele, (first, last) in raw.get(region, {}).items()
                        if first == 0 and 2 * last < read_length
                        and _complete_short_exon(last, len(references[region][allele]), read_length)
                    }
                    if direct:
                        yield region, "single", direct
            continue
        reads = [exons.get(region, {}) for _, exons in hits]
        for alleles in reads:
            if alleles:
                yield region, "single", {allele: weight * (last - first) for allele, (first, last) in alleles.items()}
        if paired:
            overlaps = {}
            for allele in reads[0].keys() & reads[1].keys():
                first, last = reads[0][allele]
                start, stop = reads[1][allele]
                overlap = max(0, min(last, stop) - max(first, start))
                overlaps[allele] = weight * (last - first + stop - start - overlap)
            if overlaps:
                yield region, "paired", overlaps


def _initial_fragment_votes(region, hits, weight):
    left, right = (exons.get(region, {}) for _, exons in hits)
    votes = {}
    for allele in left.keys() & right.keys():
        first, last = left[allele]
        start, stop = right[allele]
        if min(last, stop) > max(first, start):
            bases = abs(first - start) + abs(last - stop)
        else:
            bases = last - first + stop - start
        votes[allele] = int(weight * bases)

    for side, alleles in enumerate((left, right)):
        mate_regions, _ = hits[1 - side]
        if any(mate.kind == "exon" and mate.gene == region.gene for mate in mate_regions):
            continue
        adjacent = (Region(region.gene, "intron", region.number - 1),
                    Region(region.gene, "intron", region.number))
        if any(intron in mate_regions for intron in adjacent):
            for allele, (start, stop) in alleles.items():
                votes.setdefault(allele, int(weight * (stop - start)))
    return tuple(sorted((allele, bases) for allele, bases in votes.items() if bases))


def _single_end_primary_hits(hits, gene_weights, regions, read_lengths, initial):
    for side, weights in enumerate(gene_weights):
        if len(weights) != 1 or gene_weights[1 - side]:
            continue
        raw, exons = hits[side]
        read_length = read_lengths[side]
        for region in exons.keys() & initial.keys():
            placements = []
            for allele, (start, stop) in exons[region].items():
                length = len(regions[region][allele])
                if start and stop != length:
                    continue
                # These complete short matches already contribute through
                # the single-ended branch of _mate_scores.
                if (2 * length < read_length and allele in raw.get(region, {})
                        and _complete_short_exon(stop - start, length, read_length)):
                    continue
                placements.append((allele, start, stop))
            if placements:
                yield region, tuple(sorted(placements))


def _evidence(aligner, reads: tuple[Path, ...], region_sizes, min_length: int, trim_ratio: float = 1.0,
              *, covered_exons=None, initial_pair_votes=None, primary_direct_reads=None,
              short_independent_reads=None, single_end_initial=None, primary_ranks=None):
    evidence = defaultdict(Counter)
    with ExitStack() as stack:
        files = [stack.enter_context(FastxFile(str(path))) for path in reads]
        for mates in zip(*files, strict=True):
            if len(mates) == 2 and _name_key(mates[0].name) != _name_key(mates[1].name):
                raise ValueError("HLA-HD FASTQ mates have different names")
            hits = [_read_alignments(aligner, read, min_length, trim_ratio) for read in mates]
            paired = len(mates) == 2
            if paired and aligner.phase_retry_genes:
                hits = _recover_opposite_terminal_mates(aligner, mates, hits)
            gene_weights = [_weights(mapped, region_sizes) for mapped, _ in hits]
            read_lengths = tuple(len(read.sequence) for read in mates)
            if primary_ranks is not None:
                primary_ranks.observe(hits, gene_weights, read_lengths)
            if paired and single_end_initial is not None:
                for region, placements in _single_end_primary_hits(
                    hits, gene_weights, aligner.regions, read_lengths, single_end_initial,
                ):
                    single_end_initial[region][placements] += 1
            supported_regions = set()
            for region, kind, weights in _mate_scores(
                hits, paired, region_sizes, gene_weights=gene_weights, references=aligner.regions, read_lengths=read_lengths,
            ):
                evidence[region.gene][region.number, kind, tuple(sorted(weights.items()))] += 1
                if short_independent_reads is not None and paired and not all(
                    side.get(region.gene, 0.0) for side in gene_weights
                ):
                    short_independent_reads[region.gene].update(weights)
                if covered_exons is not None and region in covered_exons:
                    supported_regions.add(region)
            for region in supported_regions:
                coverage = covered_exons[region]
                for raw, matched_exons in hits:
                    for allele, (start, stop) in matched_exons.get(region, {}).items():
                        interval = ((1 << (stop - start)) - 1) << start
                        coverage[allele] = coverage.get(allele, 0) | interval
                    if primary_direct_reads is not None and region in primary_direct_reads and region in raw:
                        primary_direct_reads[region].add(frozenset(raw[region]))
                if paired and initial_pair_votes is not None and region in initial_pair_votes:
                    weight = min(side.get(region.gene, 0.0) for side in gene_weights)
                    if weight and (votes := _initial_fragment_votes(region, hits, weight)):
                        initial_pair_votes[region][votes] += 1
    return evidence


def _initial_exons(gene, available, selected):
    if selected is None:
        selected = {2, 3} if gene in {"A", "B", "C"} else {2}
    return set(available) & selected or set(available)


def _has_rankable_coverage(regions, initial, covered_exons):
    # HLA-HD first ranks candidates at 75% coverage of the initial exons,
    # then retries at 50% when the first pass finds no candidate.
    if not initial:
        return False
    lengths_by_region = []
    for region in initial:
        sequences = regions[region]
        lengths = Counter(map(len, sequences.values()))
        valid = {length for length, count in lengths.items() if count * 100 >= len(sequences)}
        lengths_by_region.append({allele: len(sequence) for allele, sequence in sequences.items()
                                  if len(sequence) in valid})
    for allele in min(lengths_by_region, key=len):
        lengths = [records.get(allele) for records in lengths_by_region]
        if None in lengths:
            continue
        covered = sum(covered_exons[region].get(allele, 0).bit_count() for region in initial)
        if covered * 2 >= sum(lengths):
            return True
    return False


def _initial_rank_candidates(alleles, evidence, regions, initial, covered_exons, *, primary_direct_reads=None):
    """Prune fully explained initial candidates while retaining informative later exons."""
    initial_numbers = {region.number for region in initial}
    observations, later_reads = defaultdict(list), defaultdict(int)
    for index, ((exon, _, weights), copies) in enumerate(evidence.items()):
        for allele, weight in weights:
            if weight <= 0:
                continue
            if exon in initial_numbers:
                observations[allele].append((index, weight * copies))
            else:
                later_reads[allele] |= 1 << index

    groups = defaultdict(list)
    ranks = {}
    for allele in alleles:
        if not observations[allele] or any(allele not in regions[region] for region in initial):
            continue
        uncovered = sum(len(regions[region][allele]) - covered_exons[region].get(allele, 0).bit_count()
                        for region in initial)
        signature = tuple(observations[allele])
        rank = uncovered, -fsum(weight for _, weight in signature)
        groups[signature].append(allele)
        ranks[signature] = min(rank, ranks.get(signature, rank))

    survivors = []
    for signature in sorted(groups, key=ranks.__getitem__):
        reads = frozenset(index for index, _ in signature)
        future = 0
        for allele in groups[signature]:
            future |= later_reads[allele]
        # Use primary coverage and distinct support before considering
        # auxiliary exons. Preserve equivalent labels for finer resolution.
        members = groups[signature]
        labels = {_report_allele(allele) for allele in members}
        uncovered = ranks[signature][0]
        if any(
            reads < stronger and (
                not (future & ~other_future)
                or (uncovered > stronger_uncovered and not labels.intersection(other_labels))
            )
            for stronger, other_future, _, stronger_uncovered, other_labels in survivors
        ):
            continue
        survivors.append((reads, future, members, uncovered, labels))
    retained = [allele for _, _, members, _, _ in survivors for allele in members]
    represented = {allele for allele in retained if all(covered_exons[region].get(allele, 0) for region in initial)}
    if represented:
        # Prefer candidates observed in every initial exon. An otherwise sparse
        # candidate can still distinguish itself in an auxiliary exon.
        supported_later = 0
        for allele in represented:
            supported_later |= later_reads[allele]
        retained = [allele for allele in retained if allele in represented or later_reads[allele] & ~supported_later]
    retained = _prune_primary_coverage_candidates(
        retained, observations, regions, initial, covered_exons, primary_direct_reads, tuple(evidence),
    )
    # With several initial exons, resolve one-sided normalized read support
    # among the coverage-ranked candidates before selecting the best pair.
    if len(initial) < 2:
        return retained
    uncovered = {
        allele: sum(len(regions[region][allele]) - covered_exons[region].get(allele, 0).bit_count()
                    for region in initial) for allele in retained
    }
    candidates = []
    for allele in sorted(retained, key=uncovered.__getitem__):
        label = _report_allele(allele)
        if any(_report_allele(other) == label for other in candidates) and any(
            4 * covered_exons[region].get(allele, 0).bit_count() < 3 * len(regions[region][allele])
            for region in initial
        ):
            # A sparse suballele can still reveal another copy of the same
            # three-field label through an independently informative exon.
            candidates.append(allele)
            continue
        if not any(
            uncovered[stronger] < uncovered[allele]
            and _report_allele(stronger) != _report_allele(allele)
            and _predominant_allele((stronger, allele), evidence, initial_numbers) == stronger
            for stronger in candidates
        ):
            candidates.append(allele)
    return candidates


def _prune_primary_coverage_candidates(alleles, observations, regions, initial, covered_exons,
                                      primary_direct_reads, evidence_keys):
    missing, enough = {}, set()
    for allele in alleles:
        length = sum(len(regions[region][allele]) for region in initial)
        covered = sum(covered_exons[region].get(allele, 0).bit_count() for region in initial)
        missing[allele] = length - covered
        if 4 * missing[allele] <= length:
            enough.add(allele)
    if not enough:
        return alleles

    # At the release's 75% primary coverage tier, preserve sparse candidates
    # with independent primary support or a shared three-field reporting label.
    reads = {allele: {index for index, _ in observations[allele]} for allele in alleles}
    supported = set().union(*(reads[allele] for allele in enough))
    labels = {_report_allele(allele) for allele in enough}
    retained = [
        allele for allele in alleles
        if allele in enough or reads[allele] - supported or _report_allele(allele) in labels
    ]

    # Sort.h suppresses a partly uncovered terminal extension and also
    # ranks equivalent coverage by support. A complete longer template
    # survives unless a complete shorter one adds independent direct reads.
    # Adjacent-intron support participates in diploid scoring.
    complete = [allele for allele in retained if not missing[allele]]
    if not complete:
        return retained
    if primary_direct_reads is not None:
        if all(region not in primary_direct_reads for region in initial):
            return retained
        reads = defaultdict(set)
        signatures = (signature for region in initial for signature in primary_direct_reads.get(region, ()))
        for index, signature in enumerate(signatures):
            for allele in signature:
                reads[allele].add(index)
    def stronger_independent_evidence(allele, short):
        first, second = dict(observations[allele]), dict(observations[short])
        for kind in ("single", "paired"):
            longer = fsum(first[i] for i in first.keys() - second.keys() if evidence_keys[i][1] == kind)
            shorter = fsum(second[i] for i in second.keys() - first.keys() if evidence_keys[i][1] == kind)
            if longer <= shorter:
                return False
        return True

    return [
        allele for allele in retained if not any(
            reads[allele]
            and _is_terminal_extension(allele, short, regions, initial)
            and ((missing[allele] and reads[allele] <= reads[short])
                 or (primary_direct_reads is not None and reads[allele] < reads[short]
                     and not stronger_independent_evidence(allele, short)))
            for short in complete
        )
    ]


def _is_terminal_extension(allele, short, regions, initial):
    lengths_differ = False
    for region in initial:
        sequence, terminal = regions[region][allele], regions[region][short]
        if not (sequence.startswith(terminal) or sequence.endswith(terminal)):
            return False
        lengths_differ |= len(sequence) > len(terminal)
    return lengths_differ


def _find_pairs(alleles, evidence, targets, *, previous=None):
    # Group alleles with the same evidence before evaluating all pairs.
    observations = [(exon, weights, count) for (exon, _, weights), count in evidence.items() if exon in targets]
    signatures = {allele: {} for allele in alleles}
    for index, (_, weights, count) in enumerate(observations):
        for allele, weight in weights:
            if allele in signatures:
                signatures[allele][index] = weight * count
    grouped = defaultdict(list)
    for allele, signal in signatures.items():
        grouped[tuple(signal.items())].append(allele)
    signals = {signature: dict(signature) for signature in grouped}
    if previous is None:
        choices = combinations_with_replacement(grouped, 2)
    else:
        by_allele = {allele: signature for signature, names in grouped.items() for allele in names}
        choices = (pair for left, right in previous for pair in product(
            dict.fromkeys(by_allele[name] for name in left), dict.fromkeys(by_allele[name] for name in right)
        ))

    best = -1.0
    winners = []
    seen = set()
    for left, right in choices:
        if previous is not None:
            pair = tuple(sorted((left, right)))
            if pair in seen:
                continue
            seen.add(pair)
        a, b = signals[left], signals[right]
        score = fsum(max(a.get(key, 0), b.get(key, 0)) for key in a.keys() | b.keys())
        if not winners or (score > best and not isclose(score, best, rel_tol=0, abs_tol=1e-9)):
            best = score
            winners = [(left, right)]
        elif isclose(score, best, rel_tol=0, abs_tol=1e-9):
            winners.append((left, right))
    return best, winners, grouped


def _prefer_supported_primary_pairs(gene, exon_numbers, winners, groups, regions, covered_exons):
    if len(exon_numbers) < 2 or len(winners) < 2:
        return winners

    primary = tuple(Region(gene, "exon", number) for number in exon_numbers)
    coverage = {}
    for names in groups.values():
        for allele in names:
            observed = [covered_exons.get(region, {}).get(allele, 0).bit_count() for region in primary]
            length = sum(len(regions.get(region, {}).get(allele, ())) for region in primary)
            coverage[allele] = all(observed), sum(observed), length
    fallback = not any(4 * bases >= 3 * length for _, bases, length in coverage.values() if length)
    supported = {name for name, (present, bases, length) in coverage.items()
                 if present and (not fallback or 2 * bases >= length)}
    represented = {signature for signature, names in groups.items() if supported.intersection(names)}
    if not any(left == right and left in represented for left, right in winners):
        return winners
    # A tied homozygous pair can already explain the initial observations.
    # Exclude a competing allele absent from an initial exon or below the
    # release's 50% fallback coverage before adding auxiliary exons.
    return [(left, right) for left, right in winners if left in represented and right in represented]


def _prefer_covered_auxiliary_pairs(gene, exon_numbers, winners, groups, regions, covered_exons, *,
                                    compare_annotated_lengths=False):
    """Resolve equal read scores using coverage of both alleles at comparable exons."""
    candidates = {side for pair in winners for side in pair}
    comparable = []
    for number in exon_numbers:
        region = Region(gene, "exon", number)
        sequences = regions[region]
        lengths = [{len(sequences[allele]) for allele in groups[side] if allele in sequences}
                   for side in candidates]
        if all(lengths) and len(set().union(*lengths)) == 1:
            comparable.append((region, next(iter(lengths[0]))))
        elif compare_annotated_lengths and (annotated := [value for value in lengths if value]):
            common = set.intersection(*annotated)
            if len(common) == 1:
                comparable.append((region, common.pop()))
    if not comparable:
        return winners

    coverage = {
        side: max(sum(covered_exons[region].get(allele, 0).bit_count() for region, length in comparable
                      if len(regions[region].get(allele, ())) == length)
                  for allele in groups[side])
        for side in candidates
    }
    pair_coverage = [coverage[a] + coverage[b] for a, b in winners]
    highest = max(pair_coverage)
    return [pair for pair, amount in zip(winners, pair_coverage, strict=True) if amount == highest]


def _prefer_independent_auxiliary_evidence(winners, groups, evidence, exon):
    auxiliary = {key: count for key, count in evidence.items() if key[0] == exon}
    observed = defaultdict(set)
    for _, kind, weights in auxiliary:
        observed[kind].update(allele for allele, weight in weights if weight > 0)
    represented = observed["single"] & observed["paired"]
    retained = {}
    for signature in {side for pair in winners for side in pair}:
        labels = groups[signature]
        candidates = represented.intersection(labels)
        accepted = tuple(allele for allele in labels if allele not in candidates or not any(
            _report_allele(allele) != _report_allele(other)
            and _predominant_allele((allele, other), auxiliary, {exon}) == other
            for other in candidates
        ))
        retained[signature] = accepted or labels
    return retained


def _diplotype(gene, alleles, evidence, exons, frequencies, *, initial_exons=None,
               regions=None, covered_exons=None, initial_pair_votes=None, report_equivalent_labels=False,
               short_independent_reads=()):
    available = set(exons)
    targets = _initial_exons(gene, available, initial_exons)
    primary = targets.copy()
    missing_primary = covered_exons is not None and any(
        not covered_exons.get(Region(gene, "exon", exon)) for exon in primary
    )
    best, winners, groups = _find_pairs(alleles, evidence, targets)
    if best <= 0:
        return _UNTYPED, _UNTYPED
    if regions is not None and covered_exons is not None:
        winners = _prefer_supported_primary_pairs(gene, primary, winners, groups, regions, covered_exons)
    for extra in sorted(available - targets):
        genotype_count = sum(len(groups[left]) * len(groups[right]) for left, right in winners)
        if genotype_count == 1:
            break
        surviving = {allele for pair in winners for signature in pair for allele in groups[signature]}
        if not surviving <= exons[extra] and not (
            missing_primary and all(any(allele in exons[extra] for allele in groups[side])
                                    for pair in winners for side in pair)
        ):
            continue
        retained = (_prefer_independent_auxiliary_evidence(winners, groups, evidence, extra)
                    if regions is not None else groups)
        targets.add(extra)
        pairs = [(retained[left], retained[right]) for left, right in winners]
        _, winners, groups = _find_pairs(alleles, evidence, targets, previous=pairs)
        if regions is not None and covered_exons is not None and len(winners) > 1:
            winners = _prefer_covered_auxiliary_pairs(
                gene, targets - primary, winners, groups, regions, covered_exons,
                compare_annotated_lengths=missing_primary,
            )

    # The published tie-break uses the product of the two allele frequencies.
    winners = list(dict.fromkeys((left or right, right or left) for left, right in winners))
    report_single = report_equivalent = False
    if report_equivalent_labels and len(winners) == 1:
        left, right = winners[0]
        if left == right:
            # Each label shares the winning evidence and also has a direct
            # independently observed short exon. Report a single allele per label.
            independent_labels = set(map(_report_allele, short_independent_reads))
            report_single = independent_labels.issuperset(map(_report_allele, groups[left]))
        report_equivalent = left != right or report_single
    priors = {key: max(frequencies.get(allele, 0) for allele in names) for key, names in groups.items()}
    top = max(priors[a] * priors[b] for a, b in winners)
    compatible = set()
    for left, right in winners:
        if priors[left] * priors[right] != top:
            continue
        a_names = _at_resolution(groups[left], frequencies, top != 0, priors[left])
        b_names = _at_resolution(groups[right], frequencies, top != 0, priors[right])
        representatives = groups[left][0], groups[right][0]
        predominant = _predominant_allele(representatives, evidence, targets)
        if predominant is None and initial_pair_votes is not None:
            predominant = _paired_predominance(
                representatives, evidence, gene, primary, regions, covered_exons, initial_pair_votes,
            )
        if report_single:
            compatible.update((label, "-") for label in a_names)
        elif predominant is not None:
            major = a_names if predominant == representatives[0] else b_names
            compatible.update((label, "-") for label in major)
        else:
            for label_a, label_b in product(a_names, b_names):
                first, second = sorted((label_a, label_b))
                # Distinct supported allele groups can share a three-field label.
                compatible.add((first, "-" if first == second and left == right else second))
                if len(compatible) > 1 and not report_equivalent:
                    return _UNTYPED, _UNTYPED
        if len(compatible) > 1 and not report_equivalent:
            return _UNTYPED, _UNTYPED
    if report_equivalent and len(compatible) > 1:
        return tuple(label for pair in sorted(compatible) for label in pair)
    return next(iter(compatible), (_UNTYPED, _UNTYPED))


def _report_allele(allele):
    return ":".join(allele.split(":")[:3])


def _at_resolution(alleles, frequencies, use_prior, prior):
    return {_report_allele(allele) for allele in alleles
            if not use_prior or frequencies.get(allele, 0) == prior}


def _predominant_allele(pair, evidence, targets):
    single, unique = [0.0, 0.0], [0.0, 0.0]
    for (exon, kind, weights), count in evidence.items():
        if exon not in targets:
            continue
        scores = dict(weights)
        a, b = (scores.get(allele, 0.0) * count for allele in pair)
        if kind == "single":
            single[0] += a
            single[1] += b
        if not b:
            unique[0] += a
        if not a:
            unique[1] += b
    for major, minor in ((0, 1), (1, 0)):
        if single[major] <= 0:
            continue
        if single[minor] <= 0 or single[major] >= 20 * single[minor]:
            return pair[major]
        # Compare unique support relative to the absolute support for each allele.
        if unique[major] > 0 and unique[major] * single[minor] >= 4 * unique[minor] * single[major]:
            return pair[major]
    return None


def _paired_predominance(pair, evidence, gene, primary, regions, covered_exons, initial_pair_votes):
    # Leave two distinguishable suballeles of the same reported allele to the
    # auxiliary-exon comparison, which can support reporting the label twice.
    if pair[0].split(":")[:3] == pair[1].split(":")[:3]:
        return None
    unique_single, unique_pairs = [0., 0.], [0., 0.]
    for (exon, kind, votes), count in evidence.items():
        if exon in primary and kind == "single":
            weighted = dict(votes)
            for own, other in ((0, 1), (1, 0)):
                if pair[other] not in weighted:
                    unique_single[own] += count * weighted.get(pair[own], 0.)
    initial_regions = tuple(Region(gene, "exon", exon) for exon in primary)
    for region in initial_regions:
        for votes, count in initial_pair_votes.get(region, {}).items():
            weighted = dict(votes)
            for own, other in ((0, 1), (1, 0)):
                if pair[other] not in weighted:
                    unique_pairs[own] += count * weighted.get(pair[own], 0.)
    for major, minor in ((0, 1), (1, 0)):
        if (unique_single[major] > unique_single[minor] and 3 * unique_pairs[major] > unique_single[major]
                and unique_pairs[major] > 20 * unique_pairs[minor]
                and any(covered_exons[region].get(pair[minor], 0).bit_count()
                        < len(regions[region].get(pair[minor], ())) for region in initial_regions)):
            return pair[major]
    return None


def _allele_priors(alleles, population, counts):
    if counts:
        # The release combines count rows at the output resolution before comparing allele pairs.
        count_by_label = Counter()
        for allele, count in counts.items():
            count_by_label[":".join(allele.split(":")[:3])] += count
        labels = {allele: ":".join(allele.split(":")[:3]) for allele in alleles}
        ranked = {label: sum(count for prefix, count in count_by_label.items() if label.startswith(prefix)) or 1
                  for label in set(labels.values())}
        return {allele: ranked[label] for allele, label in labels.items()}
    priors = {}
    for allele in alleles:
        fields = allele.split(":")
        priors[allele] = next((population[name] for length in range(len(fields), 1, -1)
                              if (name := ":".join(fields[:length])) in population), 0)
    return priors


def _include_single_end_initial(evidence, covered_exons, initial, single_end_initial):
    augmented_evidence = evidence.copy()
    augmented_coverage = dict(covered_exons)
    for region in initial:
        coverage = covered_exons[region].copy()
        augmented_coverage[region] = coverage
        for placements, count in single_end_initial.get(region, {}).items():
            votes = tuple((allele, float(stop - start)) for allele, start, stop in placements)
            augmented_evidence[region.number, "single", votes] += count
            for allele, start, stop in placements:
                interval = ((1 << (stop - start)) - 1) << start
                coverage[allele] = coverage.get(allele, 0) | interval
    return augmented_evidence, augmented_coverage


def write_hla_hd_regions(reads: tuple[Path, ...], dictionary: Path, output: Path, *,
                         gene_split: Path | None = None, frequencies: Path | None = None,
                         min_length: int = 50, trim_ratio: float = 1.0) -> None:
    if len(reads) not in {1, 2} or min_length <= 0:
        raise ValueError("HLA-HD scoring requires one or two reads files and a positive length threshold")
    if not 0 < trim_ratio <= 1:
        raise ValueError("HLA-HD trimming ratio must be greater than zero and at most one")
    regions = load_hla_regions(dictionary)
    genes = split_gene_targets(gene_split, regions, dictionary=dictionary)
    alleles = defaultdict(set)
    exons = defaultdict(dict)
    for region, records in regions.items():
        if region.kind == "exon":
            alleles[region.gene].update(records)
            exons[region.gene][region.number] = records.keys()
    initial = {gene: tuple(Region(gene, "exon", exon) for exon in _initial_exons(gene, exons[gene], selected))
               for gene, selected in genes.items()}
    covered_exons = {region: {} for region in regions if region.kind == "exon" and region.gene in genes}
    initial_pair_votes = {region: Counter() for targets in initial.values() for region in targets} if len(reads) == 2 else None
    variable_lengths = {gene for gene, targets in initial.items()
                        if any(len({len(sequence) for sequence in regions[region].values()}) > 1
                               for region in targets)}
    primary_direct_reads = {region: set() for gene in variable_lengths for region in initial[gene]}
    short_independent_reads = defaultdict(set)
    single_end_initial = {region: Counter() for region in (initial_pair_votes or ())}
    aligner = RegionAligner(regions)
    region_sizes = {region: len(records) for region, records in regions.items()}
    primary_ranks = PrimaryRanks(initial, regions)
    weights = _evidence(aligner, reads, region_sizes, min_length, trim_ratio, covered_exons=covered_exons,
                        initial_pair_votes=initial_pair_votes, primary_direct_reads=primary_direct_reads,
                        short_independent_reads=short_independent_reads, single_end_initial=single_end_initial,
                        primary_ranks=primary_ranks)
    retry_genes = frozenset(
        gene for gene, targets in initial.items()
        if len(reads) == 2 and any(not covered_exons[region] for region in targets)
        and _has_rankable_coverage(regions, targets, covered_exons)
    )
    if retry_genes:
        aligner.phase_retry_genes = retry_genes
        aligner.best.cache_clear()
        retry_cover = {region: {} for region in covered_exons if region.gene in retry_genes}
        retry_votes = {region: Counter() for region in initial_pair_votes if region.gene in retry_genes}
        retry_direct = {region: set() for region in primary_direct_reads if region.gene in retry_genes}
        retry_short = defaultdict(set)
        retry_single_end = {region: Counter() for region in single_end_initial if region.gene in retry_genes}
        retry_weights = _evidence(aligner, reads, region_sizes, min_length, trim_ratio, covered_exons=retry_cover,
                                  initial_pair_votes=retry_votes, primary_direct_reads=retry_direct,
                                  short_independent_reads=retry_short, single_end_initial=retry_single_end)
        for gene in retry_genes:
            weights[gene] = retry_weights[gene]
            short_independent_reads[gene] = retry_short[gene]
        single_end_initial.update(retry_single_end)
        covered_exons.update(retry_cover)
        initial_pair_votes.update(retry_votes)
        primary_direct_reads.update(retry_direct)
    aligner.best.cache_clear()
    aligner.seed_indexes.cache_clear()
    population_counts = {}
    if frequencies is None and dictionary.name.endswith((".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tar.xz")):
        population = _frequency_table(dictionary, from_archive=True, population_counts=population_counts)
    else:
        population = _frequency_table(frequencies, population_counts=population_counts)
    with output.open("w", encoding="utf-8") as stream:
        for gene, initial_exons in genes.items():
            priors = _allele_priors(alleles[gene], population, population_counts.get(gene))
            calls = (_UNTYPED, _UNTYPED)
            evidence, coverage = weights[gene], covered_exons
            for attempt in range(2):
                if _has_rankable_coverage(regions, initial[gene], coverage):
                    candidates = _initial_rank_candidates(sorted(alleles[gene]), evidence,
                                                          regions, initial[gene], coverage,
                                                          primary_direct_reads=primary_direct_reads)
                    calls = _diplotype(gene, candidates, evidence, exons[gene], priors,
                                       initial_exons=initial_exons, regions=regions, covered_exons=coverage,
                                       initial_pair_votes=initial_pair_votes, report_equivalent_labels=True,
                                       short_independent_reads=short_independent_reads[gene])
                if calls != (_UNTYPED, _UNTYPED) or attempt or not any(
                    single_end_initial.get(region) for region in initial[gene]
                ):
                    break
                # Independent exon evidence is available even when the mate
                # has no HLA mapping. Retry unresolved loci with those reads.
                evidence, coverage = _include_single_end_initial(evidence, coverage, initial[gene], single_end_initial)
            calls = primary_ranks.orient(calls, initial[gene], regions)
            stream.write("\t".join((gene, *calls)) + "\n")
