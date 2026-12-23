"""Reference-guided consensus of reads assigned to a CDR3 clonotype."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from itertools import groupby, pairwise

from .coding_sequence import COMPLEMENT
from .immune_contig_regions import parse_regions, resolve_regions
from .immune_quality import MAX_CONSENSUS_QUALITY, beta_phred, beta_quality_weights
from .immune_replay import runtime_quality


@dataclass(frozen=True, slots=True)
class ContigParameters:
    branching_share: float = 0.1
    branching_quality: int = 60
    decisive_quality: int = 120
    edge_delta: int = 3
    edge_region: int = 7
    nonedge_fraction: float = 0.25
    mean_quality: float = 5.0
    output_share: float = 0.75
    output_quality: int = 0
    trim_quality: float = 10.0
    trim_window: int = 8
    min_length: int = 20
    aligned_only: bool = False
    discard_ambiguous: bool = False
    subcloning_regions: tuple = ()
    assembling_regions: tuple = ()
    post_filter: str = "NoFiltering"
    post_filter_regions: tuple = ()
    full_alignments_only: bool = False
    full_alignment_cumtop: float | None = None
    fallback_to_top_alignment: bool = False
    beta_quality: bool = False
    project_detached_v_edge: bool = False
    dna_clone_quality: bool = False
    rna_j_length: int | None = None
    preserve_zero_bases: bool = False

    @property
    def resolved_rna(self):
        return self.rna_j_length is not None

    @classmethod
    def from_preset(cls, settings):
        post_filter_options = settings.get("postFiltering") or {}
        post_filter = post_filter_options.get("type", "NoFiltering")
        if post_filter == "OnlyCovering":
            post_filter = "OnlyFullyAssembled"
        elif post_filter == "OnlyUnambiguouslyCovering":
            post_filter = "OnlyFullyDefined"
        if post_filter not in {"NoFiltering", "OnlyFullyAssembled", "OnlyFullyDefined"}:
            raise ValueError(f"Unsupported MiXCR contig post-filter {post_filter!r}")
        full = settings.get("useOnlyFullAlignments")
        cumtop = None
        fallback = False
        if full is not None:
            if not isinstance(full, dict) or not settings.get("assemblingRegions"):
                raise ValueError("MiXCR useOnlyFullAlignments requires a mapping and assemblingRegions")
            cumtop = full.get("cumtop")
            fallback = full.get("fallbackToTopAlignment", False)
            if cumtop is not None and (type(cumtop) not in (float, int) or not 0 <= cumtop <= 1):
                raise ValueError("Invalid MiXCR useOnlyFullAlignments.cumtop")
            if not isinstance(fallback, bool):
                raise ValueError("Invalid MiXCR useOnlyFullAlignments.fallbackToTopAlignment")
        defaults = cls()
        trimming = settings.get("trimmingParameters") or {}
        result = cls(
            branching_share=float(settings.get("branchingMinimalQualityShare", defaults.branching_share)),
            branching_quality=int(settings.get("branchingMinimalSumQuality", defaults.branching_quality)),
            decisive_quality=int(settings.get("decisiveBranchingSumQualityThreshold", defaults.decisive_quality)),
            edge_delta=int(settings.get("alignedSequenceEdgeDelta", defaults.edge_delta)),
            edge_region=int(settings.get("alignmentEdgeRegionSize", defaults.edge_region)),
            nonedge_fraction=float(settings.get("minimalNonEdgePointsFraction", defaults.nonedge_fraction)),
            mean_quality=float(settings.get("minimalMeanNormalizedQuality", defaults.mean_quality)),
            output_share=float(settings.get("outputMinimalQualityShare", defaults.output_share)),
            output_quality=int(settings.get("outputMinimalSumQuality", defaults.output_quality)),
            trim_quality=float(trimming.get("averageQualityThreshold", defaults.trim_quality)),
            trim_window=int(trimming.get("windowSize", defaults.trim_window)),
            min_length=int(settings.get("minimalContigLength", defaults.min_length)),
            aligned_only=settings.get("alignedRegionsOnly", defaults.aligned_only),
            discard_ambiguous=settings.get("discardAmbiguousNucleotideCalls", defaults.discard_ambiguous),
            subcloning_regions=parse_regions(settings.get("subCloningRegions") or settings.get("subCloningRegion")),
            assembling_regions=parse_regions(settings.get("assemblingRegions")),
            post_filter=post_filter,
            full_alignments_only=full is not None,
            full_alignment_cumtop=cumtop,
            fallback_to_top_alignment=fallback,
            post_filter_regions=parse_regions(post_filter_options.get("geneFeatures")),
        )
        if not isinstance(result.aligned_only, bool) or not isinstance(result.discard_ambiguous, bool):
            raise ValueError("Expected booleans for alignedRegionsOnly and discardAmbiguousNucleotideCalls")
        if (not all(0 <= x <= 1 for x in (result.branching_share, result.nonedge_fraction, result.output_share))
                or min(result.trim_window, result.min_length) < 1
                or min(result.branching_quality, result.decisive_quality, result.edge_delta, result.edge_region,
                       result.mean_quality, result.output_quality, result.trim_quality) < 0):
            raise ValueError("Invalid MiXCR contig assembly thresholds")
        return result


@dataclass(slots=True)
class Pileup:
    bases: dict = field(default_factory=lambda: defaultdict(Counter))
    inserts: dict = field(default_factory=lambda: defaultdict(Counter))


@dataclass(frozen=True, slots=True)
class UpstreamContig:
    sequence: str
    quality: tuple[int, ...]
    distance_start: int
    distance_stop: int
    reference_span: tuple[int, int] | None = None


@dataclass(frozen=True, slots=True)
class DownstreamContig:
    sequence: str
    quality: tuple[int, ...]
    distance_start: int
    distance_stop: int
    reference_span: tuple[int, int] | None = None


@dataclass(frozen=True, slots=True)
class AssembledContig:
    sequence: str
    quality: tuple[int, ...]
    cdr3_start: int
    count: int
    upstream: tuple[UpstreamContig, ...] = ()
    downstream: tuple[DownstreamContig, ...] = ()
    reference_span: tuple[int, int] | None = None
    joining_span: tuple[int, int] | None = None


def _add_linear(pileup, sequence, quality, first, last, count, reference_offset=0):
    for read_pos in range(first, last):
        base = sequence[read_pos]
        if base in "ACGT":
            pileup.bases[read_pos + reference_offset][base, quality[read_pos], False] += count
            if read_pos:
                q = min(quality[read_pos - 1], quality[read_pos])
                pileup.inserts[read_pos + reference_offset]["", q, False] += count


def _add_alignment(pileup, sequence, quality, hit, count, settings, *, anchored, reverse=False):
    if anchored and hit.ref_start != hit.start:
        return False
    if not settings.aligned_only and anchored:
        _add_linear(pileup, sequence, quality, 0, hit.start, count)
        _add_linear(pileup, sequence, quality, hit.stop, len(sequence), count, hit.ref_stop - hit.stop)
    if settings.resolved_rna:
        runtime_quality.aligned_votes(pileup.bases, sequence, quality, hit, count,
                                      reverse=reverse, discard=settings.discard_ambiguous)
        return True
    edge_left = settings.edge_region if hit.start <= settings.edge_delta else 0
    edge_right = settings.edge_region if len(sequence) - hit.stop <= settings.edge_delta else 0
    insertions = defaultdict(list)
    boundaries = {}
    for (ref, query), (next_ref, next_query) in pairwise(hit.positions):
        edge = query < hit.start + edge_left or query >= hit.stop - edge_right
        if next_ref == ref:
            insertions[ref].append(query)
            continue
        if next_query == query:
            q = min(quality[max(hit.start, query - 1)], quality[min(hit.stop - 1, query)])
            base = "-"
        else:
            q, base = quality[query], sequence[query]
        if base in "ACGT-":
            pileup.bases[ref][base, q, edge] += count
        elif base == "N" and not settings.discard_ambiguous:
            # An aligned unknown base establishes coverage without supporting an allele.
            pileup.bases[ref][base, 0, edge] += count
        if ref > hit.ref_start or anchored and ref == 0:
            boundaries[ref] = q, edge
    for ref, (q, edge) in boundaries.items():
        inserted = insertions.get(ref, ())
        allele = "".join(sequence[index] for index in inserted)
        if "N" not in allele:
            pileup.inserts[ref][allele, min((quality[index] for index in inserted), default=q), edge] += count
    return True


def _vote_totals(observations):
    sums, nonedge, depth = Counter(), Counter(), Counter()
    for (allele, quality, edge), count in observations.items():
        weight = quality * count
        sums[allele] += weight
        if not edge:
            nonedge[allele] += weight
        depth[allele] += count
    return sums, nonedge, depth


def _significant(allele, total, sums, nonedge, settings):
    quality = sums[allele]
    return quality > 0 and (quality >= settings.decisive_quality or
                            (quality >= settings.branching_quality and quality > total * settings.branching_share
                             and nonedge[allele] >= quality * settings.nonedge_fraction))


def _call(observations, settings):
    if settings.resolved_rna:
        return runtime_quality.column(observations, settings)
    sums, nonedge, depth = _vote_totals(observations)
    if not sums:
        return None
    total = sum(sums.values())
    ranked = sorted(sums, key=lambda allele: (-sums[allele], allele))
    best = ranked[0]
    quality = sums[best]
    if quality < settings.output_quality:
        return None
    if total == 0 and settings.preserve_zero_bases and len(depth) == 1 and best in {"A", "C", "G", "T"}:
        return best, 0
    alternatives = any(_significant(allele, total, sums, nonedge, settings) for allele in ranked[1:])
    if total == 0 or quality < total * settings.output_share or alternatives:
        return "N", 0
    if settings.dna_clone_quality and len(depth) == 1 and depth[best] > 1 and best in {"A", "C", "G", "T"}:
        if settings.beta_quality:
            return best, min(MAX_CONSENSUS_QUALITY, quality)
        return best, max(phred for _, phred, _ in observations)
    if settings.beta_quality and sum(depth.values()) > 1:
        weights = beta_quality_weights()
        matching, support = 0, 0
        for (allele, phred, _), count in observations.items():
            weight = weights[min(max(0, phred), len(weights) - 1)] * count
            support += weight
            if allele == best:
                matching += weight
        return best, beta_phred(matching, support)
    return best, max(0, min(93, round((quality - (total - quality)) / depth[best])))


def _flank_position(pileup, ref, settings):
    call = _call(pileup.bases.get(ref, {}), settings)
    if call is None:
        return None
    observed_insertions = pileup.inserts.get(ref, {})
    # A covered boundary with only empty alleles never contributes a base.
    insertion = _call(observed_insertions, settings) if any(allele for allele, _, _ in observed_insertions) else None
    insertion = insertion or ("", 0)
    if settings.discard_ambiguous and (call[0] == "N" or insertion[0] == "N"):
        return None
    return call, insertion


def _assemble_flank(pileup, settings, limit, *, start=0, coordinates=None):
    sequence = []
    qualities = []
    offsets = []
    covered = {}
    stop_ref = max(pileup.bases, default=-1) + 1
    for ref in range(start, stop_ref if limit is None else min(stop_ref, limit)):
        call = _flank_position(pileup, ref, settings)
        if call is None:
            break
        (base, quality), (insert, insert_q) = call
        covered[ref] = base == "N" or insert == "N"
        sequence.extend(insert)
        qualities.extend([insert_q] * len(insert))
        offsets.extend([ref] * len(insert))
        if base != "-":
            sequence.extend(base)
            qualities.extend([quality] * len(base))
            offsets.extend([ref] * len(base))
    stop = len(sequence)
    # The paired RNA assembler trims in the target orientation, protecting
    # the junction and retaining disjoint high-quality intervals on both sides.
    while stop and not settings.resolved_rna:
        window = qualities[max(0, stop - settings.trim_window):stop]
        if sum(window) >= len(window) * settings.trim_quality:
            break
        stop -= 1
    if stop < len(sequence):
        last = offsets[stop - 1] if stop else -1
        covered = {ref: ambiguous for ref, ambiguous in covered.items() if ref <= last}
    if coordinates is not None:
        coordinates[start] = offsets[:stop]
    return "".join(sequence[:stop]), tuple(qualities[:stop]), covered


def _disjoint_upstream(pileup, settings, limit, primary_coverage, *, downstream=False, coordinates=None):
    primary_end = max(primary_coverage, default=-1)
    columns = sorted(ref for ref in pileup.bases
                     if primary_end < ref and (limit is None or ref < limit)
                     and _flank_position(pileup, ref, settings) is not None)
    assembled = []
    for _, group in groupby(enumerate(columns), key=lambda item: item[1] - item[0]):
        block = [ref for _, ref in group]
        first = block[0]
        if first == 0 or first <= primary_end + 1 or len(block) < settings.min_length:
            continue
        sequence, quality, covered = _assemble_flank(pileup, settings, block[-1] + 1, start=first,
                                                     coordinates=coordinates)
        if len(sequence) >= settings.min_length and sum(quality) >= settings.mean_quality * len(quality):
            if downstream:
                target = DownstreamContig(sequence, quality, first, max(covered) + 1)
            else:
                target = UpstreamContig(sequence[::-1], quality[::-1], first, max(covered) + 1)
            assembled.append((target, covered))
    return tuple(assembled if downstream else reversed(assembled))


def _combine_observations(destination, targets):
    """Cast one vote per reference column and original fragment.

    Targets arrive in read order. All observations in unsplit RNA have
    the same edge status. A larger block Phred wins, with stable ties.
    """
    winners = {}
    for target in targets:
        for ref, column in target.bases.items():
            if not column:
                continue
            prior = winners.get(ref)
            if prior is None or next(iter(column))[1] > next(iter(prior))[1]:
                winners[ref] = column
    for ref, column in winners.items():
        destination.bases[ref].update(column)


def _project_multiple(pileups, template, count, guides, align, settings):
    main, mate, record, (center, extras) = template
    _, v, j = record
    observations = {center: (main, None, record), int(center == 0): (None, mate, record)}
    for index, target, paths in extras:
        if index in observations:
            raise ValueError("Repeated RNA assembly target index")
        observations[index] = None, target, (paths, v, j)
    targets = []
    for index in sorted(observations):
        current = Pileup(), Pileup()
        _project_template(current, observations[index], count, guides, align, settings)
        targets.append(current)
    for side in (0, 1):
        _combine_observations(pileups[side], (pair[side] for pair in targets))


def _project_template(pileups, template, count, guides, align, settings):
    if len(template) == 4:
        return _project_multiple(pileups, template, count, guides, align, settings)
    anchored_read, mate = template[:2]
    record = template[2] if len(template) == 3 else None
    shared = ()
    if record:
        from .immune_replay.runtime_targets import flank_boundaries, overlapping_sides, placement

        shared = overlapping_sides(record, anchored_read, mate, settings.aligned_only)
        if shared:
            # The two observations of an overlapping base come from one
            # fragment. Resolve its votes before combining independent pairs.
            central, detached = list(pileups), list(pileups)
            for side in shared:
                central[side], detached[side] = Pileup(), Pileup()
    # In the RNA contig assembler only the V and J alignments establish a
    # coordinate. The C sequence can disambiguate a detached target, but
    # matching C alone cannot bridge a gap to the CDR3.
    anchors = (guides[0], guides[1][:settings.rna_j_length]) if settings.resolved_rna else guides
    if anchored_read is not None:
        sequence, quality, anchor, end = anchored_read
        if record:
            anchor, end = flank_boundaries(record, anchor, end)
        flanks = ((sequence[:anchor][::-1], quality[:anchor][::-1]), (sequence[end:], quality[end:]))
        targets = central if shared else pileups
        for side, (pileup, guide, (bases, scores)) in enumerate(zip(targets, anchors, flanks, strict=True)):
            if not bases:
                continue
            hit = placement(record, side, True, len(bases), end) if record else None
            # A read assigned to a different allele cannot vote on the
            # selected allele's flank just because it shares the same CDR3.
            if record and hit is None:
                continue
            if record and hit.ref_start != hit.start:
                # A promoted allele can stop before its junction anchor.
                # Project the observed interval, leaving that gap uncovered.
                _add_alignment(pileup, bases, scores, hit, count, settings, anchored=False, reverse=side == 0)
                if not settings.aligned_only:
                    _add_linear(pileup, bases, scores, hit.stop, len(bases), count, hit.ref_stop - hit.stop)
                continue
            if hit is None and guide:
                hit = align(bases, guide, anchored=True)
            if hit is not None and _add_alignment(pileup, bases, scores, hit, count, settings,
                                                  anchored=True, reverse=side == 0):
                continue
            if not settings.aligned_only:
                _add_linear(pileup, bases, scores, 0, len(bases), count)

    if mate is not None:
        sequence, quality = mate
        if record:
            for side in (0, 1):
                hit = placement(record, side, False, len(sequence))
                if hit is None:
                    continue
                bases, qs = (sequence, quality) if side else (sequence[::-1], quality[::-1])
                pileup = detached[side] if shared else pileups[side]
                _add_alignment(pileup, bases, qs, hit, count, settings, anchored=False, reverse=side == 0)
                if not settings.aligned_only:
                    # A detached read can extend outwards. Its unaligned
                    # inner end has no coordinates inside the intervening gap.
                    _add_linear(pileup, bases, qs, hit.stop, len(bases), count, hit.ref_stop - hit.stop)
            for side in shared:
                paths, v, j = record
                gene = j if side else v
                central_first = next(p[2] for p in paths if p[0] == gene.kind and p[1] == gene.name)
                ordered = (central, detached) if central_first else (detached, central)
                _combine_observations(pileups[side], (pair[side] for pair in ordered))
            return
        placements = []
        # The RNA resolver has already oriented both mates together. Reversing
        # just one of them here creates unrelated competing local alignments.
        orientations = ((sequence, quality),)
        if not settings.resolved_rna:
            orientations += ((sequence.translate(COMPLEMENT)[::-1], quality[::-1]),)
        for oriented, scores in dict.fromkeys(orientations):
            for side, guide in enumerate(guides):
                bases, qs = (oriented[::-1], scores[::-1]) if side == 0 else (oriented, scores)
                hit = align(bases, guide, anchored=False) if guide else None
                if hit is not None and hit.stop - hit.start >= 15 and hit.score >= 40:
                    placements.append((hit.score, side, bases, qs, hit))
        if placements:
            score, side, bases, qs, hit = max(placements, key=lambda placement: placement[0])
            if all(other[0] < score or (other[1], other[2], other[4].positions) == (side, bases, hit.positions)
                   for other in placements):
                if settings.resolved_rna and side == 1:
                    hit = align(bases, anchors[1], anchored=False) if anchors[1] else None
                    if hit is None or hit.stop - hit.start < 15 or hit.score < 40:
                        return
                _add_alignment(pileups[side], bases, qs, hit, count, settings, anchored=False, reverse=side == 0)
                if side == 0 and settings.resolved_rna and not settings.aligned_only:
                    # Keep the actual observed target including its overhang.
                    # Never extend it through the CDR3 or fill an uncovered gap.
                    _add_linear(pileups[side], bases, qs, hit.stop, len(bases), count, hit.ref_stop - hit.stop)
                    return
                # The detached V target can keep observed outer bases beyond
                # its alignment when the reference coordinate extends linearly.
                if (side == 0 and settings.project_detached_v_edge and not settings.aligned_only and hit.start == 0
                        and 0 < len(bases) - hit.stop <= settings.edge_delta
                        and all(q >= settings.trim_quality for q in qs[hit.stop:])):
                    _add_linear(pileups[side], bases, qs, hit.stop, len(bases), count, hit.ref_stop - hit.stop)


def _finish(cdr3, cdr3_quality, count, pileups, settings, regions, required):
    limits = (None, None)
    intervals = [interval for interval in regions if interval is not None]
    if intervals:
        limits = (max(0, -min(lo for lo, _ in intervals)), max(0, max(hi for _, hi in intervals) - len(cdr3)))
    # Keep one reference coordinate for every emitted base until RNA
    # trimming finishes. Insertions repeat a coordinate and deletions skip it.
    coordinates = ({}, {}) if settings.resolved_rna else (None, None)
    (left, left_q, left_covered), (right, right_q, right_covered) = (
        _assemble_flank(pileup, settings, limit, coordinates=offsets)
        for pileup, limit, offsets in zip(pileups, limits, coordinates, strict=True)
    )
    full_quality = (*left_q[::-1], *cdr3_quality, *right_q)
    if not settings.resolved_rna and (len(full_quality) < settings.min_length
                                      or sum(full_quality) < settings.mean_quality * len(full_quality)):
        left, right, left_covered, right_covered = "", "", {}, {}
        full_quality = tuple(cdr3_quality)
    upstream = _disjoint_upstream(pileups[0], settings, limits[0], left_covered, coordinates=coordinates[0])
    if required and settings.post_filter != "NoFiltering":
        covered = {-1 - ref: ambiguity for ref, ambiguity in left_covered.items()}
        covered.update((-1 - ref, ambiguity) for _, block in upstream for ref, ambiguity in block.items())
        covered.update((i, base == "N") for i, base in enumerate(cdr3))
        covered.update((len(cdr3) + ref, ambiguity) for ref, ambiguity in right_covered.items())
        if any(interval is None for interval in required):
            return None
        defined = settings.post_filter == "OnlyFullyDefined"
        if any(i not in covered or defined and covered[i] for lo, hi in required for i in range(lo, hi)):
            return None
    result = AssembledContig(left[::-1] + cdr3 + right, full_quality, len(left), count,
                             tuple(target for target, _ in upstream))
    if settings.resolved_rna:
        from .immune_replay.runtime_targets import trim

        blocks = _disjoint_upstream(pileups[1], settings, limits[1], right_covered,
                                    downstream=True, coordinates=coordinates[1])
        if blocks:
            result = replace(result, downstream=tuple(block for block, _ in blocks))
        return trim(result, len(cdr3), settings, coordinates=coordinates)
    return result


def _branch_observations(pileups, cdr3_length, regions):
    for side, pileup in enumerate(pileups):
        for insertion, columns in ((False, pileup.bases), (True, pileup.inserts)):
            for ref, observations in columns.items():
                coordinate = (-ref if insertion else -ref - 1) if side == 0 else cdr3_length + ref
                if any(lo <= coordinate < hi for lo, hi in regions):
                    yield (side, insertion, ref), observations


def _template_allele(observations, settings):
    support, _, _ = _vote_totals(observations)
    ranked = support.most_common(2)
    if not ranked or ranked[0][1] <= 0:
        return None
    allele, weight = ranked[0]
    if len(ranked) == 2 and (weight == ranked[1][1] or weight < sum(support.values()) * settings.output_share):
        return None
    return allele


def _subclones(profiles, votes, settings):
    pending = [(tuple(range(len(profiles))), {})]
    leaves, unresolved = [], []
    while pending:
        indices, phase = pending.pop()
        sites = defaultdict(Counter)
        for index in indices:
            for site, observations in votes[index].items():
                if site not in phase:
                    sites[site].update(observations)
        best = None
        for site, observations in sites.items():
            sums, nonedge, _ = _vote_totals(observations)
            total = sum(sums.values())
            significant = [allele for allele in sums if _significant(allele, total, sums, nonedge, settings)]
            if len(significant) < 2:
                continue
            allowed = set(significant)
            groups = defaultdict(list)
            for index in indices:
                allele = _template_allele(votes[index].get(site, {}), settings)
                groups[allele if allele in allowed else None].append(index)
            assigned, assigned_nonedge = Counter(), Counter()
            for allele in significant:
                for index in groups.get(allele, ()):
                    weights, trusted, _ = _vote_totals(votes[index][site])
                    assigned[allele] += weights[allele]
                    assigned_nonedge[allele] += trusted[allele]
            branches = [allele for allele in significant if groups.get(allele)
                        and _significant(allele, total, assigned, assigned_nonedge, settings)]
            if len(branches) < 2:
                continue
            for allele in significant:
                if allele not in branches:
                    groups[None].extend(groups.pop(allele, ()))
            support = sorted((assigned[allele] for allele in branches), reverse=True)
            rank = support[1], sum(support), site
            if best is None or rank > best[0]:
                best = rank, site, groups, branches
        if best is None:
            leaves.append((list(indices), phase))
            continue
        _, site, groups, branches = best
        unresolved.extend((index, phase) for index in groups.get(None, ()))
        pending.extend((tuple(groups[allele]), {**phase, site: allele}) for allele in sorted(branches))

    residual = []
    for index, known in unresolved:
        compatible = []
        for indices, phase in leaves:
            if any(phase.get(site) != allele for site, allele in known.items()):
                continue
            observed = [_template_allele(votes[index].get(site, {}), settings) for site in phase]
            if all(base is None or base == allele for base, allele in zip(observed, phase.values(), strict=True)):
                compatible.append(indices)
        (compatible[0] if len(compatible) == 1 else residual).append(index)
    if residual:
        leaves.append((residual, {}))
    return leaves


def _full_alignment_groups(fragments, regions, cdr3_length):
    """Group contiguous, CDR3-anchored targets by their observed assembling features."""
    groups = {}
    if not regions or any(region is None for region in regions):
        return []
    for template, weight in fragments.items():
        anchored, _ = template
        if anchored is None:
            continue
        sequence, _, anchor, stop = anchored
        if not 0 <= anchor < stop <= len(sequence) or stop - anchor != cdr3_length:
            continue
        if any(anchor + start < 0 or anchor + end > len(sequence) for start, end in regions):
            continue
        key = tuple(sequence[anchor + start:anchor + end] for start, end in regions)
        groups.setdefault(key, Counter())[template] += weight
    return list(groups.values())


def _select_full_alignments(groups, cumtop):
    if cumtop is None:
        return {template: weight for group in groups for template, weight in group.items()}
    # CommandAssembleContigs compares the preceding cumulative weight with
    # the threshold, so equality still includes the next whole group.
    threshold = cumtop * sum(group.total() for group in groups)
    selected = {}
    current = 0
    for group in sorted(groups, key=lambda group: -group.total()):
        if current > threshold:
            break
        selected.update(group)
        current += group.total()
    return selected


def assemble_contigs(cdr3, cdr3_quality, fragments, count, guides, points, align, settings):
    """Assemble one consensus or partition the clone by phased evidence in selected features."""
    regions = resolve_regions(settings.assembling_regions, points)
    if settings.full_alignments_only:
        groups = _full_alignment_groups(fragments, regions, len(cdr3))
        if groups:
            selected = _select_full_alignments(groups, settings.full_alignment_cumtop)
            result = _assemble_selected(cdr3, cdr3_quality, selected, count, guides, points, align, settings, regions)
            if result or not settings.fallback_to_top_alignment:
                return result
            fragments = max(groups, key=lambda group: group.total())
    return _assemble_selected(cdr3, cdr3_quality, fragments, count, guides, points, align, settings, regions)


def _assemble_selected(cdr3, cdr3_quality, fragments, count, guides, points, align, settings, regions):
    required = resolve_regions(settings.post_filter_regions, points) if settings.post_filter_regions else regions
    split_regions = [region for region in resolve_regions(settings.subcloning_regions, points) if region is not None]
    if not split_regions:
        pileups = Pileup(), Pileup()
        for template, abundance in fragments.items():
            _project_template(pileups, template, abundance, guides, align, settings)
        result = _finish(cdr3, cdr3_quality, count, pileups, settings, regions, required)
        return [] if result is None else [result]

    profiles = []
    votes = []
    templates = list(fragments.items())
    unrepresented = count - sum(fragments.values())
    if unrepresented > 0:
        templates.append(((None, None), unrepresented))
    for template, abundance in templates:
        pileups = Pileup(), Pileup()
        _project_template(pileups, template, abundance, guides, align, settings)
        profiles.append((pileups, abundance))
        votes.append(dict(_branch_observations(pileups, len(cdr3), split_regions)))
    variants = {}
    for indices, phase in _subclones(profiles, votes, settings):
        total = 0
        combined = Pileup(), Pileup()
        for index in indices:
            source, abundance = profiles[index]
            total += abundance
            for target, pileup in zip(combined, source, strict=True):
                for subset, columns in ((target.bases, pileup.bases), (target.inserts, pileup.inserts)):
                    for ref, observations in columns.items():
                        subset[ref].update(observations)
        for (side, insertion, ref), allele in phase.items():
            columns = combined[side].inserts if insertion else combined[side].bases
            columns[ref] = Counter({key: abundance for key, abundance in columns[ref].items() if key[0] == allele})
        result = _finish(cdr3, cdr3_quality, total, combined, settings, regions, required)
        if result is not None:
            upstream_key = tuple((block.sequence, block.distance_start, block.distance_stop)
                                 for block in result.upstream)
            key = result.sequence, result.cdr3_start, upstream_key
            previous = variants.get(key)
            if previous is not None:
                upstream = tuple(replace(block, quality=tuple(map(max, zip(old.quality, block.quality, strict=True))))
                                 for old, block in zip(previous.upstream, result.upstream, strict=True))
                result = replace(result, quality=tuple(map(max, zip(previous.quality, result.quality, strict=True))),
                                 count=previous.count + result.count, upstream=upstream)
            variants[key] = result
    return sorted(variants.values(), key=lambda variant: (-variant.count, variant.sequence, variant.cdr3_start))
