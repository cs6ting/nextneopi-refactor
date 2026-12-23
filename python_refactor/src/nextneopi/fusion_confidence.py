"""Fragment coverage and fusion confidence scoring."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from struct import Struct

from pysam import AlignmentFile

_WINDOW_SIZE = 20
_SINGLE_FLOAT = Struct("=f")
_REFERENCE_CIGAR = {0, 2, 3, 7, 8}
_SEQUENCE_CIGAR = {0, 7, 8}


def _key(read):
    return read.query_name, read.get_tag("HI") if read.has_tag("HI") else 1


def direction_window(point):
    offset = 1 if point.direction == "upstream" else -1
    return point.position // _WINDOW_SIZE + offset


def _covers_requested_window(read, wanted):
    windows = wanted.get(read.reference_name, ())
    if not windows or read.reference_end is None:
        return False
    lo = bisect_left(windows, read.reference_start // _WINDOW_SIZE)
    return lo < len(windows) and windows[lo] <= read.reference_end // _WINDOW_SIZE


def _coverage_eligible(read):
    return (not (read.is_unmapped or read.is_supplementary or read.is_paired and read.mate_is_unmapped)
            and (not read.is_secondary or read.has_tag("HI"))
            and bool(read.cigartuples))


def _record(read):
    return (read.reference_name, read.reference_start, read.cigartuples, read.is_duplicate,
            read.is_reverse, read.reference_end)


def _cover_fragment(first, second, wanted, counts):
    # Scan both CIGARs by their reference endpoints. Their shared cursor counts each
    # ordinary overlap only once and passes over gaps consumed by either mate.
    reads = first, second if second is not None else first
    positions = [record[1] for record in reads]
    indexes = [0, 0]
    window = min(positions) // _WINDOW_SIZE
    while True:
        next_steps = []
        for side, record in enumerate(reads):
            cigar = record[2]
            if indexes[side] < len(cigar):
                operation, size = cigar[indexes[side]]
                consumed = size if operation in _REFERENCE_CIGAR else 0
                next_steps.append((positions[side] + consumed, -side, operation, consumed))
            else:
                window = max(window, positions[1 - side] // _WINDOW_SIZE)
        if not next_steps:
            break
        stop, reverse_side, operation, consumed = min(next_steps)
        side = -reverse_side
        indexes[side] += 1
        if not consumed:
            continue
        positions[side] = stop
        if operation in _SEQUENCE_CIGAR:
            chrom = reads[side][0]
            windows = wanted.get(chrom, ())
            left = bisect_left(windows, window)
            right = bisect_right(windows, (stop - _WINDOW_SIZE // 2) // _WINDOW_SIZE)
            counts.update((chrom, target) for target in windows[left:right])
            window = max(window, stop // _WINDOW_SIZE + 1)
        else:
            window = stop // _WINDOW_SIZE


def fragment_coverage(bam, points, *, external_duplicate_marking=False, endpoint_windows=None,
                      readthrough_hits=(), assembly_contigs=None):
    """Accumulate directional coverage and, when requested, intact fragment ends."""
    requested = defaultdict(set)
    for point in points:
        window = direction_window(point)
        if window >= 0:
            requested[point.chrom].add(window)
    wanted = {chrom: sorted(values) for chrom, values in requested.items()}
    counts, eligible_pairs, endpoints = Counter(), set(), set()
    regions = endpoint_windows or {}

    def eligible(read):
        return (_coverage_eligible(read)
                and (assembly_contigs is None or read.reference_name in assembly_contigs))

    def record_fragment(first, second, key, discordant=False, ordinal=None):
        # Check contigs after collation so an unselected arm consumes
        # its actual mate rather than leaving it for a later occurrence.
        if assembly_contigs is not None and (first[0] not in assembly_contigs
                                              or second is not None and second[0] not in assembly_contigs):
            return
        if external_duplicate_marking and first[3]:
            return
        _cover_fragment(first, second, wanted, counts)
        # The caller captures extract_read_through_alignment's return at
        # the second record. Legacy callers may provide just (QNAME, HI).
        if (not regions or discordant or key in readthrough_hits
                or ordinal is not None and (*key, ordinal) in readthrough_hits):
            return
        # read_stats.cpp tests bam_cigar_type (a consumption bitmask) against
        # BAM_CSOFT_CLIP (4). This does not reject a clipped proper pair.
        start, end = first, first if second is None else second
        if second is not None and first[4]:
            start, end = second, first
        start_window = start[1] // _WINDOW_SIZE
        if start_window in regions.get(start[0], ((), ()))[0]:
            endpoints.add((start[0], "upstream", start_window))
        if end[5] is not None:
            end_window = (end[5] - 1) // _WINDOW_SIZE
            if end_window in regions.get(end[0], ((), ()))[1]:
                endpoints.add((end[0], "downstream", end_window))

    if not wanted and not regions:
        return counts if endpoint_windows is None else (counts, endpoints)
    with AlignmentFile(str(bam), "rb") as source:
        for read in source.fetch(until_eof=True, multiple_iterators=True):
            if not eligible(read):
                continue
            starts, ends = regions.get(read.reference_name, ((), ()))
            if (not _covers_requested_window(read, wanted) and read.reference_start // _WINDOW_SIZE not in starts
                    and (read.reference_end is None or (read.reference_end - 1) // _WINDOW_SIZE not in ends)):
                continue
            if read.is_paired and read.is_proper_pair:
                eligible_pairs.add(_key(read))
            else:
                record_fragment(_record(read), None, _key(read), discordant=read.is_paired)
        mates = {}
        if eligible_pairs:
            for ordinal, read in enumerate(source.fetch(until_eof=True, multiple_iterators=True)):
                if not _coverage_eligible(read) or not read.is_paired or not read.is_proper_pair:
                    continue
                key = _key(read)
                if key not in eligible_pairs:
                    continue
                if (mate := mates.pop(key, None)) is None:
                    mates[key] = _record(read)
                else:
                    record_fragment(_record(read), mate, key, ordinal=ordinal)
    for target in counts:
        counts[target] = min(counts[target], 65535)
    return counts if endpoint_windows is None else (counts, endpoints)


def _related_deletion(row, peers):
    first, second = row["first"], row["second"]
    gene_a, gene_b = row["genes"]
    for other in peers:
        a, b = other["first"], other["second"]
        ga, gb = other["genes"]
        if (other["reason"] == "." and sum(other["split"])
                and a.direction == "downstream" and b.direction == "upstream"
                and ((ga == gene_a) != (gb == gene_b)) and (a.position, b.position) != (first.position, second.position)
                and b.position > first.position and a.position < second.position):
            return True
    return False


def _single_precision(value):
    return _SINGLE_FLOAT.unpack(_SINGLE_FLOAT.pack(value))[0]


def _support_confidence(row, peers, spliced_peers):
    first, second = row["first"], row["second"]
    split_a, split_b = row["split"]
    spliced_a, spliced_b = row["confidence_spliced"]
    exonic_a, exonic_b = (site in {"exonic", "splice-site"} for site in (row.get("prefilter_sites") or row["sites"]))
    expected, support, mates = row["expected"], row["support"], row["discordant"]
    # Arriba casts the count and stores the coverage quotient as C++ float.
    # Neighbors merged by count alone have no entries in the three lists
    # used as a coverage numerator. ITD neighbors do contribute records.
    evidence = row.get("evidence")
    count_only = getattr(evidence, "count_only_splits", None)
    transferred = len(evidence.split_reads.keys() & count_only) if count_only else 0
    physical = getattr(evidence, "physical_support", None)
    raw_support = _single_precision(row["raw_support"] - transferred if physical is None else physical)
    fraction = _single_precision(raw_support / max(1, *row["confidence_cover"]))
    same_gene = row["genes"][0] == row["genes"][1]
    same_contig = first.chrom == second.chrom
    distance = row["distance"]
    read_through = (same_contig and distance < 400_000
                    and first.direction == "downstream" and second.direction == "upstream")
    both_ends = bool(split_a + split_b and split_a + mates and split_b + mates)

    if expected > 0.3 or support < 2:
        confidence = 0
    elif read_through:
        if both_ends and support >= 10:
            confidence = 2 if split_a + split_b >= 10 and fraction > 0.07 else 1
        else:
            confidence = int(_related_deletion(row, peers))
    elif row["crosses_gene_boundary"] or same_gene:
        if split_a + split_b == 0 or exonic_a and exonic_b:
            confidence = 0
        else:
            minimum_each = 3 if exonic_a or exonic_b else 0
            confidence = 2 if min(split_a, split_b) > minimum_each else 1
    else:
        confidence = 2

    if (confidence == 0 and same_gene and exonic_a and exonic_b and not (spliced_a or spliced_b)
            and distance < 100 and first.direction == "upstream" and second.direction == "downstream"
            and min(split_a, split_b) and split_a + split_b >= 10 and fraction > 0.15):
        confidence = 1
    if confidence < 2 and spliced_a and spliced_b and not read_through and not same_gene:
        if any(abs(first.position - a) > 2 or abs(second.position - b) > 2 for a, b in spliced_peers):
            confidence += 1
    if not same_gene and not (spliced_a or spliced_b):
        confidence = max(0, confidence - 1)
    if min(split_a, split_b) > 20 and support > 60:
        confidence = 2
    if confidence:
        if not both_ends or (split_a + split_b) * 20 < mates:
            confidence -= 1
        elif expected > 0.2 or fraction < 0.01:
            confidence = 1
    if confidence < 2 and (genomic := row["genomic"]) is not None:
        close_sv = abs(first.position - genomic[0]) + abs(second.position - genomic[1]) < 20_000
        if (expected < 0.3 and support >= 2 or spliced_a and spliced_b and not same_gene
                or close_sv or not same_contig or distance > 1_000_000 and not same_gene):
            confidence += 1
    return confidence


def assign_fusion_confidence(events, *, rejected_peers=()):
    by_gene = defaultdict(list)
    spliced_pairs = defaultdict(list)
    for row in events:
        for gene in set(row["genes"]):
            by_gene[gene].append(row)
        if all(row["confidence_spliced"]):
            spliced_pairs[row["genes"]].append((row["first"].position, row["second"].position))
    # filter_genomic_support.cpp:337-358 does not check the other fusion's
    # filter for the splice bonus. The deletion test above does check it.
    for row in rejected_peers:
        if row["reason"] != "." and all(row["confidence_spliced"]):
            spliced_pairs[row["genes"]].append((row["first"].position, row["second"].position))
    for row in events:
        if row["reason"] != ".":
            row["confidence"] = "low"
            continue
        gene_a, gene_b = row["genes"]
        peers = (*by_gene[gene_a], *by_gene[gene_b])
        score = _support_confidence(row, peers, spliced_pairs[row["genes"]])
        row["confidence"] = ("low", "medium", "high")[score]


def filter_fusions_without_genomic_support(events, viral, *, rejected_peers=()):
    assign_fusion_confidence(events, rejected_peers=rejected_peers)
    for row in events:
        if (row["reason"] == "." and row["genomic"] is None and row["confidence"] == "low"
                and not any(row[end].chrom in viral for end in ("first", "second"))):
            row["reason"] = "no_genomic_support"
