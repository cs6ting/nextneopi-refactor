"""Call somatic SNVs and indels in a Strelka shard with the Python kernels."""

from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections.abc import Iterator
from contextlib import ExitStack
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
import json

import pysam

from .strelka_evs import EVSModel
from .strelka_read_window import ReadSpanHistory, ReadWindow
from .strelka_somatic import (
    INDEL_REALIGN_CONTEXT, ReadTier, _normalize_mapped_read, add_indel_window, call_indel, call_snvs, discover_indels,
    manta_candidates, mismatch_offsets, read_tier, write_indel_vcf, write_snv_vcf,
)


_BATCH_BASES = 65536
_BATCH_GAP = 256
_BAM_CONTEXT = INDEL_REALIGN_CONTEXT + 250
_DECIMAL_INFO = {"MQ", "ReadPosRankSum", "SNVSB", "SomaticEVS"}
_DECIMAL_FORMAT = {"DP50", "FDP50", "SUBDP50", "BCN50"}


def _fixed_precision(value: str) -> str:
    return value if value == "." else f"{Decimal(value):.2f}"


def format_strelka_record(line: str) -> str:
    """Write the INFO order and two-decimal fields of the BC009 release."""
    fields = line.rstrip("\n").split("\t")
    info = []
    for entry in sorted(fields[7].split(";"), key=lambda item: item.partition("=")[0].casefold()):
        name, _, value = entry.partition("=")
        info.append(f"{name}={_fixed_precision(value)}" if name in _DECIMAL_INFO else entry)
    fields[7] = ";".join(info)
    formats = fields[8].split(":")
    for index in range(9, len(fields)):
        values = fields[index].split(":")
        fields[index] = ":".join(_fixed_precision(value) if name in _DECIMAL_FORMAT else value
                                 for name, value in zip(formats, values))
    return "\t".join(fields) + "\n"


def target_ranges(bed: Path, chrom: str, start: int, end: int) -> list[tuple[int, int]]:
    """Clip indexed BED targets to the shard and merge overlapping targets."""
    with pysam.TabixFile(str(bed)) as source:
        if chrom not in source.contigs:
            return []
        spans = sorted((max(start, int(row[1])), min(end, int(row[2])))
                       for row in source.fetch(chrom, start, end, parser=pysam.asTuple()))
    merged: list[tuple[int, int]] = []
    for left, right in spans:
        if left >= right:
            continue
        if merged and left < merged[-1][1]:
            merged[-1] = merged[-1][0], max(right, merged[-1][1])
        else:
            merged.append((left, right))
    return merged


def _source_regions(targets: list[tuple[int, int]]) -> Iterator[tuple[int, int]]:
    """Strelka resets its read buffer between BED targets over 5 kb apart."""
    if not targets:
        return
    left, end = targets[0]
    for start, right in targets[1:]:
        if start - end > 5000:
            yield left, end
            left = start
        end = right
    yield left, end


def _source_pileup_start(chrom, left, right, length, samples, seeds, bed):
    """Find the first position handled by the merged input's read buffer."""
    start, end = max(0, left - 149), min(length, right + 149)
    first = left + 1
    for sample in samples:
        if (read := next(sample.fetch(chrom, start, end), None)) is not None:
            first = min(first, read.reference_start)
    if seeds is not None and chrom in seeds.header.contigs:
        if (record := next(seeds.fetch(chrom, start, end), None)) is not None:
            first = min(first, record.start)
    if bed is not None and (interval := next(bed.fetch(chrom, start, end, parser=pysam.asTuple()), None)) is not None:
        first = min(first, int(interval[1]))
    return first - 1


def target_batches(targets: list[tuple[int, int]]) -> Iterator[list[tuple[int, int]]]:
    batch: list[tuple[int, int]] = []
    for left, stop in targets:
        for start in range(left, stop, _BATCH_BASES):
            end = min(stop, start + _BATCH_BASES)
            if batch and (start - batch[-1][1] > _BATCH_GAP or end - batch[0][0] > _BATCH_BASES):
                yield batch
                batch = []
            batch.append((start, end))
    if batch:
        yield batch


def potential_snv_positions(samples, reference, chrom: str, targets: list[tuple[int, int]]) -> set[int]:
    """Find raw mismatches without constructing a pileup at invariant positions."""
    start, end = targets[0][0], targets[-1][1]
    region_start, region_end = max(0, start - 512), min(reference.get_reference_length(chrom), end + 512)
    region = reference.fetch(chrom, region_start, region_end).upper().encode()
    ref = region[start-region_start:end-region_start]
    eligible = bytearray(end - start)
    for left, right in targets:
        eligible[left - start:right - start] = b"\1" * (right - left)
    positions = set()
    for sample in samples:
        for read in sample.fetch(chrom, start, end):
            if read_tier(read) != ReadTier.TIER1 or not read.query_sequence:
                continue
            cigar = read.cigartuples
            if len(cigar or ()) == 1 and cigar[0][0] in (0, 7, 8):
                # Check the full ungapped span first. An exact match cannot
                # contribute a mismatch inside a clipped target interval.
                offset = read.reference_start - region_start
                if (offset >= 0 and len(read.query_sequence) == cigar[0][1]
                        and region.startswith(read.query_sequence.encode(), offset)):
                    continue
            read = _normalize_mapped_read(read, region, region_start)
            bases = read.query_sequence.upper().encode()
            query, mapped = 0, read.reference_start
            for op, length in read.cigartuples:
                if op in (0, 7, 8):
                    left, right = max(start, mapped), min(end, mapped + length)
                    if left < right:
                        observed = bases[query + left - mapped:query + right - mapped]
                        expected = ref[left - start:right - start]
                        if observed != expected:
                            positions.update(left + offset for offset in mismatch_offsets(observed, expected)
                                             if observed[offset] in b"ACGT" and eligible[left - start + offset])
                if op in (0, 1, 4, 7, 8):
                    query += length
                if op in (0, 2, 3, 7, 8):
                    mapped += length
    return positions


def call_shard(normal_bam: Path, tumor_bam: Path, fasta: Path, bed: Path | None, chrom: str, start: int, end: int,
               snv_vcf: Path, indel_vcf: Path, *, snv_model: EVSModel, indel_model: EVSModel,
               manta_vcf: Path | None = None, chromosome_depth: float | None = None,
               block: tuple[int, int] | None = None) -> dict | tuple:
    """Write BGZF VCFs and indexes for all case targets intersecting one shard."""
    if snv_vcf.resolve() == indel_vcf.resolve() or any(not path.name.endswith(".vcf.gz") for path in (snv_vcf, indel_vcf)):
        raise ValueError("Specify two distinct .vcf.gz outputs")
    started = perf_counter()
    with ExitStack() as stack:
        reference = stack.enter_context(pysam.FastaFile(fasta))
        length = reference.get_reference_length(chrom)
        if not 0 <= start < end <= length:
            raise ValueError(f"Invalid Strelka shard range for {chrom}")
        targets = target_ranges(bed, chrom, start, end) if bed is not None else [(start, end)]
        full_targets = targets
        if block is not None:
            lo, hi = block
            if (bed is None or chromosome_depth is not None or not 0 <= lo < hi <= len(targets)
                    or (lo and targets[lo][0] - targets[lo - 1][1] <= 5000)
                    or (hi < len(targets) and targets[hi][0] - targets[hi - 1][1] <= 5000)):
                raise ValueError("Strelka block must contain whole WES read-buffer regions")
            targets = targets[lo:hi]
        max_depth = None if chromosome_depth is None else chromosome_depth * 3
        max_candidate_depth = None if max_depth is None else max_depth * 3
        samples = [stack.enter_context(pysam.AlignmentFile(path)) for path in (normal_bam, tumor_bam)]
        seed_source = stack.enter_context(pysam.VariantFile(manta_vcf)) if manta_vcf is not None else None
        snvs, indels = [], []
        batches = 0
        snv_sites = indel_candidates = 0
        seconds = dict(snv_scan=0.0, snv_score=0.0, indel_scan=0.0, indel_score=0.0)
        source_regions = iter(_source_regions(targets))
        bed_source = stack.enter_context(pysam.TabixFile(str(bed))) if bed is not None else None
        source_end = -1
        # Share BAM decoding across nearby batches, never across the
        # caller's pileup reset boundary. Keep each batch and its own
        # realignment cache, reference context and scientific limits intact.
        chunks = list(target_batches(targets))
        window_end = -1
        for i, batch in enumerate(chunks):
            batches += 1
            left, right = batch[0][0], batch[-1][1]
            mark = perf_counter()
            if left >= source_end:
                source_start, source_end = next(source_regions)
                pileup_start = _source_pileup_start(chrom, source_start, source_end, length,
                                                    samples, seed_source, bed_source)
                span_history = ReadSpanHistory(samples, chrom, max(0, source_start - 149),
                                               min(length, source_end + 149))
                window_end = -1
            if right > window_end:
                window_end = right
                if bed is not None:
                    j = i + 1
                    while j < len(chunks) and chunks[j][-1][1] <= min(source_end, left + 16384):
                        window_end = chunks[j][-1][1]
                        j += 1
                windows = tuple(ReadWindow(sample, chrom, max(0, left - _BAM_CONTEXT),
                                           min(length, window_end + _BAM_CONTEXT), pileup_start=pileup_start,
                                           span_history=span_history)
                                for sample in samples)
            else:
                for window in windows:
                    if window.realignments is not None:
                        window.realignments.clear()
            inputs = *windows, reference
            positions = potential_snv_positions(windows, reference, chrom, batch)
            snv_sites += len(positions)
            seconds["snv_scan"] += perf_counter() - mark
            mark = perf_counter()
            scan_left, scan_right = max(0, left - INDEL_REALIGN_CONTEXT), min(length, right + INDEL_REALIGN_CONTEXT)
            discovered = discover_indels(*inputs, chrom, scan_left, scan_right, max_candidate_depth=max_candidate_depth)
            seeds = (manta_candidates(seed_source, chrom, scan_left, scan_right, reference=reference)
                     if seed_source is not None else ())
            # The release groups same-breakpoint alleles by inserted length, then deleted length.
            candidates = sorted(set(discovered).union(seeds),
                                key=lambda item: (item.position, len(item.alt), len(item.ref), item.alt))
            candidate_positions = [item.position for item in candidates]
            # The caller assigns primitive indels by the breakpoint following the VCF anchor.
            owned = [item for a, b in batch
                     for item in candidates[bisect_left(candidate_positions, a):bisect_left(candidate_positions, b)]]
            indel_candidates += len(owned)
            seconds["indel_scan"] += perf_counter() - mark
            mark = perf_counter()
            if positions or candidates:
                snvs.extend(call_snvs(*inputs, chrom, left, right, evs_model=snv_model, positions=positions,
                                      indel_candidates=tuple(candidates), targets=batch, chromosome_depth=chromosome_depth))
            seconds["snv_score"] += perf_counter() - mark
            mark = perf_counter()
            for candidate in owned:
                lo = bisect_left(candidate_positions, candidate.position - INDEL_REALIGN_CONTEXT)
                hi = bisect_right(candidate_positions, candidate.position + len(candidate.ref) + INDEL_REALIGN_CONTEXT - 1)
                competing = tuple(candidates[lo:hi])
                call = call_indel(*inputs, candidate, competing=competing, evs_model=indel_model)
                if call and call.score.quality:
                    indels.append(add_indel_window(call, *inputs, competing, targets=full_targets, evs_model=indel_model,
                                                   max_chromosome_depth=max_depth))
            seconds["indel_score"] += perf_counter() - mark
    summary = {"chrom": chrom, "start": start, "end": end, "targets": len(targets), "batches": batches,
            "target_bases": sum(b - a for a, b in targets), "snv_sites_screened": snv_sites,
            "indel_candidates": indel_candidates, "snvs": len(snvs), "indels": len(indels),
            "seconds": {**{k: round(v, 3) for k, v in seconds.items()}, "total": round(perf_counter() - started, 3)}}

    if block is not None:
        return summary, snvs, indels
    _publish_shard(fasta, snv_vcf, indel_vcf, snvs, indels, chromosome_depth)
    summary["seconds"]["total"] = round(perf_counter() - started, 3)
    return summary


def _publish_shard(fasta, snv_vcf, indel_vcf, snvs, indels, chromosome_depth):
    with ExitStack() as stack:
        outputs = []
        for destination, writer, calls in ((snv_vcf, write_snv_vcf, snvs), (indel_vcf, write_indel_vcf, indels)):
            destination.parent.mkdir(parents=True, exist_ok=True)
            temp = stack.enter_context(TemporaryDirectory(prefix=".strelka-", dir=destination.parent))
            staged = Path(temp) / destination.name
            options = {"wgs": chromosome_depth is not None} if writer is write_indel_vcf else {}
            writer(staged, fasta, calls, report_features=False, **options)
            outputs.append((staged, destination))
        for staged, destination in outputs:
            staged.replace(destination)
            staged.with_suffix(".gz.tbi").replace(destination.with_suffix(".gz.tbi"))


def shard_blocks(bed, chrom, start, end, workers):
    """Group complete read-buffer regions. Never cut within a source region."""
    targets = target_ranges(bed, chrom, start, end)
    total = sum(b - a for a, b in targets)
    if workers < 2 or total < 131072:
        return (None,)
    capacity = max(32768, (total + workers - 1) // workers)
    starts = [left for left, _ in targets]
    groups = []
    first = size = 0
    for left, right in _source_regions(targets):
        lo = bisect_left(starts, left)
        hi = bisect_left(starts, right, lo)
        weight = sum(b - a for a, b in targets[lo:hi])
        if size and size + weight > capacity:
            groups.append((first, lo))
            first, size = lo, 0
        size += weight
    if not groups:
        return (None,)
    return (*groups, (first, len(targets)))


def publish_blocks(fasta, snvs_path, indels_path, parts):
    """Publish a single WES shard in its original batch and candidate order."""
    head = parts[0][0]
    summary = {k: head[k] for k in ("chrom", "start", "end")}
    for key in ("targets", "target_bases", "batches", "snv_sites_screened", "indel_candidates", "snvs", "indels"):
        summary[key] = sum(row[key] for row, _, _ in parts)
    summary["seconds"] = {key: round(sum(row["seconds"][key] for row, _, _ in parts), 3)
                          for key in head["seconds"]}
    _publish_shard(fasta, snvs_path, indels_path,
                   [item for _, values, _ in parts for item in values],
                   [item for _, _, values in parts for item in values], None)
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = ArgumentParser(description=__doc__)
    for name in ("normal_bam", "tumor_bam", "fasta", "targets_bed"):
        parser.add_argument(name, type=Path)
    parser.add_argument("region", help="CHROM:START-END, one-based inclusive")
    for flag in ("snv-vcf", "indel-vcf", "snv-evs-model", "indel-evs-model"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--manta-indels", type=Path)
    args = parser.parse_args(argv)
    chrom, coordinates = args.region.rsplit(":", 1)
    first, last = map(int, coordinates.replace(",", "").split("-"))
    result = call_shard(args.normal_bam, args.tumor_bam, args.fasta, args.targets_bed, chrom, first - 1, last,
                        args.snv_vcf, args.indel_vcf, snv_model=EVSModel.load(args.snv_evs_model, "SNV"),
                        indel_model=EVSModel.load(args.indel_evs_model, "INDEL"), manta_vcf=args.manta_indels)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
