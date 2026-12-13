"""Generate and select Manta DNA structural-variant candidates."""

import atexit
from collections.abc import Iterable, Mapping
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from functools import cache, partial
from gzip import open as gzip_open
from itertools import islice
from multiprocessing import get_context
from pathlib import Path

import pysam

from .manta_candidates import NoiseRates, group_junctions, rescan_candidate_edge
from .manta_graph import CandidateEdge
from .manta_depth import chromosome_depths
from .manta_graph_scan import FragmentRanges, discover_calling_inputs, discover_paired_wes_graph_evidence
from .manta_refinement import (Breakend, _REVERSE_COMPLEMENT, local_candidate_region, refine_local_indels,
                               refine_spanning_junction)
from .vcf_shards import publish_vcf


@dataclass(frozen=True)
class MantaCandidateRecord:
    contig: str
    position: int
    end: int
    reference: str
    alternate: str
    identifier: str
    info: str


_AMBIGUOUS = str.maketrans(dict.fromkeys("MRWSYKVHDBX", "N"))
_SMALL_INDEL_HEADER = (
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
    '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Length of the inserted or deleted sequence">',
    '##INFO=<ID=CIGAR,Number=A,Type=String,Description="CIGAR alignment for each alternate indel allele">',
    '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="Confidence interval around POS">',
    '##INFO=<ID=HOMLEN,Number=.,Type=Integer,Description="Length of identical breakpoint homology">',
    '##INFO=<ID=HOMSEQ,Number=.,Type=String,Description="Sequence of identical breakpoint homology">',
    '##INFO=<ID=UPSTREAM_PAIR_COUNT,Number=1,Type=Integer,Description="Upstream local pair count">',
    '##INFO=<ID=DOWNSTREAM_PAIR_COUNT,Number=1,Type=Integer,Description="Downstream local pair count">',
    '##INFO=<ID=PAIR_COUNT,Number=1,Type=Integer,Description="Supporting pairs with both reads mapped">',
)
_BREAKEND_HEADER = (
    '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">',
    '##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakend">',
    '##INFO=<ID=EVENT,Number=1,Type=String,Description="ID of the associated rearrangement event">',
    '##INFO=<ID=SVINSLEN,Number=.,Type=Integer,Description="Length of the inserted sequence">',
    '##INFO=<ID=SVINSSEQ,Number=.,Type=String,Description="Inserted sequence">',
    '##INFO=<ID=BND_PAIR_COUNT,Number=1,Type=Integer,Description="Mapped read count at this breakend">',
)
_INDEL_JUNCTION_HEADER = (
    '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="Confidence interval around END">',
    '##INFO=<ID=LEFT_SVINSSEQ,Number=.,Type=String,Description="Left portion of a partially assembled insertion">',
    '##INFO=<ID=RIGHT_SVINSSEQ,Number=.,Type=String,Description="Right portion of a partially assembled insertion">',
    '##ALT=<ID=DEL,Description="Deletion">',
    '##ALT=<ID=INS,Description="Insertion">',
    '##ALT=<ID=DUP:TANDEM,Description="Tandem duplication">',
)


def small_indels_for_edge(sources, reference, edge: CandidateEdge,
                          ranges: tuple[FragmentRanges | None, FragmentRanges | None], noise: tuple[NoiseRates, NoiseRates],
                          *, maximum_size: int = 49, chromosome_depth=None) -> tuple[MantaCandidateRecord, ...]:
    """Rescan a graph edge and report assembled explicit alleles within Strelka's limit."""
    groups = group_junctions(rescan_candidate_edge(sources, reference, edge, ranges, noise,
                                                    chromosome_depth=chromosome_depth))
    return _local_indel_records(reference, edge, groups, maximum_size,
                                lambda region: refine_local_indels(sources, reference, region,
                                                                   chromosome_depth=chromosome_depth))


def _local_indel_records(reference, edge, groups, maximum_size, assemble, *, models=None):
    covered: list[Breakend] = []
    records = []
    for group in groups:
        for candidate in group:
            region = local_candidate_region(candidate.first, candidate.second)
            if region is None:
                continue
            if candidate.second is not None:
                if candidate.spanning_count < 2:
                    continue
                covered.append(region)
            elif any(prior.contig == region.contig and prior.start <= region.start and region.stop <= prior.stop
                     for prior in covered):
                continue
            first, second = candidate.sources
            counts = (f"UPSTREAM_PAIR_COUNT={first.count['local_pair'] + first.count['pair']}",
                      f"DOWNSTREAM_PAIR_COUNT={second.count['local_pair'] + second.count['pair']}",
                      f"PAIR_COUNT={first.count['pair']}")
            for index, indel in enumerate(assemble(region)):
                begin, end = indel.left_breakpoint, indel.right_breakpoint
                deleted, inserted = end - begin - 1, len(indel.inserted)
                if begin < 0:
                    continue
                if indel.partial_insertion is not None:
                    record = _partial_insertion_record(reference, edge, candidate, indel, region.contig, counts)
                    records.append(record)
                    if models is not None:
                        models[record.identifier] = candidate, indel
                    continue
                if max(deleted, inserted) > maximum_size:
                    continue
                ref = reference.fetch(region.contig, begin, end).upper().translate(_AMBIGUOUS)
                if not ref:
                    continue
                alt = ref[0] + indel.inserted
                sv_type = "INS" if inserted > end - begin else "DEL"
                sv_length = inserted if inserted > deleted else -deleted
                identifier = (f"Manta{sv_type}:{edge.locus_id}:{edge.first_id}:{edge.second_id}:"
                              f"{candidate.identifier}:{indel.assembly_index}:{index}")
                cigar = "1M" + "".join(f"{size}{op}" for op, size in indel.cigar)
                info = [f"END={end}", f"SVTYPE={sv_type}", f"SVLEN={sv_length}", f"CIGAR={cigar}"]
                if indel.repeat_width:
                    width = indel.repeat_width
                    homology = reference.fetch(region.contig, begin + 1, begin + width + 1)
                    info.extend((f"CIPOS=0,{width}", f"HOMLEN={width}", f"HOMSEQ={homology.upper().translate(_AMBIGUOUS)}"))
                records.append(MantaCandidateRecord(region.contig, begin + 1, end, ref, alt, identifier,
                                                    ";".join((*info, *counts))))
                if models is not None:
                    models[identifier] = candidate, indel
    return tuple(records)


def _partial_insertion_record(reference, edge, candidate, indel, contig, counts):
    begin, end = indel.left_breakpoint, indel.right_breakpoint
    ref = reference.fetch(contig, begin, begin + 1).upper().translate(_AMBIGUOUS)
    info = [f"END={end}", "SVTYPE=INS"]
    if width := indel.repeat_width:
        homology = reference.fetch(contig, begin + 1, begin + width + 1).upper().translate(_AMBIGUOUS)
        info.extend((f"CIPOS=0,{width}", f"CIEND=0,{width}", f"HOMLEN={width}", f"HOMSEQ={homology}"))
    left, right = indel.partial_insertion
    info.extend((f"LEFT_SVINSSEQ={left}", f"RIGHT_SVINSSEQ={right}", *counts))
    identifier = (f"MantaINS:{edge.locus_id}:{edge.first_id}:{edge.second_id}:"
                  f"{candidate.identifier}:{indel.assembly_index}:0")
    return MantaCandidateRecord(contig, begin + 1, end, ref, "<INS>", identifier, ";".join(info))


def precise_breakends_for_edge(sources, reference, edge: CandidateEdge,
                               ranges: tuple[FragmentRanges, FragmentRanges],
                               noise: tuple[NoiseRates, NoiseRates]) -> tuple[MantaCandidateRecord, ...]:
    """Assemble precise translocation and inversion breakends from one graph edge."""
    return breakends_for_edge(sources, reference, edge, ranges, noise, include_imprecise=False)


def breakends_for_edge(sources, reference, edge: CandidateEdge,
                        ranges: tuple[FragmentRanges, FragmentRanges], noise: tuple[NoiseRates, NoiseRates], *,
                        include_imprecise: bool = True) -> tuple[MantaCandidateRecord, ...]:
    """Assemble breakends and retain supported low-resolution pairs when requested."""
    groups = group_junctions(rescan_candidate_edge(sources, reference, edge, ranges, noise))
    return _breakend_junction_records(sources, reference, edge, groups, include_imprecise)


def _breakend_junction_records(sources, reference, edge, groups, include_imprecise, *, models=None, chromosome_depth=None):
    records = []
    for group in groups:
        junctions = []
        for candidate in group:
            first, second = candidate.first, candidate.second
            if (second is None or candidate.spanning_count < 2
                    or (first.contig == second.contig and first.direction != second.direction)):
                continue
            arms = tuple(Breakend(bp.contig, bp.start, bp.stop, bp.direction) for bp in (first, second))
            event = refine_spanning_junction(sources, reference, *arms, chromosome_depth=chromosome_depth)
            if event is not None:
                junctions.append((candidate, event, (event.first, event.second), candidate.spanning_count))
            elif include_imprecise:
                junctions.append((candidate, None, arms, candidate.sources[0].count["pair"]))
        if not junctions or max(count for _, _, _, count in junctions) < 3:
            continue
        for candidate, event, arms, count in junctions:
            if count >= 2:
                for record in _breakend_records(reference, edge, candidate, event, arms):
                    records.append(record)
                    if models is not None:
                        models[record.identifier] = candidate, event
    return tuple(records)


def _breakend_records(reference, edge, candidate, event, arms):
    assembly = event.assembly_index if event is not None else 0
    identifier = f"MantaBND:{edge.locus_id}:{edge.first_id}:{edge.second_id}:{candidate.identifier}:{assembly}:0"
    same_direction = arms[0].side == arms[1].side
    positions = tuple(bp.start + 1 if event else (bp.start + bp.stop - 1) // 2 + 1 for bp in arms)
    for index, (local, position, evidence) in enumerate(zip(arms, positions, candidate.sources, strict=True)):
        remote = arms[1 - index]
        base = reference.fetch(local.contig, position - 1, position).upper().translate(_AMBIGUOUS)
        if not base:
            continue
        sequence = event.inserted if event is not None else ""
        if index and same_direction:
            sequence = sequence.translate(_REVERSE_COMPLEMENT)[::-1]
        mate_position = remote.stop if event and same_direction else positions[1 - index]
        bracket = "]" if remote.side == "right" else "["
        address = f"{bracket}{remote.contig}:{mate_position}{bracket}"
        alternate = base + sequence + address if local.side == "right" else address + sequence + base
        info = ["SVTYPE=BND", f"MATEID={identifier}:{1 - index}"]
        if event is None:
            info.append("IMPRECISE")
        if homology := local.stop - local.start - 1:
            info.append(f"CIPOS={local.start + 1 - position},{local.stop - position}")
            if event is not None:
                bases = reference.fetch(local.contig, local.start + 1, local.stop).upper().translate(_AMBIGUOUS)
                info.extend((f"HOMLEN={homology}", f"HOMSEQ={bases}"))
        if sequence:
            info.extend((f"SVINSLEN={len(sequence)}", f"SVINSSEQ={sequence}"))
        pair_count = evidence.count["pair"]
        info.extend((f"BND_PAIR_COUNT={evidence.count['local_pair'] + pair_count}", f"PAIR_COUNT={pair_count}"))
        yield MantaCandidateRecord(local.contig, position, position, base, alternate, f"{identifier}:{index}", ";".join(info))


def _breakend_center(bp: Breakend) -> int:
    return (bp.start + bp.stop - 1) // 2


def _indel_junction_record(reference, edge, candidate, event, arms, minimum_size: int):
    first_index = int(arms[0].start > arms[1].start)
    first, second = arms[first_index], arms[1 - first_index]
    inserted = event.inserted if event is not None else ""
    first_center, second_center = _breakend_center(first), _breakend_center(second)
    if max(abs(second_center - first_center) - 1, len(inserted)) < minimum_size:
        return None
    precise = event is not None
    if not precise and second_center <= first_center:
        return None
    anchor, endpoint = (first.start, second.start) if precise else (first_center, second_center)
    position = anchor + int(first.side == "right")
    end = endpoint + int(second.side == "right")
    if position < 1 or end < position:
        return None

    duplicated = first.side == "left"
    span = second.start - first.start
    deleted = end - position
    if duplicated:
        kind, symbol, length = "DUP", "DUP:TANDEM", deleted
    else:
        kind = symbol = "INS" if len(inserted) > span else "DEL"
        length = len(inserted) if len(inserted) > deleted else -deleted
    explicit = precise and not duplicated and max(span, len(inserted)) <= 1000
    ref = reference.fetch(first.contig, position - 1, end if explicit else position).upper().translate(_AMBIGUOUS)
    if not ref:
        return None
    alt = ref[0] + inserted if explicit else f"<{symbol}>"
    info = [f"END={end}", f"SVTYPE={kind}", f"SVLEN={length}"]
    if explicit:
        operation = (f"{len(inserted)}I" if inserted else "") + (f"{deleted}D" if deleted else "")
        if operation:
            info.append(f"CIGAR=1M{operation}")
    if not precise:
        info.append("IMPRECISE")
    for name, arm, center in (("CIPOS", first, anchor), ("CIEND", second, endpoint)):
        if arm.stop - arm.start > 1 and (name == "CIPOS" or not explicit):
            info.append(f"{name}={arm.start - center},{arm.stop - center - 1}")
    if precise and (width := first.stop - first.start - 1):
        homology = reference.fetch(first.contig, position, position + width).upper().translate(_AMBIGUOUS)
        info.extend((f"HOMLEN={width}", f"HOMSEQ={homology}"))
    if inserted and not explicit:
        info.extend((f"SVINSLEN={len(inserted)}", f"SVINSSEQ={inserted}"))
    up, down = candidate.sources[first_index].count, candidate.sources[1 - first_index].count
    info.extend((f"UPSTREAM_PAIR_COUNT={up['local_pair'] + up['pair']}",
                 f"DOWNSTREAM_PAIR_COUNT={down['local_pair'] + down['pair']}", f"PAIR_COUNT={up['pair']}"))
    assembly = event.assembly_index if precise else 0
    identifier = (f"Manta{symbol}:{edge.locus_id}:{edge.first_id}:{edge.second_id}:"
                  f"{candidate.identifier}:{assembly}:0")
    return MantaCandidateRecord(first.contig, position, end, ref, alt, identifier, ";".join(info))


def indel_junctions_for_edge(sources, reference, edge: CandidateEdge,
                             ranges: tuple[FragmentRanges, FragmentRanges],
                             noise: tuple[NoiseRates, NoiseRates], *,
                             minimum_size: int = 8) -> tuple[MantaCandidateRecord, ...]:
    """Assemble facing and outward intrachromosomal junctions from one graph edge."""
    candidates = rescan_candidate_edge(sources, reference, edge, ranges, noise, minimum_size=minimum_size)
    return _indel_junction_records(sources, reference, edge, group_junctions(candidates), minimum_size,
                                    lambda region: refine_local_indels(sources, reference, region, minimum_size))


def _indel_junction_records(sources, reference, edge, groups, minimum_size, assemble, *, models=None, chromosome_depth=None):
    records = []
    for group in groups:
        junctions = []
        supporting = []
        for candidate in group:
            first, second = candidate.first, candidate.second
            if second is None or candidate.spanning_count < 2:
                continue
            arms = tuple(Breakend(bp.contig, bp.start, bp.stop, bp.direction) for bp in (first, second))
            is_indel = first.contig == second.contig and first.direction != second.direction
            region = local_candidate_region(first, second)
            if region is not None:
                local = assemble(region)
                if local:
                    supporting.append(candidate.spanning_count)
                    continue
                event = None
            elif is_indel or len(group) > 1:
                event = refine_spanning_junction(sources, reference, *arms, minimum_size=minimum_size,
                                                 chromosome_depth=chromosome_depth)
            else:
                continue
            count = candidate.spanning_count if event is not None else candidate.sources[0].count["pair"]
            supporting.append(count)
            if is_indel and count >= 2:
                refined_arms = (event.first, event.second) if event is not None else arms
                record = _indel_junction_record(reference, edge, candidate, event, refined_arms, minimum_size)
                if record is not None:
                    junctions.append((record, candidate, event))
        if supporting and max(supporting) >= 3:
            for record, candidate, event in junctions:
                records.append(record)
                if models is not None:
                    models[record.identifier] = candidate, event
    return tuple(records)


def candidate_variants_for_edge(sources, reference, edge: CandidateEdge,
                                ranges: tuple[FragmentRanges | None, FragmentRanges | None],
                                noise: tuple[NoiseRates, NoiseRates], *, models=None,
                                chromosome_depth=None) -> tuple[MantaCandidateRecord, ...]:
    """Collect local indels and paired breakend candidates with one evidence scan."""
    groups = tuple(group_junctions(rescan_candidate_edge(sources, reference, edge, ranges, noise,
                                                        collect_fragments=models is not None,
                                                        chromosome_depth=chromosome_depth)))
    rescue = edge.isolated and all(candidate.second is None for group in groups for candidate in group)

    @cache
    def assemble(region):
        return refine_local_indels(sources, reference, region, rescue_large_insertions=rescue,
                                   chromosome_depth=chromosome_depth)

    return (*_local_indel_records(reference, edge, groups, 1000, assemble, models=models),
            *_indel_junction_records(sources, reference, edge, groups, 8, assemble, models=models,
                                     chromosome_depth=chromosome_depth),
            *_breakend_junction_records(sources, reference, edge, groups, True, models=models,
                                        chromosome_depth=chromosome_depth))


def _write_candidates(records, lengths, output, header):
    ranks = {contig: rank for rank, contig in enumerate(lengths)}
    ordered = sorted(records, key=lambda item: (ranks[item.contig], item.position, item.end, item.reference,
                                               item.alternate, item.identifier))
    with publish_vcf(output) as plain, plain.open("w") as stream:
        stream.write("##fileformat=VCFv4.1\n##source=nextneopi.manta\n")
        for contig, length in lengths.items():
            stream.write(f"##contig=<ID={contig},length={length}>\n")
        for line in header:
            stream.write(line + "\n")
        stream.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for item in ordered:
            stream.write(f"{item.contig}\t{item.position}\t{item.identifier}\t{item.reference}\t"
                         f"{item.alternate}\t.\t.\t{item.info}\n")
    return len(ordered)


def write_small_indel_candidates(records: Iterable[MantaCandidateRecord], lengths: Mapping[str, int],
                                 output: Path) -> int:
    """Publish a coordinate-sorted, indexed small-indel candidate VCF."""
    return _write_candidates(records, lengths, output, _SMALL_INDEL_HEADER)


def write_precise_breakend_candidates(records: Iterable[MantaCandidateRecord], lengths: Mapping[str, int],
                                      output: Path) -> int:
    """Publish paired interchromosomal breakends with their mate links and homology."""
    return _write_candidates(records, lengths, output, (*_SMALL_INDEL_HEADER, *_BREAKEND_HEADER))


def _open_refinement_inputs(stack, fasta, normal, tumor):
    reference = stack.enter_context(pysam.FastaFile(str(fasta)))
    sources = tuple(stack.enter_context(pysam.AlignmentFile(str(path), reference_filename=str(fasta)))
                    for path in (normal, tumor))
    return sources, reference


_worker_inputs = None


def _initialize_refinement_worker(fasta, normal, tumor):
    global _worker_inputs
    with ExitStack() as stack:
        _worker_inputs = _open_refinement_inputs(stack, fasta, normal, tumor)
        atexit.register(stack.pop_all().close)


def _refine_batch(job) -> tuple[MantaCandidateRecord, ...]:
    sources, reference = _worker_inputs
    edges, ranges, noise, refine = job
    return tuple(record for edge in edges for record in refine(sources, reference, edge, ranges, noise))


def _render_paired_wes_candidates(fasta, normal, tumor, graph, ranges, counts, output, *, workers, spanning):
    refine = breakends_for_edge if spanning else small_indels_for_edge
    publish = write_precise_breakend_candidates if spanning else write_small_indel_candidates
    return _render_candidate_edges(fasta, normal, tumor, graph, ranges, counts, output, workers, refine, publish)


def _render_candidate_edges(fasta, normal, tumor, graph, ranges, counts, output, workers, refine, publish):
    noise = tuple(NoiseRates.from_counts(sample["primary"], sample["semialigned"], sample["anomalous_pair"],
                                        sample["split"], sample["split_anomalous_pair"]) for sample in counts)
    edges = iter(graph.candidate_edges())
    with pysam.FastaFile(str(fasta)) as reference:
        lengths = dict(zip(reference.references, reference.lengths, strict=True))
    output.parent.mkdir(parents=True, exist_ok=True)
    if workers == 1:
        with ExitStack() as stack:
            sources, reference = _open_refinement_inputs(stack, fasta, normal, tumor)
            records = (record for edge in edges for record in refine(sources, reference, edge, ranges, noise))
            return publish(records, lengths, output)
    jobs = ((batch, ranges, noise, refine) for batch in iter(lambda: tuple(islice(edges, 64)), ()))
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                             initializer=_initialize_refinement_worker, initargs=(fasta, normal, tumor)) as pool:
        return publish((record for batch in pool.map(_refine_batch, jobs) for record in batch), lengths, output)


def write_paired_wes_small_indels(fasta: Path, normal: Path, tumor: Path, bed: Path,
                                  output: Path, *, workers: int = 1) -> int:
    """Generate an indexed small-indel VCF from indexed paired WES BAMs and targets."""
    graph, ranges, counts = discover_paired_wes_graph_evidence(fasta, normal, tumor, bed, workers=workers)
    return _render_paired_wes_candidates(fasta, normal, tumor, graph, ranges, counts, output,
                                         workers=workers, spanning=False)


def write_paired_wes_breakends(fasta: Path, normal: Path, tumor: Path, bed: Path,
                              output: Path, *, workers: int = 1) -> int:
    """Generate an indexed candidate VCF for translocation and inversion breakends."""
    graph, ranges, counts = discover_paired_wes_graph_evidence(fasta, normal, tumor, bed, workers=workers)
    return _render_paired_wes_candidates(fasta, normal, tumor, graph, ranges, counts, output,
                                         workers=workers, spanning=True)


def write_indel_junction_candidates(records: Iterable[MantaCandidateRecord], lengths: Mapping[str, int],
                                    output: Path) -> int:
    """Publish deletion and duplication junctions with their confidence intervals."""
    return _write_candidates(records, lengths, output, (*_SMALL_INDEL_HEADER, *_BREAKEND_HEADER,
                                                        *_INDEL_JUNCTION_HEADER))


def write_paired_wes_indel_junctions(fasta: Path, normal: Path, tumor: Path, bed: Path,
                                    output: Path, *, workers: int = 1) -> int:
    """Generate an indexed junction candidate VCF from paired WES BAMs and targets."""
    graph, ranges, counts = discover_paired_wes_graph_evidence(fasta, normal, tumor, bed, workers=workers)
    return _render_candidate_edges(fasta, normal, tumor, graph, ranges, counts, output, workers,
                                   indel_junctions_for_edge, write_indel_junction_candidates)


def write_paired_wes_candidate_variants(fasta: Path, normal: Path, tumor: Path, bed: Path,
                                        output: Path, *, workers: int = 1) -> int:
    """Compatibility entry point for exome candidate generation."""
    return write_candidate_variants(fasta, normal, tumor, bed, output, exome=True, workers=workers)


def write_candidate_variants(fasta, normal, tumor, bed, output, *, exome, paired_samples=(True, True), workers=1,
                             small_only=False):
    """Write indexed candidate VCFs for targeted or whole-genome inputs."""
    if workers < 1 or (exome and bed is None):
        raise ValueError("Manta candidate discovery requires workers and an indexed BED for exome inputs")
    depth = None if exome else chromosome_depths(fasta, normal, targets=bed, workers=workers)
    graph, ranges, counts, _ = discover_calling_inputs(fasta, normal, tumor, bed, workers=workers,
                                                       chromosome_depth=depth, paired_samples=paired_samples)
    refine = small_indels_for_edge if small_only else candidate_variants_for_edge
    publish = write_small_indel_candidates if small_only else write_indel_junction_candidates
    return _render_candidate_edges(fasta, normal, tumor, graph, ranges, counts, output, workers,
                                   partial(refine, chromosome_depth=depth), publish)


def select_small_indels(candidates: Path, output: Path, maximum_size: int = 49) -> int:
    """Preserve headers, record text and order when selecting explicit small alleles."""
    if maximum_size < 1:
        raise ValueError("The maximum small-indel length must be positive")
    open_source = gzip_open if candidates.suffix == ".gz" else open
    count = 0
    limit = maximum_size + 1
    with open_source(candidates, "rt") as source, publish_vcf(output) as plain, plain.open("w") as destination:
        for line in source:
            if line.startswith("#"):
                destination.write(line)
                continue
            _, _, _, ref, alt, _ = line.split("\t", 5)
            if any(symbol in alt for symbol in ("<", "[", "]", ":")):
                continue
            if "," in alt:
                raise ValueError("Manta candidate records must have a single alternate allele")
            if max(len(ref), len(alt)) <= limit:
                destination.write(line)
                count += 1
    return count
