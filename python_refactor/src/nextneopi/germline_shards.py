"""Single-sample diploid germline calls from a coordinate-sorted and indexed BAM."""

from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from decimal import Decimal, ROUND_HALF_UP
from itertools import combinations, groupby
from math import ceil, log, log10, sqrt
from multiprocessing import get_context
from multiprocessing.util import Finalize
from pathlib import Path

import numpy as np
import pysam
from scipy.special import ndtri
from scipy.stats import fisher_exact, rankdata

from . import pair_hmm_batch
from .diploid_genotypes import diploid_likelihoods
from .genome_intervals import load_targets
from .germline_activity import scan_germline_activity
from .germline_allele_frequency import diploid_allele_frequency
from .germline_pair_hmm import read_single_precision_likelihoods as read_likelihoods
from .germline_read_clip import germline_assembly_reads
from .germline_sampling import ASSEMBLY_PADDING, SampledSource, assembly_regions, dense_read_starts
from .java_random import JavaRandom
from .local_assembly import ReadFeatures, assemble
from .mutect_genotyping_region import best_haplotype_in_order, genotyping_region, realign_assembly_reads, subset_read
from .mutect_shards import _likelihood_input
from .somatic_region import event_loci
from .somatic_vcf import trim_alleles
from .vcf_shards import publish_vcf


_INFO_PRECISION = {"BaseQRankSum": 3, "ExcessHet": 4, "FS": 3, "MQ": 2,
                   "MQRankSum": 3, "QD": 2, "ReadPosRankSum": 3, "SOR": 3}
_MAX_ALTERNATE_ALLELES = 6
_RANK_SUM_PRECISION = Decimal("0.001")


@dataclass(frozen=True)
class GermlineCall:
    position: int
    alleles: tuple[str, ...]
    genotype: tuple[int, int]
    allelic_depth: tuple[int, ...]
    phred: tuple[int, ...]
    quality: float
    depth: int
    maximum_likelihood_counts: tuple[int, ...]
    annotations: dict[str, float]


def _informative_reads(likelihoods: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    best, second = np.argsort(-likelihoods, axis=0, kind="stable")[:2]
    columns = np.arange(likelihoods.shape[1])
    with np.errstate(invalid="ignore"):
        informative = likelihoods[best, columns] - likelihoods[second, columns] > .2
    return best, informative


def genotype_locus(position: int, alleles: tuple[str, ...], likelihoods: np.ndarray,
                   *, minimum_confidence: float = 30.0, covered_by_deletion: bool = False,
                   read_features: tuple[ReadFeatures, ...] = (),
                   annotation_only: tuple[ReadFeatures, ...] = ()) -> GermlineCall | None:
    """Marginalize diploid genotypes, subset the emitted alleles and assign the genotype."""
    if not likelihoods.shape[1]:
        return None
    diploid = diploid_likelihoods(likelihoods)
    phred = np.asarray(diploid.phred)
    genotype_alleles = range(len(alleles))
    allele_names = alleles
    genotype_phred = phred
    if len(alleles) > 1 + _MAX_ALTERNATE_ALLELES:
        best = int(phred.argmin())
        # With one sample, the only nonzero support comes from the most likely genotype.
        supported = frozenset(diploid.genotypes[best]) if phred[best] < phred[0] else frozenset()
        keep_alt = sorted(range(1, len(alleles)), key=lambda index: (index not in supported, index))
        genotype_alleles = [0, *sorted(keep_alt[:_MAX_ALTERNATE_ALLELES])]
        available = frozenset(genotype_alleles)
        allele_names = tuple(alleles[index] for index in genotype_alleles)
        genotype_phred = phred[[i for i, (a, b) in enumerate(diploid.genotypes) if a in available and b in available]]
    reported = diploid_allele_frequency(-genotype_phred / 10, allele_names)
    quality = -10 * reported.log10_no_variant
    if quality < minimum_confidence:
        return None
    keep = [0, *(i for i, absent in zip(genotype_alleles[1:], reported.log10_allele_absent, strict=True)
                 if -10 * absent >= minimum_confidence and (alleles[i] != "*" or covered_by_deletion))]
    if not any(alleles[i] != "*" for i in keep[1:]):
        return None
    subindex = {original: index for index, original in enumerate(keep)}
    retained = [(i, (subindex[a], subindex[b]))
                for i, (a, b) in enumerate(diploid.genotypes) if a in subindex and b in subindex]
    subset_phred = phred[[i for i, _ in retained]]
    best = int(subset_phred.argmin())
    matrix = likelihoods[keep]
    best_allele, informative = _informative_reads(matrix)
    depths = np.bincount(best_allele[informative], minlength=len(keep))
    genotype = retained[best][1]
    emitted = tuple(alleles[i] for i in keep)
    sequences = tuple(allele for allele in emitted if allele != "*")
    trim = 0
    maximum_trim = min(map(len, sequences)) - 1
    while trim < maximum_trim and len({allele[-1 - trim] for allele in sequences}) == 1:
        trim += 1
    if trim:
        emitted = tuple(allele if allele == "*" else allele[:-trim] for allele in emitted)
    annotations = {}
    if read_features:
        # Site annotations use the best allele before the output call subsets its alleles.
        if len(keep) < len(alleles):
            best_allele, informative = _informative_reads(likelihoods)
            informative &= np.isin(best_allele, keep)
        strands = np.asarray([feature.reverse for feature in read_features], dtype=int)
        table = np.zeros((2, 2), dtype=int)
        np.add.at(table, ((best_allele[informative] != 0).astype(int), strands[informative]), 1)
        annotations["FS"], annotations["SOR"] = strand_statistics(table)
        mapqs = [feature.mapping_quality for feature in (*read_features, *annotation_only)
                 if feature.mapping_quality != 255]
        if mapqs:
            annotations["MQ"] = round(sqrt(sum(q * q for q in mapqs) / len(mapqs)), 2)
        mq_groups = ([], [])
        bq_groups = ([], [])
        position_groups = ([], [])
        for index in np.flatnonzero(informative):
            feature = read_features[index]
            if feature.mapping_quality in (0, 255):
                continue
            group = int(best_allele[index] != 0)
            mq_groups[group].append(feature.mapping_quality)
            if (mapped := feature.reference_offset(position)) is not None:
                offset, has_base = mapped
                if has_base:
                    bq_groups[group].append(feature.alignment_qualities[offset])
                position_groups[group].append(feature.distance_from_end(offset))
            elif (feature.positions and feature.positions[0] is None
                  and next((p for p in feature.positions if p is not None), None) == position + len(alleles[0])):
                position_groups[group].append(0)
        for key, (ref_values, alt_values) in (("MQRankSum", mq_groups), ("BaseQRankSum", bq_groups),
                                               ("ReadPosRankSum", position_groups)):
            if ref_values and alt_values:
                score = Decimal(str(rank_sum(alt_values, ref_values)))
                annotations[key] = float(score.quantize(_RANK_SUM_PRECISION, rounding=ROUND_HALF_UP))
    return GermlineCall(position, emitted, genotype, tuple(depths.tolist()),
                        tuple((subset_phred - subset_phred[best]).tolist()), quality, matrix.shape[1] + len(annotation_only),
                        tuple(reported.alternate_counts[genotype_alleles.index(i) - 1] for i in keep[1:]), annotations)


def strand_statistics(table: np.ndarray) -> tuple[float, float]:
    """Return Phred Fisher-strand and symmetric strand odds statistics."""
    counts = np.asarray(table, dtype=int)
    if counts.shape != (2, 2) or np.any(counts < 0):
        raise ValueError("Strand statistics require nonnegative reference and alternate strand counts")
    total = int(counts.sum())
    fs_counts = (counts / (total / 200)).astype(int) if total > 400 else counts
    p = fisher_exact(fs_counts).pvalue if total > 2 else 1.0
    rf, rr, af, ar = (int(value) + 1 for value in counts.flat)
    ratio = (rf / rr) * (ar / af) + (rr / rf) * (af / ar)
    sor = log(ratio) + log(min(rf, rr) / max(rf, rr)) - log(min(af, ar) / max(af, ar))
    return round(abs(10 * log10(max(p, 1e-320))), 3), round(sor, 3)


def rank_sum(alternate: list[float], reference: list[float]) -> float:
    """Compare alternate and reference read annotations with the one-sided rank-sum Z score."""
    alt_count, ref_count = len(alternate), len(reference)
    if not alt_count or not ref_count:
        return float("nan")
    combined = np.asarray(alternate + reference)
    ranks = rankdata(combined)
    size = len(combined)
    observed = ranks[:alt_count].sum()
    if max(alt_count, ref_count) < 10:
        doubled_ranks = (2 * ranks).astype(int).tolist()
        low = equal = total = 0
        for subset in combinations(doubled_ranks, alt_count):
            score = sum(subset)
            low += score < 2 * observed
            equal += score == 2 * observed
            total += 1
        return float(ndtri((low + .5 * equal) / total))
    _, ties = np.unique(combined, return_counts=True)
    ties = ties[ties < size].astype(float)
    correction = float((ties ** 3 - ties).sum())
    pairs = alt_count * ref_count
    u = observed - alt_count * (alt_count + 1) / 2
    spread = sqrt(pairs / 12 * (size + 1 - correction / (size * (size - 1))))
    return float((u - .5 * pairs + (.5 if correction else 0.)) / spread)


def _window_calls(reads, reference, contig, start, stop, sample, length):
    left, right = max(0, start - ASSEMBLY_PADDING), min(length, stop + ASSEMBLY_PADDING)
    sequence = reference.fetch(contig, left, right).upper()
    sequence = "".join(b if b in "ACGT" else "N" for b in sequence)
    clipped = germline_assembly_reads(reads, sample, contig, left, right, length)
    candidates = assemble(sequence.encode("ascii"), clipped, minimum_support=2, combine_graphs=True,
                          reverse_path_ties=True, germline_graph=True).candidates
    if len(candidates) <= 1:
        return
    region = genotyping_region(sequence, candidates, start - left, stop - left, max_mnp_distance=0,
                                repeat_reference_limit=None, require_aligned_haplotype_ends=True)
    if region is None:
        return
    first, last, candidates, (call_start, call_stop) = region
    candidates = tuple(sorted(candidates, key=lambda candidate: (len(candidate.bases), candidate.bases)))
    retained = []
    filtered = []
    likelihoods = []
    contig_index = reads.get_tid(contig)
    reference_bases = sequence[first:last].encode("ascii")
    haplotypes = tuple(candidate.bases.encode("ascii") for candidate in candidates)
    eligible = []
    for read in clipped:
        clipped_read = subset_read(read, left + first, left + last, keep_edge_insertions=True)
        if clipped_read is None:
            continue
        features = clipped_read.features
        # Keep discordant mates for depth and mapping quality annotations only.
        if (features.flags & 0x9) == 0x1 and features.mate_reference_id != contig_index:
            filtered.append(clipped_read)
            continue
        eligible.append(clipped_read)
    if pair_hmm_batch.enabled():
        batches = pair_hmm_batch.score_batch(map(_likelihood_input, eligible), haplotypes)
    else:
        batches = (read_likelihoods(_likelihood_input(item), haplotypes, fused=True) for item in eligible)
    for clipped_read, scores in zip(eligible, batches, strict=True):
        peak = max(scores)
        if peak >= -4 * min(2, ceil(.02 * len(clipped_read.bases))):
            retained.append(clipped_read)
            likelihoods.append(scores)
    if not retained:
        return
    retained = realign_assembly_reads(retained, likelihoods, candidates, reference_bases, left + first,
                                      tie_threshold=.2, preserve_deletion_offsets=True, keep_insertion_only=True,
                                      select_haplotype=best_haplotype_in_order)
    log_scores = np.asarray(likelihoods)
    # The default floor limits the gap to the best haplotype, including the reference.
    log_scores = np.maximum(log_scores, log_scores.max(axis=1, keepdims=True) - 4.5)
    deletion_end = -1
    loci = event_loci(sequence[first:last], candidates, left + first, max_mnp_distance=0, order_by_haplotype=True)
    for locus in loci:
        if not left + call_start <= locus.position < left + call_stop:
            continue
        locus_end = locus.position + len(locus.alleles[0])
        overlapping = [i for i, read in enumerate(retained)
                       if read.start < locus_end + 2 and read.stop > locus.position - 2]
        local_scores = log_scores[overlapping]
        allele_scores = np.asarray([local_scores[:, group].max(axis=1) for group in locus.haplotypes])
        annotation_only = tuple(read.features for read in filtered
                                if read.start < locus_end + 2 and read.stop > locus.position - 2)
        call = genotype_locus(locus.position, locus.alleles, allele_scores,
                              covered_by_deletion=locus.position < deletion_end,
                              read_features=tuple(retained[i].features for i in overlapping),
                              annotation_only=annotation_only)
        if call is not None:
            if any(allele != "*" and len(allele) < len(call.alleles[0]) for allele in call.alleles[1:]):
                deletion_end = max(deletion_end, call.position + len(call.alleles[0]))
            yield call


def _calls_for_target(source, reference, sample, interval):
    contig, first, last = interval
    start = first - 1
    length = source.get_reference_length(contig)
    calls = {}
    for lo, hi in scan_germline_activity(source, reference, contig, start, last):
        for call in _window_calls(source, reference, contig, start + lo, start + hi, sample, length):
            calls.setdefault((call.position, call.alleles), call)
    return contig, tuple(value for _, value in sorted(calls.items()))


_germline_worker_inputs = None


def _open_germline_inputs(bam, fasta, sample):
    global _germline_worker_inputs
    with ExitStack() as files:
        source = files.enter_context(pysam.AlignmentFile(bam, "rb", require_index=True))
        reference = files.enter_context(pysam.FastaFile(fasta))
        _germline_worker_inputs = source, reference, sample
        Finalize(None, files.pop_all().close, exitpriority=10)


def _run_germline_target(interval):
    return _calls_for_target(*_germline_worker_inputs, interval)


def _calls_for_sampled_region(source, reference, sample, job):
    contig, start, stop, length, selected = job
    sampled = SampledSource(source, selected=selected)
    return contig, tuple(_window_calls(sampled, reference, contig, start, stop, sample, length))


def _run_sampled_region(job):
    return _calls_for_sampled_region(*_germline_worker_inputs, job)


def _calls_in_dense_contig(source, reference, sample, contig, intervals, length, starts, random, pool):
    sampled = SampledSource(source, starts, random)
    jobs = []

    def flush():
        if pool is None:
            yield from (_calls_for_sampled_region(source, reference, sample, job) for job in jobs)
        else:
            yield from pool.map(_run_sampled_region, jobs, chunksize=4)
        jobs.clear()

    def queue(region):
        start, stop, active = region
        if active:
            selected = sampled.window_selection(max(0, start - ASSEMBLY_PADDING), min(length, stop + ASSEMBLY_PADDING))
            jobs.append((contig, start, stop, length, selected))

    previous = None
    for region in assembly_regions(sampled, reference, contig, intervals, length):
        if region is None:
            # The next region is still being loaded. Only older regions can advance QD.
            yield from flush()
            continue
        if previous is not None:
            queue(previous)
        previous = region
        if len(jobs) >= 64:
            yield from flush()
    if previous is not None:
        queue(previous)
    yield from flush()


def _germline_results(source, reference, sample, targets, lengths, random, pool):
    for contig, group in groupby(targets, key=lambda interval: interval[0]):
        intervals = list(group)
        length = lengths[contig]
        starts = dense_read_starts(source, contig, intervals, length)
        if starts:
            yield from _calls_in_dense_contig(source, reference, sample, contig, intervals, length, starts, random, pool)
        elif pool is not None:
            yield from pool.map(_run_germline_target, intervals, chunksize=16)
        else:
            yield from (_calls_for_target(source, reference, sample, interval) for interval in intervals)


def _header(lengths, sample):
    header = pysam.VariantHeader()
    header.add_meta("source", "nextneopi-germline")
    for contig, length in lengths.items():
        header.contigs.add(contig, length=length)
    header.add_sample(sample)
    for key, number, kind, description in (
        ("AC", "A", "Integer", "Alternate allele count in the called genotype"),
        ("AN", 1, "Integer", "Total number of called alleles"),
        ("AF", "A", "Float", "Alternate allele frequency in the called genotype"),
        ("DP", 1, "Integer", "Read depth including non-informative reads"),
        ("MLEAC", "A", "Integer", "Maximum likelihood alternate allele count"),
        ("MLEAF", "A", "Float", "Maximum likelihood alternate allele frequency"),
        ("DB", 0, "Flag", "dbSNP membership"),
        ("ExcessHet", 1, "Float", "Phred-scaled exact test for excess heterozygosity"),
        ("FS", 1, "Float", "Phred-scaled Fisher's exact test for strand bias"),
        ("SOR", 1, "Float", "Symmetric strand odds ratio"),
        ("MQ", 1, "Float", "Root mean square mapping quality"),
        ("QD", 1, "Float", "Variant confidence normalized by allelic depth"),
        ("MQRankSum", 1, "Float", "Mapping-quality rank-sum Z score"),
        ("BaseQRankSum", 1, "Float", "Base-quality rank-sum Z score"),
        ("ReadPosRankSum", 1, "Float", "Read position rank-sum Z score"),
    ):
        header.info.add(key, number, kind, description)
    for key, number, kind, description in (
        ("GT", 1, "String", "Genotype"),
        ("AD", "R", "Integer", "Informative read depth by allele"),
        ("DP", 1, "Integer", "Informative read depth"),
        ("GQ", 1, "Integer", "Genotype quality"),
        ("PL", "G", "Integer", "Phred-scaled genotype likelihoods"),
    ):
        header.formats.add(key, number, kind, description)
    return header


def _annotate_dbsnp(record, database):
    alternate_keys = {trim_alleles(record.start, (record.ref, alt)) for alt in record.alts if alt != "*"}
    ids = []
    for known in database.fetch(record.contig, record.start, record.start + 1):
        if known.start != record.start or any(name != "PASS" for name in known.filter):
            continue
        known_keys = {trim_alleles(known.start, (known.ref, alt)) for alt in known.alts or () if alt != "*"}
        if alternate_keys & known_keys:
            ids.append(known.id or ".")
    if ids:
        record.id = ";".join(ids)
        record.info["DB"] = True


def quality_by_depth(quality: float, depth: int, random: JavaRandom) -> float:
    value = quality / depth
    return value if value < 35 else 30 + 3 * random.gaussian()


def _record_text(record, quality):
    tokens = []
    for key, value in sorted(record.info.items()):
        if key == "DB":
            tokens.append(key)
            continue
        if key in ("AF", "MLEAF"):
            text = ",".join(f"{frequency:.{2 if frequency >= 1 else 3}f}" for frequency in value)
        elif key in _INFO_PRECISION:
            text = f"{value:.{_INFO_PRECISION[key]}f}"
        elif isinstance(value, tuple):
            text = ",".join(map(str, value))
        else:
            text = str(value)
        tokens.append(f"{key}={text}")
    fields = str(record).split("\t", 8)
    fields[5] = f"{quality:.2f}".removesuffix(".00")
    fields[7] = ";".join(tokens)
    return "\t".join(fields)


def call_germline_shard(bam: Path, fasta: Path, intervals: Path, output: Path, *,
                        dbsnp: Path | None = None, workers: int = 1) -> None:
    """Write indexed, unscored variants for one diploid single-sample shard."""
    if workers < 1:
        raise ValueError("Germline calling requires at least one worker")
    if not output.name.endswith((".vcf", ".vcf.gz")):
        raise ValueError("Germline VCF output must end in .vcf or .vcf.gz")
    output.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as files:
        source = files.enter_context(pysam.AlignmentFile(bam, "rb", require_index=True))
        reference = files.enter_context(pysam.FastaFile(fasta))
        db = files.enter_context(pysam.VariantFile(dbsnp)) if dbsnp else None
        names = {group.get("SM") for group in source.header.to_dict().get("RG", ())}
        if len(names) != 1 or None in names:
            raise ValueError("Germline calling requires exactly one BAM sample")
        sample = names.pop()
        lengths = dict(zip(source.references, source.lengths, strict=True))
        random = JavaRandom()
        header = _header(lengths, sample)
        targets = load_targets(intervals, lengths, join_adjacent=True)
        pool = None
        if workers > 1:
            pool = files.enter_context(ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                                                            initializer=_open_germline_inputs,
                                                            initargs=(bam, fasta, sample)))
        results = _germline_results(source, reference, sample, targets, lengths, random, pool)
        with publish_vcf(output) as plain, plain.open("w") as writer:
            writer.write(str(header))
            for contig, calls in results:
                for call in calls:
                    record = header.new_record(contig=contig, start=call.position, alleles=call.alleles)
                    if db is not None and contig in db.header.contigs:
                        _annotate_dbsnp(record, db)
                    genotype = call.genotype
                    counts = tuple(genotype.count(i) for i in range(1, len(call.alleles)))
                    # Given one diploid sample's allele counts, the only possible heterozygote count has probability one.
                    record.info.update(AC=counts, AN=2, AF=tuple(count / 2 for count in counts), DP=call.depth,
                                       MLEAC=call.maximum_likelihood_counts,
                                       MLEAF=tuple(count / 2 for count in call.maximum_likelihood_counts), ExcessHet=0.)
                    if any(genotype) and (depth := sum(call.allelic_depth) or call.depth):
                        record.info["QD"] = round(quality_by_depth(call.quality, depth, random), 2)
                    record.info.update(call.annotations)
                    gq = min(99, sorted(call.phred)[1])
                    record.samples[sample].update(GT=genotype, AD=call.allelic_depth, DP=sum(call.allelic_depth),
                                                  GQ=gq, PL=call.phred)
                    writer.write(_record_text(record, call.quality))
