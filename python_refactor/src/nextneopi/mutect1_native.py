"""Quality-aware matched-normal SNV calling for the MuTect1 workflow branch."""

from collections import defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from functools import lru_cache
from itertools import groupby
from math import fsum, log10
from pathlib import Path
from statistics import median

from pysam import AlignmentFile, FastaFile, VariantFile, VariantHeader
from scipy.stats import binom

from .bqsr_estimate import adaptor_boundary
from .genome_intervals import load_targets
from .mpileup import TargetIntervals
from .vcf_shards import publish_vcf


_BASES = frozenset("ACGT")
_FILTERS = {
    "alt_allele_in_normal": "The paired normal contains alternate observations above the support thresholds",
    "germline_risk": "Normal log odds do not establish a reference genotype",
    "nearby_gap_events": "Sufficient reads have adjacent insertion or deletion events",
    "poor_mapping_region": "Alternate reads have weak mapping quality",
    "possible_contamination": "Tumor log odds against the contamination rate are too low",
    "strand_artifact": "Alternate allele support is strongly skewed by strand",
    "clustered_read_position": "Alternate observations are clustered at read ends",
    "triallelic_site": "Multiple tumor alternate alleles exceed the emission threshold",
    "fstar_tumor_lod": "Tumor log odds are below the calling threshold",
    "panel_of_normals": "Candidate is present in the panel of normals",
    "insufficient_control_depth": "The normal has too few usable observations",
}


@dataclass(frozen=True, slots=True)
class ReadFilters:
    minimum_base_quality: int = 5
    normal_depth: int = 0
    normal_alt_count: int = 2
    normal_alt_fraction: float = 0.03
    normal_alt_quality: int = 20
    minimum_alt_mapq: int = 20
    zero_mapq_fraction: float = 0.5
    gap_distance: int = 5
    gap_events: int = 3
    overlap_quality_difference: int = 1

    def __post_init__(self):
        if not 1 <= self.minimum_base_quality <= 93 or not 0 <= self.minimum_alt_mapq <= 254:
            raise ValueError("Invalid MuTect1 minimum base or mapping quality")
        if not 0 <= self.normal_alt_fraction <= 1 or not 0 <= self.zero_mapq_fraction <= 1:
            raise ValueError("Invalid MuTect1 normal alternate or zero-MAPQ fraction")
        if min(self.normal_depth, self.normal_alt_quality, self.gap_distance, self.overlap_quality_difference) < 0:
            raise ValueError("Negative MuTect1 read filter threshold")
        if min(self.normal_alt_count, self.gap_events) < 1:
            raise ValueError("MuTect1 alternate and gap thresholds must be positive")


_READ_FILTERS = ReadFilters()


@dataclass(frozen=True, slots=True)
class Observation:
    base: str
    quality: int
    mapq: int
    reverse: bool
    left: int
    right: int


@lru_cache(maxsize=4096)
def _probabilities(observed, quality, ref, alt):
    error = 10 ** (-quality / 10)
    return (1 - error if observed == ref else error / 3, 1 - error if observed == alt else error / 3)


def _likelihood(evidence, ref, alt, fraction):
    probabilities = (_probabilities(obs.base, obs.quality, ref, alt) for obs in evidence)
    return fsum(log10((1 - fraction) * reference + fraction * alternate) for reference, alternate in probabilities)


def _template(read):
    return (read.get_tag("RG") if read.has_tag("RG") else "", read.query_name)


def _gap_near(read, position, distance=5):
    cursor = read.reference_start
    for operation, size in read.cigartuples or ():
        if cursor > position + distance:
            break
        if operation in (1, 2) and cursor + (size if operation == 2 else 0) >= position - distance:
            return True
        if operation in (0, 2, 3, 7, 8):
            cursor += size
    return False


def _observations(pileups, *, locus, filters=_READ_FILTERS, count_gaps=False):
    grouped = {}
    gaps = set()
    conflicts = set()
    for item in pileups:
        read = item.alignment
        if read.mapping_quality == 255:
            continue
        end = read.reference_end
        if end is not None and 0 < abs(read.template_length) <= 100:
            adapter = adaptor_boundary(read, end)
            if adapter is not None and (locus <= adapter if read.is_reverse else locus >= adapter):
                continue
        name = _template(read)
        if name in conflicts:
            continue
        position = item.query_position
        qualities = read.query_qualities
        if count_gaps and read.mapping_quality and (
                item.indel or item.is_del or _gap_near(read, locus, filters.gap_distance)):
            gaps.add(name)
        if (position is None or read.query_sequence is None or qualities is None
                or qualities[position] < filters.minimum_base_quality):
            continue
        base = read.query_sequence[position].upper()
        if base not in _BASES:
            continue
        observation = Observation(base, qualities[position], read.mapping_quality, read.is_reverse,
                                  position - read.query_alignment_start, read.query_alignment_end - position - 1)
        previous = grouped.get(name)
        if (previous is not None and previous.base != observation.base
                and abs(previous.quality - observation.quality) < max(1, filters.overlap_quality_difference)):
            conflicts.add(name)
            grouped.pop(name)
        elif previous is None or (observation.quality, observation.mapq) > (previous.quality, previous.mapq):
            grouped[name] = observation
    return tuple(grouped.values()), len(gaps)


def _columns(bam, chrom, start, stop):
    if chrom in bam.references:
        yield from bam.pileup(chrom, start, stop, truncate=True, stepper="samtools", max_depth=50_000,
                              min_base_quality=0, min_mapping_quality=0, compute_baq=False, ignore_overlaps=False,
                              ignore_orphans=False, flag_filter=0x4 | 0x100 | 0x200 | 0x400 | 0x800)


def _candidates(bam, chrom, start, stop, targets, reference, min_alt, initial_lod, filters):
    bases = reference.fetch(chrom, start, stop).upper()
    index = 0
    for column in _columns(bam, chrom, start, stop):
        position = column.reference_pos
        while index < len(targets.ends) and targets.ends[index] <= position:
            index += 1
        if index == len(targets.ends) or position < targets.starts[index]:
            continue
        ref = bases[position - start]
        if ref not in _BASES:
            continue
        pileups = column.pileups
        possible = defaultdict(int)
        for overlap in pileups:
            offset = overlap.query_position
            read = overlap.alignment
            if offset is not None and 0 < read.mapping_quality < 255 and read.query_sequence:
                observed = read.query_sequence[offset]
                if observed in _BASES and observed != ref:
                    possible[observed] += 1
        if max(possible.values(), default=0) < min_alt:
            continue
        evidence, gaps = _observations(pileups, locus=position, filters=filters, count_gaps=True)
        filtered = tuple(obs for obs in evidence if obs.mapq > 0)
        counts = defaultdict(int)
        for obs in filtered:
            counts[obs.base] += 1
        evaluated = []
        for alt in sorted(_BASES - {ref}):
            if counts[alt] < min_alt:
                continue
            fraction = counts[alt] / (counts[ref] + counts[alt])
            alternative_likelihood = _likelihood(filtered, ref, alt, fraction)
            lod = alternative_likelihood - _likelihood(filtered, ref, alt, 0.0)
            if lod >= initial_lod:
                evaluated.append((lod, alt, fraction, alternative_likelihood))
        if evaluated:
            yield position, ref, evidence, counts, gaps, sorted(evaluated, reverse=True)


def _known(variants, chrom, start, stop, candidates):
    if variants is None or not candidates:
        return {}
    aliases = (chrom, chrom.removeprefix("chr") if chrom.startswith("chr") else f"chr{chrom}")
    contig = next((name for name in aliases if name in variants.header.contigs), None)
    if contig is None:
        return {}
    hits = {}
    for record in variants.fetch(contig, start, stop):
        if record.start in candidates and len(record.ref) == 1:
            for allele in record.alts or ():
                if allele in _BASES:
                    hits[record.start, record.ref, allele] = record.id
    return hits


def _clustered(distances):
    center = median(distances)
    return center <= 10 and median(abs(value - center) for value in distances) <= 3


def _strand_artifact(evidence, ref, alt, fraction):
    for reverse in (False, True):
        strand = [obs for obs in evidence if obs.reverse == reverse and obs.base in (ref, alt)]
        if len(strand) < 3 or any(obs.base == alt for obs in strand):
            continue
        # Call absent support on a strand only when its usable coverage has
        # enough power under the observed tumor alternate fraction.
        if binom.pmf(0, len(strand), fraction) <= 0.1:
            lod = _likelihood(strand, ref, alt, fraction) - _likelihood(strand, ref, alt, 0.0)
            if lod < -1:
                return True
    return False


def _rejections(evidence, normal, ref, alt, tumor_af, tumor_best, copies, known_germline, in_cosmic,
                contamination, triallelic, *, gaps, lod, threshold, in_panel, filters):
    errors = []
    good = tuple(obs for obs in evidence if obs.mapq > 0)
    normal = tuple(obs for obs in normal if obs.mapq > 0)
    normal_alt = [obs for obs in normal if obs.base == alt]
    negative_lod = _likelihood(normal, ref, alt, 0.0) - max(
        _likelihood(normal, ref, alt, 0.5), _likelihood(normal, ref, alt, 1.0))
    normal_threshold = 5.5 if known_germline and not in_cosmic else 2.2
    if len(normal) < filters.normal_depth:
        errors.append("insufficient_control_depth")
    if negative_lod < normal_threshold:
        errors.append("germline_risk")
    n_alt = len(normal_alt)
    if (n_alt >= filters.normal_alt_count and n_alt / len(normal) >= filters.normal_alt_fraction
            or n_alt and sum(obs.quality for obs in normal_alt) >= filters.normal_alt_quality):
        errors.append("alt_allele_in_normal")
    contamination_lod = tumor_best - _likelihood(good, ref, alt, min(contamination, tumor_af))
    if contamination > 0 and contamination_lod < threshold:
        errors.append("possible_contamination")
    alternates = [obs for obs in good if obs.base == alt]
    zero_mapq = sum(obs.mapq == 0 for obs in evidence)
    if max(obs.mapq for obs in alternates) < filters.minimum_alt_mapq or (
            zero_mapq and zero_mapq >= filters.zero_mapq_fraction * len(evidence)):
        errors.append("poor_mapping_region")
    if gaps >= filters.gap_events:
        errors.append("nearby_gap_events")
    if _strand_artifact(good, ref, alt, tumor_af):
        errors.append("strand_artifact")
    if len(alternates) >= 3 and (_clustered([obs.left for obs in alternates])
                                 or _clustered([obs.right for obs in alternates])):
        errors.append("clustered_read_position")
    if triallelic:
        errors.append("triallelic_site")
    if lod < threshold:
        errors.append("fstar_tumor_lod")
    if in_panel and not in_cosmic:
        errors.append("panel_of_normals")
    return errors, negative_lod, (sum(obs.base == ref for obs in normal), len(normal_alt)), (copies[ref], copies[alt])


def _header(reference, case):
    header = VariantHeader()
    header.add_meta("source", "nextneopi-native-matched-snv")
    for name, length in zip(reference.references, reference.lengths, strict=True):
        header.contigs.add(name, length=length)
    for name, description in _FILTERS.items():
        header.filters.add(name, None, None, description)
    header.info.add("DB", 0, "Flag", "dbSNP membership")
    header.info.add("SOMATIC", 0, "Flag", "Matched-normal somatic candidate")
    header.info.add("TLOD", 1, "Float", "Tumor log10 odds")
    header.info.add("NLOD", 1, "Float", "Normal log10 odds in favor of the reference genotype")
    header.formats.add("GT", 1, "String", "Genotype")
    header.formats.add("AD", "R", "Integer", "Allelic depths")
    header.formats.add("DP", 1, "Integer", "Filtered depth")
    header.formats.add("FA", 1, "Float", "Alternate allele fraction")
    header.add_samples((f"{case}_normal", f"{case}_tumor"))
    return header


def call_mutect1_shard(tumor: Path, normal: Path, fasta: Path, intervals: Path, dbsnp: Path, cosmic: Path | None,
                       case: str, output: Path, *, min_alt=2, tumor_lod=6.3, contamination=0.02,
                       initial_lod=4.0, panel: Path | None = None, stats: Path | None = None,
                       filters: ReadFilters = _READ_FILTERS):
    if not 0 <= contamination < 1 or min_alt < 1 or not 0 <= initial_lod <= tumor_lod:
        raise ValueError("Invalid MuTect1 contamination rate, alternate depth, or log-odds thresholds")
    output.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        normal = stack.enter_context(AlignmentFile(str(normal), "rb", require_index=True))
        tumor = stack.enter_context(AlignmentFile(str(tumor), "rb", require_index=True))
        reference = stack.enter_context(FastaFile(str(fasta)))
        known_normal = stack.enter_context(VariantFile(str(dbsnp)))
        known_somatic = stack.enter_context(VariantFile(str(cosmic))) if cosmic else None
        panel_sites = stack.enter_context(VariantFile(str(panel))) if panel else None
        header = _header(reference, case)
        lengths = dict(zip(reference.references, reference.lengths, strict=True))
        locations = load_targets(intervals, lengths, join_adjacent=True)
        plain = stack.enter_context(publish_vcf(output))
        destination = stack.enter_context(VariantFile(str(plain), "w", header=header))
        audit = stack.enter_context(stats.open("w", encoding="utf-8")) if stats is not None else None
        if audit is not None:
            audit.write("contig\tposition\tcontext\tref_allele\talt_allele\tt_lod_fstar\ttumor_f\t"
                        "t_ref_count\tt_alt_count\tinit_n_lod\tn_ref_count\tn_alt_count\tmap_Q0_reads\t"
                        "nearby_gap_reads\tjudgement\tfailure_reasons\n")
        for chrom, rows in groupby(locations, key=lambda interval: interval[0]):
            begins, ends = zip(*((start - 1, stop) for _, start, stop in rows), strict=True)
            targets = TargetIntervals(begins, ends)
            for first, last in targets.fetch_spans():
                for start in range(first, last, 131_072):
                    stop = min(start + 131_072, last)
                    calls = list(_candidates(tumor, chrom, start, stop, targets, reference, min_alt, initial_lod, filters))
                    if not calls:
                        continue
                    sites = {item[0] for item in calls}
                    begin, end = calls[0][0], calls[-1][0] + 1
                    normal_calls = {column.reference_pos: _observations(column.pileups, locus=column.reference_pos,
                                                                        filters=filters)[0] for column in
                                    _columns(normal, chrom, begin, end) if column.reference_pos in sites}
                    common = _known(known_normal, chrom, begin, end, sites)
                    curated = _known(known_somatic, chrom, begin, end, sites)
                    panel_records = _known(panel_sites, chrom, begin, end, sites)
                    for position, ref, evidence, counts, gaps, variants in calls:
                        lod, alt, af, best = variants[0]
                        key = (position, ref, alt)
                        artifacts, nlod, normal_ad, tumor_ad = _rejections(
                            evidence, normal_calls.get(position, ()), ref, alt, af, best, counts, key in common,
                            key in curated, contamination, sum(item[0] >= tumor_lod for item in variants) > 1,
                            gaps=gaps, lod=lod, threshold=tumor_lod, in_panel=key in panel_records, filters=filters)
                        record = destination.new_record(contig=chrom, start=position, alleles=(ref, alt),
                                                        id=common.get(key), qual=10 * lod)
                        for label in artifacts or ("PASS",):
                            record.filter.add(label)
                        if key in common:
                            record.info["DB"] = True
                        record.info["SOMATIC"] = not artifacts
                        record.info["TLOD"], record.info["NLOD"] = lod, nlod
                        for sample, genotype, depths in zip(record.samples.values(), ((0, 0), (0, 1)),
                                                           (normal_ad, tumor_ad), strict=True):
                            sample["GT"], sample["AD"], sample["DP"] = genotype, depths, sum(depths)
                            sample["FA"] = depths[1] / sum(depths) if sum(depths) else 0.0
                        destination.write(record)
                        if audit is not None:
                            context = "N" * max(0, 3 - position) + reference.fetch(
                                chrom, max(0, position - 3), min(lengths[chrom], position + 4)).upper()
                            context = context.ljust(7, "N")
                            q0 = sum(observation.mapq == 0 for observation in evidence)
                            print(chrom, position + 1, context, ref, alt, f"{lod:.6g}", f"{af:.6g}", *tumor_ad,
                                  f"{nlod:.6g}", *normal_ad, q0, gaps, "REJECT" if artifacts else "KEEP",
                                  ",".join(artifacts) or ".", sep="\t", file=audit)
