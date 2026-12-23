"""Likelihood-based physical phasing for diploid biallelic SNPs."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
from math import log10
from pathlib import Path
from tempfile import TemporaryDirectory

from .genome_intervals import load_targets
from .rna_workflow import pack_vcf


MATCH_OPS = (0, 7, 8)
EXCLUDE_READS = 0x4 | 0x100 | 0x200 | 0x400


@dataclass(frozen=True)
class Site:
    position: int
    bases: tuple[str, str]


@dataclass(frozen=True)
class Phase:
    first: str
    second: str
    quality: float | None = None
    inconsistent: bool = False


def _bam_evidence(bam, chrom, positions, sites, sample, *, baseq=17, mapq=20):
    groups = {row["ID"]: row.get("SM") for row in bam.header.to_dict().get("RG", ())}
    by_site = {site.position: {} for site in sites}
    covered = set()
    if not positions:
        return covered, by_site
    for read in bam.fetch(chrom, positions[0], positions[-1] + 1):
        if read.flag & EXCLUDE_READS or not read.mapping_quality or read.reference_end is None:
            continue
        start = read.reference_start
        first, last = bisect_left(positions, start), bisect_left(positions, read.reference_end)
        if first == last:
            continue
        sample_matches = not groups or (read.has_tag("RG") and groups.get(read.get_tag("RG")) == sample)
        sequence = read.query_sequence
        qualities = read.query_qualities
        phase_eligible = (sample_matches and read.mapping_quality >= max(baseq, mapq)
                          and qualities is not None and bool(sequence))
        offset = 0
        for op, span in read.cigartuples or ():
            if op in MATCH_OPS:
                stop = start + span
                begin = bisect_left(positions, start, first, last)
                end = bisect_left(positions, stop, begin, last)
                # GATK emits variants at loci with aligned bases before applying phasing quality thresholds.
                covered.update(positions[begin:end])
                if phase_eligible:
                    for i in range(begin, end):
                        position = positions[i]
                        qpos = offset + position - start
                        if qpos >= len(sequence):
                            break
                        evidence = by_site.get(position)
                        if evidence is None:
                            continue
                        base, quality = sequence[qpos].upper(), qualities[qpos]
                        if quality < baseq or base not in "ACGT":
                            continue
                        previous = evidence.get(read.query_name)
                        mapping_quality = read.mapping_quality if previous is None else previous[2]
                        evidence[read.query_name] = (base, quality, mapping_quality)
                start, offset = stop, offset + span
            elif op in (2, 3):
                start += span
            elif op in (1, 4):
                offset += span
    return covered, by_site


def _add_logs(a, b):
    maximum = max(a, b)
    return maximum + log10(1 + 10 ** (min(a, b) - maximum)) if maximum != float("-inf") else maximum


def _fragment_links(evidence):
    fragments = defaultdict(dict)
    for index, observations in enumerate(evidence):
        for name, observation in observations.items():
            fragments[name][index] = observation
    links = [defaultdict(set) for _ in evidence]
    for name, observations in fragments.items():
        for left, right in combinations(observations, 2):
            links[left][right].add(name)
            links[right][left].add(name)
    return fragments, links


def _phase_graph(links, allowed, fragments=None):
    return {site: {other for other, names in links[site].items()
                   if other in allowed and (fragments is None or not names.isdisjoint(fragments))}
            for site in allowed}


def _reachable(graph, origin, blocked=None):
    if origin == blocked:
        return {origin}
    visited, pending = {origin}, [origin]
    while pending:
        for other in graph[pending.pop()]:
            if other != blocked and other not in visited:
                visited.add(other)
                pending.append(other)
    return visited


def _informative_fragments(graph, links, left, right, allowed=None):
    component = _reachable(graph, right)
    if left not in component:
        return set()
    if len(component) == 2:
        names = links[left][right]
        return names.copy() if allowed is None else names & allowed

    from_left = {blocked: _reachable(graph, left, blocked) for blocked in component}
    from_right = {blocked: _reachable(graph, right, blocked) for blocked in component}
    selected = set()
    for first in component:
        for second in graph[first]:
            if (first < second
                    and ((first in from_left[second] and second in from_right[first])
                         or (second in from_left[first] and first in from_right[second]))):
                selected.update(links[first][second])
    return selected if allowed is None else selected & allowed


@lru_cache(maxsize=16384)
def _read_name_hash(name):
    value = 0
    for character in name:
        value = (31 * value + ord(character)) & 0xffffffff
    return value ^ (value >> 16)


def _support(indices, sites, fragments, selected, evidence):
    slots = {index: slot for slot, index in enumerate(indices)}
    encounter_order = dict.fromkeys(name for index in indices for name in evidence[index] if name in selected)
    capacity = 16
    while len(encounter_order) > capacity * 3 // 4:
        capacity *= 2
    # The inconsistency test depends on the order of the original hash table's buckets.
    order = sorted(encounter_order, key=lambda name: _read_name_hash(name) & (capacity - 1))
    support = []
    for name in order:
        observations = [(index, *observation) for index, observation in fragments[name].items() if index in slots]
        mapping_quality = observations[0][3]
        log_mapping = log10(1 - 10 ** (-mapping_quality / 10))
        mapping_error = 1 - 10 ** log_mapping
        emissions_by_site = []
        for index, base, quality, _ in observations:
            bases = sites[index].bases
            error = max(10 ** (-quality / 10), mapping_error)
            emissions = tuple(log10(1 - error if base == expected else error / 3) for expected in bases)
            emissions_by_site.append((slots[index], *emissions))
        support.append((log_mapping, emissions_by_site))
    return support


def _estimate_pair(indices, sites, fragments, selected, evidence, left, right, threshold):
    support = _support(indices, sites, fragments, selected, evidence)
    first_column, second_column = indices.index(left), indices.index(right)
    first_base, second_base = sites[right].bases
    orientations = [(*bits[:first_column], 0, *bits[first_column:])
                    for bits in product((0, 1), repeat=len(indices) - 1)]
    swaps = [values[first_column] != values[second_column] for values in orientations]
    likelihoods = [0.0] * len(orientations)
    prior_quality = None
    prior_swap = False
    tested = inconsistent = changes = 0
    total_change = 0.0
    for log_mapping, row in support:
        marginal = [float("-inf"), float("-inf")]
        for i, (orientation, swap) in enumerate(zip(orientations, swaps, strict=True)):
            first = second = log_mapping
            for pos, ref, alt in row:
                if orientation[pos]:
                    first += alt
                    second += ref
                else:
                    first += ref
                    second += alt
            likelihoods[i] += _add_logs(first, second)
            marginal[swap] = _add_logs(marginal[swap], likelihoods[i])
        cis, trans = marginal
        difference = trans - cis
        swap = second_base < first_base if abs(difference) <= 1e-6 else difference > 0
        quality = 10 * (_add_logs(cis, trans) - marginal[not swap])
        if prior_quality is not None:
            change = prior_quality - quality
            if prior_quality >= threshold:
                tested += 1
                inconsistent += swap != prior_swap or (changes > 0 and change > 0.1 * total_change / changes)
            total_change += abs(change)
            changes += 1
        prior_quality, prior_swap = quality, swap
    return prior_swap, prior_quality, tested > 0 and inconsistent * 10 > tested


def _trim_phase_window(active, positions, left, right, maximum):
    ordered = sorted(active)
    ranks = {index: slot for slot, index in enumerate(ordered)}
    near = sorted(active - {left, right},
                  key=lambda i: (abs(positions[i] - positions[left]) + abs(positions[i] - positions[right]),
                                 abs(ranks[i] - ranks[left]) + abs(ranks[i] - ranks[right]), i))
    return set(near[:maximum - 2]) | {left, right}


def estimate_phases(sites, evidence, *, window=20000, max_phase_sites=10, threshold=20.0):
    """Phase each site against the nearest supported upstream genotype."""
    positions = [site.position for site in sites]
    fragments, links = _fragment_links(evidence)
    phased = []
    for current, site in enumerate(sites):
        first = bisect_left(positions, site.position - window)
        last = bisect_right(positions, site.position + window)
        allowed = range(first, last)
        phase = None
        inconsistent = False
        if any(other in allowed and other != current for other in links[current]):
            graph = _phase_graph(links, allowed)
            candidates = sorted((other for other in _reachable(graph, current) if other < current), reverse=True)
            for previous in candidates:
                selected = _informative_fragments(graph, links, previous, current)
                active = {index for name in selected for index in fragments[name] if index in allowed}
                if len(active) > max_phase_sites:
                    active = _trim_phase_window(active, positions, previous, current, max_phase_sites)
                    trimmed = _phase_graph(links, active, selected)
                    selected = _informative_fragments(trimmed, links, previous, current, selected)
                    active = {index for name in selected for index in fragments[name] if index in active}
                if not selected:
                    continue
                swap, quality, conflicting = _estimate_pair(
                    sorted(active), sites, fragments, selected, evidence, previous, current, threshold,
                )
                inconsistent |= conflicting
                if quality >= threshold:
                    anchor = phased[previous]
                    top, bottom = (anchor.second, anchor.first) if swap else (anchor.first, anchor.second)
                    phase = Phase(top, bottom, quality, inconsistent)
                    break
        phased.append(phase or Phase(f"{site.position + 1}-1", f"{site.position + 1}-2", inconsistent=inconsistent))
    return phased


def _heterozygous_site(record, sample):
    if tuple(record.filter) not in ((), ("PASS",)):
        return None
    if not record.alts or len(record.alts) != 1 or not all(len(allele) == 1 and allele in "ACGT" for allele in record.alleles):
        return None
    gt = record.samples[sample]
    order = gt.get("GT") or ()
    if sorted(allele for allele in order if allele is not None) != [0, 1] or len(order) != 2:
        return None
    if gt.get("FT") not in (None, ".", "PASS"):
        return None
    return Site(record.start, tuple(record.alleles[i] for i in order))


def _phase_record_line(record, phase, sample, *, original=None):
    # Retain the input tokens. htslib re-serializes QUAL, INFO and sample floats
    # with limited precision, even for fields unaffected by phasing.
    fields = (str(record) if original is None else original).rstrip("\r\n").split("\t")
    info = [] if fields[7] == "." else fields[7].split(";")
    names = fields[8].split(":") if fields[8] != "." else []
    genotype = dict(zip(names, fields[9].split(":")))
    if phase is not None:
        genotype["HP"] = f"{phase.first},{phase.second}"
        if phase.inconsistent and "PhasingInconsistent" not in info:
            info.append("PhasingInconsistent")
        if phase.quality is not None:
            genotype["PQ"] = f"{phase.quality:.2f}"
    fields[7] = ";".join(sorted(info, key=lambda item: item.partition("=")[0])) or "."
    order = sorted(set(names) | genotype.keys(), key=lambda key: (key != "GT", key))
    fields[8] = ":".join(order) or "."
    fields[9] = ":".join(genotype.get(key, ".") for key in order) or "."
    return "\t".join(fields) + "\n"


def write_read_phasing(vcf: Path, bam: Path, selection: Path, output: Path) -> None:
    from pysam import AlignmentFile, TabixFile, VariantFile

    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="phase-", dir=output.parent) as work:
        plain = Path(work) / "phased.vcf"
        with (AlignmentFile(str(bam), "rb", require_index=True) as reads, VariantFile(str(vcf)) as source,
              TabixFile(str(vcf)) as text):
            sample, = source.header.samples
            header = source.header.copy()
            if "HP" not in header.formats:
                header.formats.add("HP", ".", "String", "Haplotype identifiers for the genotype alleles")
            if "PQ" not in header.formats:
                header.formats.add("PQ", 1, "Float", "Phred-scaled physical phasing quality")
            if "PhasingInconsistent" not in header.info:
                header.info.add("PhasingInconsistent", 0, "Flag", "Reads disagree with the inferred haplotypes")
            lengths = dict(zip(reads.references, reads.lengths, strict=True))
            regions = defaultdict(list)
            for chrom, first, last in load_targets(selection, lengths):
                regions[chrom].append((first - 1, last))
            with plain.open("w", encoding="utf-8") as target:
                target.write(str(header))
                for chrom, spans in regions.items():
                    if chrom not in source.header.contigs:
                        continue
                    starts, stops = zip(*spans, strict=True)
                    records, sites, rows, originals = [], [], [], []
                    region = chrom, starts[0], stops[-1]
                    for record, line in zip(source.fetch(*region), text.fetch(*region), strict=True):
                        tokens = line.split("\t", 5)
                        if (tokens[0], int(tokens[1]), tokens[3], tokens[4]) != (
                                record.chrom, record.pos, record.ref, ",".join(record.alts or (".",))):
                            raise ValueError("Phasing text and genotype streams differ")
                        i = bisect_right(stops, record.start)
                        if i == len(starts) or record.stop <= starts[i]:
                            continue
                        if site := _heterozygous_site(record, sample):
                            sites.append(site)
                            rows.append(len(records))
                        records.append(record)
                        originals.append(line)
                    positions = sorted({record.start for record in records})
                    covered, evidence = _bam_evidence(reads, chrom, positions, sites, sample)
                    phase_sites = [(row, site) for row, site in zip(rows, sites, strict=True) if site.position in covered]
                    phases = estimate_phases([site for _, site in phase_sites],
                                             [evidence[site.position] for _, site in phase_sites])
                    results = {row: phase for (row, _), phase in zip(phase_sites, phases, strict=True)}
                    for index, record in enumerate(records):
                        if record.start not in covered:
                            continue
                        target.write(_phase_record_line(record, results.get(index), sample, original=originals[index]))
        pack_vcf(plain, output)
