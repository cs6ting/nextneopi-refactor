"""Score and publish Manta candidate, diploid and somatic result files."""

from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from .manta_depth import chromosome_depths
from .manta_graph_scan import discover_calling_inputs
from .manta_output import publish_manta_vcfs
from .manta_refinement import RefinedIndel, RefinedJunction
from .manta_scoring import score_assembled_indel, score_assembled_junction, score_imprecise_junction
from .manta_vcf import (
    _BREAKEND_HEADER,
    _INDEL_JUNCTION_HEADER,
    _SMALL_INDEL_HEADER,
    _render_candidate_edges,
    _write_candidates,
    candidate_variants_for_edge,
    select_small_indels,
)

_CANDIDATE_HEADER = (*_SMALL_INDEL_HEADER, *_BREAKEND_HEADER, *_INDEL_JUNCTION_HEADER)
_DEPTH_HEADER = (
    '##INFO=<ID=BND_DEPTH,Number=1,Type=Integer,Description="Normal read depth at this breakend">',
    '##INFO=<ID=MATE_BND_DEPTH,Number=1,Type=Integer,Description="Normal read depth at the mate breakend">',
)
_SUPPORT_HEADER = (
    '##FORMAT=<ID=PR,Number=.,Type=Integer,Description="Spanning paired reads supporting reference and alternate alleles">',
    '##FORMAT=<ID=SR,Number=.,Type=Integer,Description="Split reads supporting reference and alternate alleles">',
)
_DIPLOID_HEADER = (
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filters">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized phred likelihoods for each genotype">',
)
_SOMATIC_HEADER = (
    '##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic variant">',
    '##INFO=<ID=SOMATICSCORE,Number=1,Type=Integer,Description="Somatic variant quality">',
)
_FILTERS = {
    "MaxDepth": "Normal depth near either breakend exceeds three times its chromosome depth",
    "MaxMQ0Frac": "The fraction of MAPQ-zero reads near a breakpoint exceeds 0.4",
    "MinQUAL": "Variant quality below 20",
    "NoPairSupport": "A large variant has no supporting alternate pairs",
    "SampleFT": "Every sample fails its individual filters",
    "MinGQ": "Genotype quality below 15",
    "HomRef": "Homozygous reference genotype",
    "MinSomaticScore": "Somatic score below 30",
}
_DISCOVERY_FIELDS = frozenset(("UPSTREAM_PAIR_COUNT", "DOWNSTREAM_PAIR_COUNT", "PAIR_COUNT", "BND_PAIR_COUNT"))
_SCORED_HEADER = tuple(line for line in _CANDIDATE_HEADER
                       if line.partition("ID=")[2].partition(",")[0] not in _DISCOVERY_FIELDS)


def _call_size(candidate, assembly):
    if isinstance(assembly, RefinedIndel):
        return max(assembly.right_breakpoint - assembly.left_breakpoint - 1, len(assembly.inserted))
    if isinstance(assembly, RefinedJunction):
        arms = assembly.first, assembly.second
        inserted = len(assembly.inserted)
    else:
        arms = candidate.first, candidate.second
        inserted = 0
    first, second = arms
    if first.contig != second.contig:
        return None
    first_center = (first.start + first.stop - 1) // 2
    second_center = (second.start + second.stop - 1) // 2
    return max(abs(first_center - second_center) - 1, inserted)


def _filters(labels):
    return ";".join(sorted(labels)) or "PASS"


def _numbers(values, sep=","):
    return sep.join(map(str, values))


def _scored_row(record, kind, scores, precise, mode):
    info = [tag for tag in record.info.split(";") if tag.partition("=")[0] not in _DISCOVERY_FIELDS]
    if mode == "diploid":
        call = scores.diploid
        if call.quality < 10:
            return None
        sample = call.samples[0]
        quality = str(call.quality)
        fmt = "GT:FT:GQ:PL:PR"
        cells = [[_numbers(sample.genotype, "/"), _filters(sample.filters), str(sample.quality),
                  _numbers(sample.likelihoods), _numbers(scores.pair_counts[0])]]
    else:
        call = scores.somatic
        if call.score < 10:
            return None
        quality = "."
        fmt = "PR"
        cells = [[_numbers(counts)] for counts in scores.pair_counts]
        info.extend(("SOMATIC", f"SOMATICSCORE={call.score}"))
    if precise:
        fmt += ":SR"
        for sample, values in zip(cells, scores.split_counts):
            sample.append(_numbers(values))
    if kind == "BND":
        mate_index = int(record.identifier[-1])
        local, mate = scores.breakend_depths[mate_index], scores.breakend_depths[1 - mate_index]
        info.extend((f"BND_DEPTH={local}", f"MATE_BND_DEPTH={mate}"))
    return "\t".join((record.contig, str(record.position), record.identifier, record.reference, record.alternate,
                      quality, _filters(call.filters), ";".join(info), fmt, *(":".join(sample) for sample in cells)))


def score_candidates_for_edge(sources, reference, edge, ranges, noise, *, distributions, extreme_fragment_size,
                              chromosome_depth=None):
    """Retain candidate evidence through assembly and then score each eligible junction."""
    modeling = {}
    records = candidate_variants_for_edge(sources, reference, edge, ranges, noise, models=modeling,
                                          chromosome_depth=chromosome_depth)
    bnd_scores = {}
    for record in records:
        candidate, assembly = modeling[record.identifier]
        size = _call_size(candidate, assembly)
        if (size is not None and size < 50) or (assembly is None and all(model is None for model in distributions)):
            yield record, None, None
            continue
        kind = next(tag[7:] for tag in record.info.split(";") if tag.startswith("SVTYPE="))
        if kind == "BND" and (scores := bnd_scores.get(record.identifier[:-1])) is not None:
            pass
        elif isinstance(assembly, RefinedIndel):
            scores = score_assembled_indel(sources, record.contig, assembly, distributions, extreme_fragment_size,
                                           chromosome_depth=chromosome_depth)
        elif isinstance(assembly, RefinedJunction):
            scores = score_assembled_junction(sources, reference, candidate, assembly, kind, distributions,
                                               extreme_fragment_size, chromosome_depth=chromosome_depth)
        else:
            scores = score_imprecise_junction(sources, candidate, kind, distributions, extreme_fragment_size,
                                               chromosome_depth=chromosome_depth)
        if kind == "BND":
            bnd_scores[record.identifier[:-1]] = scores
        yield (record, _scored_row(record, kind, scores, assembly is not None, "diploid"),
               _scored_row(record, kind, scores, assembly is not None, "somatic"))


def _write_raw_scores(path, rows, lengths, names, mode, *, filter_depth=False, metadata=()):
    if mode == "diploid":
        header = (*_DIPLOID_HEADER,
                  '##INFO=<ID=JUNCTION_QUAL,Number=1,Type=Integer,Description="Single junction quality">')
        filters = ("MaxMQ0Frac", "NoPairSupport", "MinQUAL", "SampleFT", "MinGQ", "HomRef")
    else:
        header = (*_SOMATIC_HEADER,
                  '##INFO=<ID=JUNCTION_SOMATICSCORE,Number=1,Type=Integer,Description="Single junction somatic score">')
        filters = ("MinSomaticScore", "MaxMQ0Frac")
    if filter_depth:
        filters = (*filters, "MaxDepth")
    with path.open("w") as stream:
        stream.write("##fileformat=VCFv4.1\n##source=nextneopi.manta\n")
        for contig, length in lengths.items():
            stream.write(f"##contig=<ID={contig},length={length}>\n")
        for line in (*_SCORED_HEADER, *_DEPTH_HEADER, *_SUPPORT_HEADER, *header, *metadata):
            stream.write(line + "\n")
        for name in filters:
            stream.write(f'##FILTER=<ID={name},Description="{_FILTERS[name]}">\n')
        stream.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        stream.writelines(row + "\n" for row in rows if row is not None)


def publish_paired_wes_calls(records, lengths, directory, *, names, filter_depth=False, paired_samples=(True, True)):
    candidates, diploid, somatic = zip(*records, strict=True) if (records := list(records)) else ((), (), ())
    directory.mkdir(parents=True, exist_ok=True)
    variants = directory / "candidateSV.vcf.gz"
    unpaired = [sample for sample, paired in zip(names, paired_samples, strict=True) if not paired]
    metadata = (f"##nextneopi_manta_split_only_samples={','.join(unpaired)}",) if unpaired else ()
    counts = {
        "candidateSV": _write_candidates(candidates, lengths, variants, (*_CANDIDATE_HEADER, *metadata)),
        "candidateSmallIndels": select_small_indels(variants, directory / "candidateSmallIndels.vcf.gz"),
    }
    with TemporaryDirectory(dir=directory) as work:
        for mode, rows, samples in (("diploid", diploid, names[:1]), ("somatic", somatic, names)):
            stem = mode + "SV"
            raw = Path(work) / (stem + ".vcf")
            _write_raw_scores(raw, rows, lengths, samples, mode, filter_depth=filter_depth, metadata=metadata)
            counts[stem] = publish_manta_vcfs((raw,), directory / (stem + ".vcf.gz"), mode)
    return counts


def _sample_name(bam):
    with pysam.AlignmentFile(str(bam)) as source:
        names = {group["SM"] for group in source.header.to_dict().get("RG", ()) if "SM" in group}
    if len(names) != 1:
        raise ValueError(f"Expected one sample name in {bam}, found {len(names)}")
    return names.pop()


def call_paired_wes(fasta: Path, normal: Path, tumor: Path, bed: Path, output: Path, *, workers: int = 1):
    """Compatibility entry point for the paired-exome configuration."""
    return call_manta(fasta, normal, tumor, bed, output, exome=True, workers=workers)


def call_manta(fasta: Path, normal: Path, tumor: Path, bed: Path | None, output: Path, *, exome: bool,
               paired_samples=(True, True), workers: int = 1):
    """Discover and score DNA SVs with assembly and the observed fragment evidence."""
    if workers < 1:
        raise ValueError("Manta calling requires at least one worker")
    if exome and bed is None:
        raise ValueError("Manta exome calling requires the indexed target BED")
    names = _sample_name(normal), _sample_name(tumor)
    depth = None if exome else chromosome_depths(fasta, normal, targets=bed, workers=workers)
    graph, ranges, counts, distributions = discover_calling_inputs(fasta, normal, tumor, bed, workers=workers,
                                                                    chromosome_depth=depth, paired_samples=paired_samples)
    fragment_limit = max((model.quantile(.95) for model in distributions if model is not None), default=None)
    score = partial(score_candidates_for_edge, distributions=distributions, extreme_fragment_size=fragment_limit,
                    chromosome_depth=depth)
    return _render_candidate_edges(fasta, normal, tumor, graph, ranges, counts, output, workers, score,
                                   partial(publish_paired_wes_calls, names=names, filter_depth=depth is not None,
                                           paired_samples=paired_samples))
