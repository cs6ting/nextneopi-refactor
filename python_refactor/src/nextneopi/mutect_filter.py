"""Filter a paired-sample Mutect2 VCF with Python probability models."""

import argparse
from collections import defaultdict
from csv import DictReader
from dataclasses import dataclass
from math import floor, log, log10
from pathlib import Path

import numpy as np
import pysam

from .mutect_clustering import SomaticMixture
from .mutect_evidence import staged_text
from .mutect_filter_threshold import combined_errors, error_threshold
from .mutect_hard_filters import quality_decisions
from .mutect_probabilities import (
    StrandModel, contamination_probability, germline_artifact, load_orientation_priors, normal_artifact,
    orientation_probability, population_frequencies, slippage_probability, strand_counts, values,
)
from .task_graph import write_status
from .vcf_shards import publish_vcf


_SEQUENCING = ("weak_evidence",)
_NON_SOMATIC = ("contamination", "germline")
_ALLELE_RULES = ("weak_evidence", "base_qual", "map_qual", "duplicate", "strand_bias", "contamination", "position")
_SITE_RULES = ("normal_artifact", "panel_of_normals", "orientation", "clustered_events",
               "multiallelic", "fragment", "slippage", "haplotype", "germline")
_PHRED_IDS = {"orientation": "ROQ", "slippage": "STRQ", "germline": "GERMQ"}


@dataclass
class Site:
    record: pysam.VariantRecord
    concrete: tuple[int, ...]
    depth: np.ndarray
    lods: np.ndarray
    sizes: np.ndarray
    population: np.ndarray
    normal_depth: tuple[int, ...]
    af: tuple[float, ...]
    phased: tuple[str, str, str] | None
    hard_alleles: dict[str, tuple[float, ...]]
    hard_site: dict[str, float]
    strand: tuple[tuple[int, int], ...]
    orientation: float

    @classmethod
    def read(cls, record, tumor_name, normal_name, reference, priors):
        tumor = record.samples[tumor_name]
        normal = record.samples[normal_name]
        alt = record.alts or ()
        concrete = tuple(i for i, allele in enumerate(alt) if allele != "*" and not allele.startswith("<"))
        width = len(alt)
        lods = np.asarray(values(record, "TLOD", (0.,) * width)) * log(10)
        sizes = np.asarray([len(allele) - len(record.ref) for allele in alt], dtype=int)
        quality = quality_decisions(record)
        hard_alleles = {name: tuple(float(name in reasons) for reasons in quality.alleles)
                        for name in ("base_qual", "map_qual", "position")}
        unique = values(record, "AS_UNIQ_ALT_READ_COUNT")
        if unique:
            hard_alleles["duplicate"] = tuple(float(value is not None and value == 0) for value in unique)
        phase = tuple(tumor.get(key) for key in ("PGT", "PID"))
        strand = strand_counts(record)
        return cls(
            record, concrete, np.asarray(tumor["AD"], dtype=int), lods, sizes, population_frequencies(record),
            normal["AD"], tumor["AF"], (record.contig, *phase) if all(phase) else None,
            hard_alleles, dict.fromkeys(quality.site, 1.), strand,
            orientation_probability(record, tumor, int(lods.argmax()), reference, priors) if width else 0.0,
        )


@dataclass
class Posterior:
    allele: dict[str, tuple[float, ...]]
    site: dict[str, float]
    errors: tuple[float, ...]
    artifact: np.ndarray
    nonsomatic: np.ndarray
    strand_steps: list


def _probabilities(site: Site, mixture: SomaticMixture, strand: StrandModel, fraction, haplotypes):
    strongest = int(site.lods.argmax())
    depth = int(site.depth.sum())
    alt = site.depth[1:]
    priors = mixture.prior(site.sizes)
    somatic_likelihood = mixture.log_likelihood(depth, alt)
    likelihoods = mixture.sequencing_error(depth, alt, site.lods, site.sizes)
    strand_steps, sorted_strand = [], np.zeros(len(alt))
    if len(site.strand) == len(site.depth):
        total = tuple(sum(site.strand[i + 1][strand] for i in site.concrete) + site.strand[0][strand]
                      for strand in (0, 1))
        for i in site.concrete:
            reads = site.strand[i + 1]
            probs = strand.responsibilities(total, reads, abs(site.sizes[i]))
            sorted_strand[i] = sum(probs)
            strand_steps.append((*total, *reads, *probs))
    allele = {
        **site.hard_alleles, "weak_evidence": tuple(likelihoods), "strand_bias": tuple(sorted_strand),
        "contamination": tuple(contamination_probability(depth, alt, site.population, fraction,
                                                         somatic_likelihood, priors)),
    }
    germline = germline_artifact(site.record, strongest, site.depth, site.af, site.population[strongest],
                                 somatic_likelihood[strongest], priors[strongest])
    variant = {
        **site.hard_site,
        "normal_artifact": normal_artifact(site.record, strongest, site.depth, site.normal_depth,
                                           mixture.log_variant_vs_artifact),
        "germline": germline,
        "slippage": slippage_probability(site.record, site.depth, mixture, priors[0]),
        "orientation": site.orientation,
        "haplotype": max((error for pos, error in haplotypes.get(site.phased, ())
                          if abs(pos - site.record.start) <= 100), default=0.),
    }
    types = defaultdict(list)
    for name, row in (*allele.items(), *((name, (value,) * len(alt)) for name, value in variant.items())):
        kind = "non_somatic" if name in _NON_SOMATIC else "sequencing" if name in _SEQUENCING else "artifact"
        types[kind].append(tuple(row[i] for i in site.concrete))
    artifact = np.max(types["artifact"], axis=0)
    nonsomatic = np.max(types["non_somatic"], axis=0)
    return Posterior(allele, variant, combined_errors(types), artifact, nonsomatic, strand_steps)


def _training_data(sites, posteriors):
    depths, alts, lods, sizes, artifacts, nonsomatic = [], [], [], [], [], []
    haplotypes, strand_steps = defaultdict(list), []
    for site, errors in zip(sites, posteriors, strict=True):
        indices = np.asarray(site.concrete, dtype=int)
        alt = site.depth[indices + 1]
        depths.extend([int(alt.sum()) + site.depth[0]] * len(indices))
        alts.extend(alt)
        lods.extend(site.lods[indices])
        sizes.extend(site.sizes[indices])
        artifacts.extend(errors.artifact)
        nonsomatic.extend(errors.nonsomatic)
        strand_steps.extend(errors.strand_steps)
        if site.phased is not None:
            germline = errors.site["germline"]
            flags = [row[i] for name, row in errors.allele.items() if name not in _NON_SOMATIC for i in indices]
            flags.extend(value for name, value in errors.site.items()
                         if name not in (*_NON_SOMATIC, "haplotype") and not (germline > .25 and name == "normal_artifact"))
            haplotypes[site.phased].append((site.record.start, max(flags, default=0.0)))
    return tuple(map(np.asarray, (depths, alts, lods, sizes, artifacts, nonsomatic))), haplotypes, strand_steps


def _output_header(header):
    header = header.copy()
    for name in (*_ALLELE_RULES, *_SITE_RULES, "FAIL"):
        if name not in header.filters:
            header.filters.add(name, None, None, name.replace("_", " "))
    if "AS_FilterStatus" in header.info:
        header.info.remove_header("AS_FilterStatus")
        header = header.copy()
    header.info.add("AS_FilterStatus", 1, "String", "Filter labels for each alternate allele")
    for name in _PHRED_IDS.values():
        if name not in header.info:
            header.info.add(name, 1, "Integer", "Phred-scaled posterior error probability")
    return header


def _apply(site, errors, threshold, header, *, orientation: bool):
    record = site.record.copy()
    record.translate(header)
    record.filter.clear()
    alleles = [tuple(name for name in _ALLELE_RULES
                     if name in errors.allele and errors.allele[name][i] > threshold)
               if i in site.concrete else () for i in range(len(record.alts))]
    record.info["AS_FilterStatus"] = "|".join(",".join(flags) or "SITE" for flags in alleles)
    flags = {name: 1. for name in _ALLELE_RULES if all(name in alleles[i] for i in site.concrete)}
    flags.update({name: error for name, error in errors.site.items() if error > threshold})
    if not flags and all(alleles[i] for i in site.concrete):
        flags["FAIL"] = 1.
    ceiling = min(max(flags.values(), default=1.), .1)
    for name in sorted(name for name, error in flags.items() if error >= ceiling) or ["PASS"]:
        record.filter.add(name)
    for rule, key in _PHRED_IDS.items():
        if (rule == "orientation" and not orientation or rule == "slippage" and "RPA" not in record.info
                or rule == "germline" and "POPAF" not in record.info):
            continue
        probability = errors.site[rule]
        record.info[key] = min(93, max(1, floor(-10 * log10(probability) + .5))) if probability else 93
    return record


def _write_filter_stats(output, sites, posteriors, mixture, cutoff):
    threshold = cutoff - 1e-10
    fp, fn = defaultdict(float), defaultdict(float)
    pass_count = expected_fp = expected_fn = expected_tp = 0
    for site, posterior in zip(sites, posteriors, strict=True):
        for i, error in zip(site.concrete, posterior.errors, strict=True):
            rejected = error > threshold
            if rejected:
                expected_fn += 1 - error
            else:
                pass_count += 1
                expected_fp += error
                expected_tp += 1 - error
            rules = [(name, values[i]) for name, values in posterior.allele.items()]
            rules.extend(posterior.site.items())
            for name, probability in rules:
                if probability > max(1e-10, threshold - 1e-10):
                    fn[name] += 1 - error
                elif not rejected:
                    fp[name] += probability

    def ratio(numerator, denominator):
        return numerator / denominator if denominator else float("nan")

    weights = np.exp(mixture.log_weights)
    total_true = expected_tp + expected_fn
    with staged_text(Path(f"{output}.filteringStats.tsv")) as stream:
        for size, value in zip(range(-10, 11), mixture.log_priors, strict=True):
            label = ("SNV" if size == 0 else
                     f"{'deletion' if size < 0 else 'insertion'} of length {abs(size)}")
            stream.write(f"#<METADATA>Ln prior of {label}={value}\n")
        for i, label in enumerate(("Background", "High-AF")):
            alpha, beta = mixture.shapes[i]
            stream.write(f"#<METADATA>{label} beta-binomial cluster=weight = {weights[i]:.4f}, alpha = {alpha:.2f}, beta = {beta:.2f}\n")
        for i in sorted(range(2, len(weights)), key=lambda i: -weights[i]):
            alpha, beta = mixture.shapes[i]
            stream.write(f"#<METADATA>Binomial cluster=weight = {weights[i]:.4f}, mean = {alpha / (alpha + beta):.3f}\n")
        stream.write(f"#<METADATA>threshold={round(cutoff, 3)}\n")
        stream.write(f"#<METADATA>fdr={round(ratio(expected_fp, pass_count), 3)}\n")
        stream.write(f"#<METADATA>sensitivity={round(ratio(expected_tp, total_true), 3)}\n")
        stream.write("filter\tFP\tFDR\tFN\tFNR\n")
        for name in (*_ALLELE_RULES, *_SITE_RULES):
            if fp[name] > 0 or fn[name] > 0:
                values = (fp[name], ratio(fp[name], pass_count), fn[name], ratio(fn[name], total_true))
                stream.write(name + "\t" + "\t".join(str(round(value, 2)) for value in values) + "\n")


def filter_somatic_calls(
    raw: Path, fasta: Path, stats: Path, output: Path, tumor: str, normal: str,
    *, contamination: Path | None = None, orientation: Path | None = None, report: Path | None = None,
) -> None:
    """Fit case-specific error rates in two passes, calibrate a cutoff and annotate the VCF."""
    with stats.open(encoding="utf-8") as stream:
        rows = DictReader((line for line in stream if not line.startswith("#")), delimiter="\t")
        callable_sites = next((float(row["value"]) for row in rows if row["statistic"] == "callable"), 0.)
    fraction = 0.
    if contamination is not None:
        with contamination.open(encoding="utf-8") as stream:
            fraction = next((float(row["contamination"]) for row in DictReader(stream, delimiter="\t")
                             if row["sample"] == tumor), 0.)
    priors = load_orientation_priors(orientation).get(tumor, {})
    mixture, strand = SomaticMixture(callable_sites), StrandModel()
    with pysam.VariantFile(raw) as reader, pysam.FastaFile(fasta) as reference:
        header = _output_header(reader.header)
        sites = [Site.read(record, tumor, normal, reference, priors) for record in reader if record.alts]
    sites = [site for site in sites if site.concrete]
    haplotypes = {}
    for _ in range(2):
        posteriors = [_probabilities(site, mixture, strand, fraction, haplotypes) for site in sites]
        training, haplotypes, strand_steps = _training_data(sites, posteriors)
        strand.fit(strand_steps)
        mixture.fit(*training)
    posteriors = [_probabilities(site, mixture, strand, fraction, haplotypes) for site in sites]
    threshold = error_threshold((p for errors in posteriors for p in errors.errors))
    effective_threshold = min(max(threshold, 1e-10), 1 - 1e-10)
    published_header = header.copy()
    published_header.info.remove_header("AS_FilterStatus")
    published_header = published_header.copy()
    published_header.info.add(
        "AS_FilterStatus", "A", "String",
        "Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the "
        "most lenient/sensitive status across all alleles.",
    )
    with publish_vcf(output) as staged, pysam.VariantFile(staged, "w", header=published_header) as writer:
        for site, errors in zip(sites, posteriors, strict=True):
            record = _apply(site, errors, effective_threshold, header, orientation=bool(priors))
            # Mutect2 puts the pipe-delimited allele statuses in a single string, even with Number=A.
            record.translate(published_header)
            writer.write(record)
    _write_filter_stats(output, sites, posteriors, mixture, threshold)
    if report is not None:
        write_status(report, {"callable": callable_sites, "input_records": len(sites), "threshold": threshold,
                              "contamination": fraction, "cluster_weights": np.exp(mixture.log_weights).tolist(),
                              "beta_shapes": [list(map(float, shape)) for shape in mixture.shapes],
                              "log_priors": mixture.log_priors.tolist(), "strand_model": vars(strand)})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for path in ("raw", "reference", "stats", "output"):
        parser.add_argument(path, type=Path)
    parser.add_argument("--tumor", required=True)
    parser.add_argument("--normal", required=True)
    parser.add_argument("--contamination", type=Path)
    parser.add_argument("--orientation", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    filter_somatic_calls(args.raw, args.reference, args.stats, args.output, args.tumor, args.normal,
                        contamination=args.contamination, orientation=args.orientation, report=args.report)


if __name__ == "__main__":
    main()
