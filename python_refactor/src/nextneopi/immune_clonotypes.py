"""Find read-supported human V(D)J junctions and count clonotypes."""

from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import ExitStack
import csv
from dataclasses import dataclass, field, replace
from decimal import Decimal
from functools import cached_property, lru_cache
from itertools import combinations, islice, pairwise, product
from math import comb
from multiprocessing import get_context
from pathlib import Path
import re

import numpy as np
from pysam import FastxFile
from scipy.stats import binom
import yaml

try:
    from numba import njit
except ImportError:
    njit = None

from .coding_sequence import COMPLEMENT, translate
from .immune_anchor_screen import AnchorScoreScreen
from .immune_batch_score import BatchReadScores, exact_read_geometry, exact_read_trace
from .immune_contigs import ContigParameters, assemble_contigs
from .immune_quality import MAX_CLONE_SUPPORT, MAX_CONSENSUS_QUALITY, beta_phred, beta_quality_weights, read_quality_island
from .immune_reference import Segment, load_repseqio
from .immune_seed_filter import READ_SCORING as _READ_SCORING, ReadScoreFilter, ReceptorSeedIndex


_FEATURES = ("FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4")
_UNCOVERED_FEATURE = "region_not_covered"
_NUCLEOTIDE_FIELDS = tuple(field for feature in _FEATURES for field in (f"nSeq{feature}", f"minQual{feature}"))
_AMINO_ACID_FIELDS = tuple(f"aaSeq{feature}" for feature in _FEATURES)
_FIELDS = ("cloneId", "cloneCount", "cloneFraction", "targetSequences", "targetQualities",
           *(f"best{kind}Hit" for kind in "VDJC"), *(f"all{kind}HitsWithScore" for kind in "VDJC"),
           *(f"all{kind}Alignments" for kind in "VDJC"),
           *_NUCLEOTIDE_FIELDS, *_AMINO_ACID_FIELDS, "refPoints")
_RELEASE_EXPORT_FIELDS = tuple(column for column in _FIELDS if not column.startswith("best"))
_RELEASE_EXPORT_NAMES = {"cloneCount": "readCount", "cloneFraction": "readFraction"}
_INTEGRAL_HIT_SCORE = re.compile(r"\.0(?=\))")
_EXPORT_FIELDS = {
    "-cloneId": ("cloneId",), "-readCount": ("cloneCount",), "-readFraction": ("cloneFraction",),
    "-targetSequences": ("targetSequences",), "-targetQualities": ("targetQualities",),
    **{f"-{kind.lower()}Hit": (f"best{kind}Hit",) for kind in "VDJC"},
    **{f"-{kind.lower()}HitsWithScore": (f"all{kind}HitsWithScore",) for kind in "VDJC"},
    **{f"-{kind.lower()}Alignments": (f"all{kind}Alignments",) for kind in "VDJC"},
    "-allNFeaturesWithMinQuality": _NUCLEOTIDE_FIELDS, "-allAAFeatures": _AMINO_ACID_FIELDS,
    "-defaultAnchorPoints": ("refPoints",),
}
_CHAINS = frozenset(("IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"))
_REFERENCE_FIELDS = {"name", "chain", "segment", "sequence", "cdr3_anchor"}
_SEED_LENGTH = 5
_MIN_OVERLAP = 12
_MIN_N_OVERLAP = 5
_BASES = "ACGT"
_CLONE_NUCLEOTIDE_ORDER = str.maketrans("AGCT", "0123")
_SCORE_MATRIX = re.compile(r"simple\(\s*match\s*=\s*(-?\d+)\s*,\s*mismatch\s*=\s*(-?\d+)\s*\)")
_MAPPING_THRESHOLD = re.compile(r"\s*([0-9]+)\s*(?:(?:of|from)\s*([0-9]+)\s*)?")


@dataclass(frozen=True, slots=True)
class HitRules:
    scoring: tuple[int, int, int, int | None]
    minimum_score: float
    relative_score: float
    max_hits: int
    minimum_length: int = 1
    seed_length: int = _SEED_LENGTH
    floating_right: bool = True
    floating_left: bool = True


_CLONE_AFFINE = (10, -19, -62, -11)
_CLONE_LINEAR = (5, -9, -12, None)
_READ_HITS = (HitRules(_READ_SCORING, 55, 0.87, 7, 15, floating_left=False), HitRules(_READ_SCORING, 25, 0.85, 3),
              HitRules(_READ_SCORING, 50, 0.87, 7, 15, floating_right=False), HitRules(_READ_SCORING, 40, 0.87, 7, 15))
_CLONE_HITS = (HitRules(_CLONE_AFFINE, 1, 0.8, 5), HitRules(_CLONE_LINEAR, 25, 0.85, 3),
               HitRules(_CLONE_AFFINE, 1, 0.97, 5), HitRules(_CLONE_LINEAR, 1, 0.97, 5))


@dataclass(frozen=True, slots=True)
class Preset:
    name: str
    variable_feature: str
    align_constant: bool
    partial_rounds: int = 2
    minimum_n_overlap: int = 7
    minimum_n_overlap_share: float = 0.65
    trim_quality: int = 10
    trim_window: int = 6
    bad_quality: int = 15
    max_bad_fraction: float = 0.7
    mapping_variant_budget: int = 106  # Exact sequence plus one or two substitutions among five positions.
    min_clone_quality: int = 20
    beta_quality: bool = True
    min_clone_length: int = 12
    add_cluster_reads: bool = False
    filter_out_of_frame: bool = False
    filter_stops: bool = False
    split_chains: bool = True
    assemble_contigs: bool = True
    contig_parameters: ContigParameters = ContigParameters()
    export_chains: frozenset[str] = _CHAINS
    export_fields: tuple[str, ...] = _FIELDS
    export_header: bool = True
    extend_tcr: bool = True
    minimum_extend_v_score: int = 50
    minimum_extend_j_score: int = 50
    extension_quality: int = 30
    replace_wildcards: bool = True
    overlap_paired_reads: bool = True
    minimum_mate_overlap: int = 13
    minimum_mate_match_quality: int = 364
    minimum_mate_identity: float = 0.7
    max_mate_quality: int = 50
    minimum_partial_overlap: int = _MIN_OVERLAP
    minimum_partial_identity: float = 0.95
    partial_seed_length: int = _MIN_OVERLAP
    max_partial_quality: int = 45
    read_hits: tuple[HitRules, ...] = _READ_HITS
    clone_hits: tuple[HitRules, ...] = _CLONE_HITS
    contig_d_hits: HitRules = _READ_HITS[1]
    minimum_alignment_score: float = 200
    vj_overlap_window: int = 3
    alignment_boundary_tolerance: int = 5
    v_edge_realign_min_score: float | None = None
    include_optional_scores: tuple[str, ...] = ("D", "C")
    cluster_clones: bool = True
    cluster_depth: int = 2
    cluster_n_mutations: int = 1
    cluster_mutation_probability: float | None = 0.001
    cluster_correction_power: float = 0.001
    cluster_substitution_rate: float = 0.002
    cluster_indel_rate: float = 0.0002


_PRESETS = {
    "exome-seq": Preset("exome-seq", "VGeneWithP", False, v_edge_realign_min_score=35),
    "rna-seq": Preset("rna-seq", "VTranscriptWithP", True),
}


def _export_columns(export, preset, spec):
    entries = export.get("fields")
    if entries is None:
        return preset.export_fields
    columns = []
    for entry in entries:
        flag = entry.get("field") if isinstance(entry, dict) else entry
        if flag not in _EXPORT_FIELDS:
            raise ValueError(f"Unsupported native MiXCR export field {flag!r} in {spec}")
        columns.extend(_EXPORT_FIELDS[flag])
    if not columns:
        raise ValueError(f"MiXCR export requires at least one field in {spec}")
    return tuple(columns)


def _export_chains(value, spec):
    if value == "ALL":
        return _CHAINS
    labels = value.replace(",", " ").split() if isinstance(value, str) else value or ()
    repertoire = set(labels) & {"IG", "TR"}
    chains = frozenset(set(labels) - repertoire
                       | {chain for chain in _CHAINS if any(chain.startswith(group) for group in repertoire)})
    if not chains or not chains <= _CHAINS:
        raise ValueError(f"Unsupported native MiXCR chain selection in {spec}")
    return chains


def _hit_rules(parameters, defaults):
    profiles = []
    for kind, fallback in zip("VDJC", defaults, strict=True):
        values = parameters.get(f"{kind.lower()}Parameters") or {}
        values = {**values, **(values.get("parameters") or {})}
        scoring = fallback.scoring
        if (options := values.get("scoring")) is not None:
            match, mismatch, gap, extension = scoring
            if (matrix := options.get("subsMatrix")) is not None:
                parsed = _SCORE_MATRIX.fullmatch(matrix)
                if parsed is None:
                    raise ValueError(f"Unsupported native MiXCR substitution matrix {matrix!r}")
                match, mismatch = map(int, parsed.groups())
            method = options.get("type")
            if method == "linear":
                gap, extension = int(options.get("gapPenalty", gap)), None
            elif method == "affine":
                gap, extension = int(options.get("gapOpenPenalty", gap)), int(options.get("gapExtensionPenalty", extension or gap))
            else:
                raise ValueError(f"Unsupported native MiXCR alignment type {method!r}")
            scoring = match, mismatch, gap, extension
        settings = replace(
            fallback, scoring=scoring,
            minimum_score=float(values.get("absoluteMinScore") if values.get("absoluteMinScore") is not None
                                else fallback.minimum_score),
            relative_score=float(values.get("relativeMinScore") if values.get("relativeMinScore") is not None
                                 else fallback.relative_score),
            max_hits=int(values.get("maxHits") if values.get("maxHits") is not None else fallback.max_hits),
            minimum_length=int(values.get("minAlignmentLength", fallback.minimum_length)),
            seed_length=int(values.get("mapperKValue", fallback.seed_length)),
            floating_right=values.get("floatingRightBound", fallback.floating_right),
            floating_left=values.get("floatingLeftBound", fallback.floating_left),
        )
        match, mismatch, gap, extension = settings.scoring
        if (settings.max_hits < 1 or min(settings.minimum_length, settings.seed_length) < 1
                or not 0 <= settings.relative_score <= 1 or match <= 0
                or mismatch > 0 or gap >= 0 or extension is not None and extension >= 0):
            raise ValueError(f"Invalid MiXCR {kind} alignment scoring or thresholds")
        profiles.append(settings)
    return tuple(profiles)


def _mapping_variant_budget(value, spec):
    match = _MAPPING_THRESHOLD.fullmatch(str(value))
    if match is None:
        raise ValueError(f"Invalid MiXCR mappingThreshold {value!r} in {spec}")
    substitutions = int(match[1])
    positions = substitutions if match[2] is None else int(match[2])
    if substitutions > positions:
        raise ValueError(f"Invalid MiXCR mappingThreshold {value!r} in {spec}")
    return sum(comb(positions, edits) * 3 ** edits for edits in range(substitutions + 1))


def load_clonotype_preset(name: str, spec: Path | None = None) -> Preset:
    if name not in _PRESETS:
        raise ValueError(f"Unknown native MiXCR preset: {name}")
    preset = _PRESETS[name]
    if spec is None:
        return preset
    document = yaml.safe_load(spec.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise ValueError(f"Expected a MiXCR preset mapping in {spec}")
    pipeline = document.get("pipeline")
    if pipeline is not None and (not isinstance(pipeline, list) or
                                 not {"align", "assemble", "exportClones"} <= set(pipeline)):
        raise ValueError(f"Expected a full MiXCR analysis preset in {spec}")
    alignment = document.get("align") or {}
    replace_wildcards = alignment.get("replaceWildcards", preset.replace_wildcards)
    if not isinstance(replace_wildcards, bool):
        raise ValueError(f"Invalid MiXCR replaceWildcards {replace_wildcards!r} in {spec}")
    overlap_paired_reads = alignment.get("overlapPairedReads", preset.overlap_paired_reads)
    if not isinstance(overlap_paired_reads, bool):
        raise ValueError(f"Invalid MiXCR overlapPairedReads {overlap_paired_reads!r} in {spec}")
    parameters = alignment.get("parameters") or {}
    partial = document.get("assemblePartial") or {}
    overlap = partial.get("parameters") or {}
    mate_merger = parameters.get("mergerParameters") or {}
    partial_merger = overlap.get("mergerParameters") or {}
    clone = (document.get("assemble") or {}).get("cloneAssemblerParameters") or {}
    clustering = clone.get("cloneClusteringParameters", {})
    correction = (clustering or {}).get("clusteringFilter") or {}
    default_filter = ("advanced" if correction and "specificMutationProbability" not in correction
                      else "relativeConcentration")
    cluster_filter = correction.get("type", default_filter)
    read_hits = _hit_rules(parameters, preset.read_hits)
    clone_hits = _hit_rules(clone.get("cloneFactoryParameters") or {}, preset.clone_hits)
    contigs = document.get("assembleContigs") or {}
    assemble_contigs = "assembleContigs" in pipeline if pipeline is not None else preset.assemble_contigs
    contig_factory = contigs.get("cloneFactoryParameters", {})
    v, d, j, c = clone_hits
    contig_d_hits = d
    if assemble_contigs and contig_factory is not None:
        # The contig factory fills unset D fields from the aligner parameters.
        v, contig_d_hits, j, c = _hit_rules(contig_factory, (v, read_hits[1], j, c))
        clone_hits = v, d, j, c
    extension = document.get("extend") or {}
    export = document.get("exportClones") or {}
    if clone.get("assemblingFeatures", ["CDR3"]) != ["CDR3"] or (
        export.get("splitFilesBy", ["chain"]) not in ([], ["chain"])
    ):
        raise ValueError(f"Native clonotype export requires CDR3 assembly and supports optional chain splitting: {spec}")
    if clustering and (clustering.get("searchParameters", "twoMismatchesOrIndels") != "twoMismatchesOrIndels"
                       or cluster_filter not in {"advanced", "relativeConcentration"}):
        raise ValueError(f"Unsupported native MiXCR clone clustering policy in {spec}")
    cluster = clustering or {}
    v_edge_minimum = (parameters.get("vParameters") or {}).get(
        "edgeRealignmentMinScoreOverride", preset.v_edge_realign_min_score)
    adapted = replace(
        preset,
        variable_feature=(parameters.get("vParameters") or {}).get("geneFeatureToAlign", preset.variable_feature),
        align_constant=parameters.get("cParameters", preset.align_constant) not in (None, False),
        partial_rounds=int(partial.get("repeats", preset.partial_rounds) if pipeline is None
                           or "assemblePartial" in pipeline else 0),
        minimum_n_overlap=int(overlap.get("minimalNOverlap", preset.minimum_n_overlap)),
        minimum_n_overlap_share=float(overlap.get("minimalNOverlapShare", preset.minimum_n_overlap_share)),
        trim_quality=int(alignment.get("trimmingQualityThreshold", preset.trim_quality)),
        trim_window=int(alignment.get("trimmingWindowSize", preset.trim_window)),
        bad_quality=int(clone.get("badQualityThreshold", preset.bad_quality)),
        max_bad_fraction=float(clone.get("maxBadPointsPercent", preset.max_bad_fraction)),
        mapping_variant_budget=(_mapping_variant_budget(clone["mappingThreshold"], spec) if "mappingThreshold" in clone
                                else preset.mapping_variant_budget),
        min_clone_quality=int(clone.get("minimalQuality", preset.min_clone_quality)),
        beta_quality=(clone["qualityAggregationType"] == "BetaScore" if "qualityAggregationType" in clone
                      else preset.beta_quality),
        min_clone_length=int(clone.get("minimalClonalSequenceLength", preset.min_clone_length)),
        add_cluster_reads=bool(clone.get("addReadsCountOnClustering", preset.add_cluster_reads)),
        filter_out_of_frame=bool(export.get("filterOutOfFrames", preset.filter_out_of_frame)),
        filter_stops=bool(export.get("filterStops", preset.filter_stops)),
        split_chains=bool(export["splitFilesBy"]) if "splitFilesBy" in export else preset.split_chains,
        assemble_contigs=assemble_contigs,
        contig_parameters=ContigParameters.from_preset(contigs.get("parameters") or {}) if assemble_contigs
                          else preset.contig_parameters,
        export_chains=_export_chains(export.get("chains", "ALL"), spec),
        export_fields=_export_columns(export, preset, spec),
        export_header=not export.get("noHeader", False),
        extend_tcr="extend" in pipeline if pipeline is not None else preset.extend_tcr,
        minimum_extend_v_score=int(extension.get("minimalVScore", preset.minimum_extend_v_score)),
        minimum_extend_j_score=int(extension.get("minimalJScore", preset.minimum_extend_j_score)),
        extension_quality=int(extension.get("quality", preset.extension_quality)),
        replace_wildcards=replace_wildcards,
        overlap_paired_reads=overlap_paired_reads,
        minimum_mate_overlap=int(mate_merger.get("minimalOverlap", preset.minimum_mate_overlap)),
        minimum_mate_match_quality=int(mate_merger.get("minimalMatchQualitySum", preset.minimum_mate_match_quality)),
        minimum_mate_identity=float(mate_merger.get("minimalIdentity", preset.minimum_mate_identity)),
        max_mate_quality=int(mate_merger.get("maxQuality", preset.max_mate_quality)),
        minimum_partial_overlap=int(overlap.get("minimalAssembleOverlap", preset.minimum_partial_overlap)),
        minimum_partial_identity=float(partial_merger.get("minimalIdentity", preset.minimum_partial_identity)),
        partial_seed_length=int(overlap.get("kValue", preset.partial_seed_length)),
        max_partial_quality=int(partial_merger.get("maxQuality", preset.max_partial_quality)),
        read_hits=read_hits,
        clone_hits=clone_hits,
        contig_d_hits=contig_d_hits,
        minimum_alignment_score=float(parameters.get("minSumScore", preset.minimum_alignment_score)),
        vj_overlap_window=int(parameters.get("vjOverlapWindow", preset.vj_overlap_window)),
        alignment_boundary_tolerance=int(parameters.get("alignmentBoundaryTolerance",
                                                        preset.alignment_boundary_tolerance)),
        v_edge_realign_min_score=None if v_edge_minimum is None else float(v_edge_minimum),
        include_optional_scores=tuple(kind for kind in "DC" if parameters.get(f"include{kind}Score", True)),
        cluster_clones=clustering is not None,
        cluster_depth=int(cluster.get("searchDepth", preset.cluster_depth)),
        cluster_n_mutations=int(cluster.get("allowedMutationsInNRegions", preset.cluster_n_mutations)),
        cluster_mutation_probability=(float(correction.get("specificMutationProbability", preset.cluster_mutation_probability))
                                      if cluster_filter == "relativeConcentration" else None),
        cluster_correction_power=float(correction.get("correctionPower", preset.cluster_correction_power)),
        cluster_substitution_rate=float(correction.get("backgroundSubstitutionRate", preset.cluster_substitution_rate)),
        cluster_indel_rate=float(correction.get("backgroundIndelRate", preset.cluster_indel_rate)),
    )
    if (adapted.trim_window <= 0 or adapted.partial_rounds < 0 or adapted.minimum_n_overlap < 0
            or not 0 <= adapted.minimum_n_overlap_share <= 1 or adapted.min_clone_length < 1
            or not 0 <= adapted.min_clone_quality <= 93 or adapted.minimum_mate_overlap < 1
            or not 0 <= adapted.minimum_mate_identity <= 1 or not 0 <= adapted.minimum_partial_identity <= 1
            or min(adapted.minimum_partial_overlap, adapted.partial_seed_length) < 1
            or not 0 <= adapted.max_mate_quality <= 93 or not 0 <= adapted.max_partial_quality <= 93
            or not 0 <= adapted.extension_quality <= 93
            or min(adapted.cluster_depth, adapted.cluster_n_mutations) < 0
            or (adapted.cluster_mutation_probability is not None and not 0 <= adapted.cluster_mutation_probability <= 1)
            or not all(0 <= value <= 1 for value in (adapted.cluster_correction_power,
                                                    adapted.cluster_substitution_rate, adapted.cluster_indel_rate))):
        raise ValueError(f"Invalid quality or overlap settings in MiXCR preset {spec}")
    if min(adapted.vj_overlap_window, adapted.alignment_boundary_tolerance) < 0:
        raise ValueError(f"Invalid MiXCR alignment boundary setting in {spec}")
    if adapted.v_edge_realign_min_score is not None and adapted.v_edge_realign_min_score < 0:
        raise ValueError(f"Invalid MiXCR V edge realignment score in {spec}")
    return adapted


@dataclass(frozen=True, slots=True)
class Hit:
    segment: Segment
    score: int
    start: int
    stop: int
    anchor: int | None
    ref_start: int = 0
    ref_stop: int = 0
    edits: tuple[str, ...] = ()
    positions: tuple[tuple[int, int], ...] = ()


@dataclass(frozen=True, slots=True)
class Read:
    sequence: str
    quality: tuple[int, ...]
    trimmed_tips: tuple[str, str] = field(default=("", ""), compare=False, repr=False)

    def reverse(self):
        left, right = self.trimmed_tips
        tips = right.translate(COMPLEMENT)[::-1], left.translate(COMPLEMENT)[::-1]
        return Read(self.sequence.translate(COMPLEMENT)[::-1], self.quality[::-1], tips)


@dataclass(frozen=True, slots=True)
class Partial:
    read: Read
    hit: Hit
    template_edge: int
    target: Read | None = None


@dataclass(slots=True)
class Junction:
    chain: str
    read: Read
    rank: tuple[int, int]
    calls: dict[str, Hit]
    n_region: tuple[int, int]
    target: Read | None = None
    target_offset: int = 0
    mate: Read | None = None
    imputed_joining_score: tuple[str, int] | None = None
    terminal_joining_rescue: bool = False
    verified_truncated_v: bool = False
    overlap_seed_context: tuple[str, str, bool] | None = None

    @property
    def key(self):
        return self.chain, self.read.sequence


@dataclass(slots=True)
class Clone:
    count: int = 0
    genes: dict[str, Counter] = field(default_factory=lambda: defaultdict(Counter))
    quality: tuple[int, ...] = ()
    n_regions: Counter = field(default_factory=Counter)
    fragments: Counter = field(default_factory=Counter)
    beta_support: bytearray = field(default_factory=bytearray)
    beta_reads: int = 0
    constant_reads: Counter[tuple[str, str]] = field(default_factory=Counter)
    imputed_joining_scores: Counter[tuple[str, int]] = field(default_factory=Counter)
    core_vj_scores: dict[str, Counter] = field(default_factory=dict)
    verified_truncated_v_reads: int = 0
    overlap_seed_contexts: Counter[tuple[str, str, bool]] = field(default_factory=Counter)

    def add(self, junction: Junction, *, corrected_cdr3: str | None = None, mapped: bool = False) -> None:
        self.count += 1
        evidence_quality = junction.read.quality
        if corrected_cdr3 is None:
            if not self.beta_support:
                self.beta_support = bytearray(len(evidence_quality))
            weights = beta_quality_weights()
            for position, phred in enumerate(evidence_quality):
                support = self.beta_support[position]
                if support < MAX_CLONE_SUPPORT:
                    weight = weights[min(max(0, phred), len(weights) - 1)]
                    self.beta_support[position] = min(MAX_CLONE_SUPPORT, support + weight)
            self.beta_reads += 1
        if corrected_cdr3 is not None:
            evidence_quality = tuple(q if read_base == expected else 0 for q, read_base, expected in
                                     zip(evidence_quality, junction.read.sequence, corrected_cdr3, strict=True))
        self.quality = (tuple(max(a, b) for a, b in zip(self.quality, evidence_quality, strict=True))
                        if self.quality else evidence_quality)
        self.n_regions[junction.n_region] += 1
        target = junction.target
        offset = junction.target_offset
        end = offset + len(junction.read.sequence)
        if target is not None and target.sequence[offset:end] == junction.read.sequence:
            anchored = (target.sequence, target.quality, offset, end) if offset or end < len(target.sequence) else None
            mate = (junction.mate.sequence, junction.mate.quality) if junction.mate is not None else None
            if anchored is not None or mate is not None:
                self.fragments[anchored, mate] += 1
                if anchored is not None and mate is None and corrected_cdr3 is None and not mapped:
                    self.verified_truncated_v_reads += junction.verified_truncated_v
                    if junction.overlap_seed_context is not None:
                        self.overlap_seed_contexts[junction.overlap_seed_context] += 1
        if corrected_cdr3 is None and target is not None and "J" in junction.calls:
            suffix = target.sequence[junction.calls["J"].stop:]
            mate_bases = junction.mate.sequence if junction.mate is not None else ""
            if suffix or mate_bases:
                self.constant_reads[suffix, mate_bases] += 1
        if corrected_cdr3 is None and junction.imputed_joining_score is not None:
            self.imputed_joining_scores[junction.imputed_joining_score] += 1
        for kind, hit in junction.calls.items():
            key = hit.segment.name, hit.score
            self.genes[kind][key] += 1
            if kind in ("V", "J") and not mapped and corrected_cdr3 is None:
                if kind not in self.core_vj_scores:
                    self.core_vj_scores[kind] = Counter()
                self.core_vj_scores[kind][key] += 1

    def merge(self, other) -> None:
        self.count += other.count
        self.fragments.update(other.fragments)
        self.verified_truncated_v_reads += other.verified_truncated_v_reads
        self.overlap_seed_contexts.update(other.overlap_seed_contexts)
        self.constant_reads.update(other.constant_reads)
        self.imputed_joining_scores.update(other.imputed_joining_scores)
        for kind, hits in other.genes.items():
            self.genes[kind].update(hits)


def _alignment_trace(sequence, reference, scoring, anchored, trace, insertion_trace, deletion_trace, rows, ambiguous,
                     terminal=False, reference_first=False):
    """Fill the same traceback for the Python and compiled alignment paths."""
    width = len(reference) + 1
    previous, current, previous_insertions, current_insertions = rows
    match_score, mismatch_score, gap, extension = scoring
    affine = extension is not None
    reference_gap_first = reference_first and not affine
    extend = gap if extension is None else extension
    impossible = 0
    if anchored:
        impossible = (len(sequence) + width + 1) * min(gap, extend, mismatch_score, -1)
        for j in range(1, width):
            previous[j] = gap + (j - 1) * extend
            trace[j] = 3
        if affine:
            for j in range(width):
                previous_insertions[j] = impossible
    best, best_i, best_j = 0, 0, 0
    for i, query in enumerate(sequence, 1):
        deletion_state = impossible
        current[0] = 0
        if anchored:
            current[0] = gap + (i - 1) * extend
            trace[i * width] = 2
        if affine:
            current_insertions[0] = current[0]
        for j, base in enumerate(reference, 1):
            diagonal = previous[j - 1] + (match_score if query == base and query != ambiguous else mismatch_score)
            insertion, deletion = previous[j] + gap, current[j - 1] + gap
            index = i * width + j
            if affine:
                if previous_insertions[j] + extend > insertion:
                    insertion = previous_insertions[j] + extend
                    insertion_trace[index] = 1
                if deletion_state + extend > deletion:
                    deletion = deletion_state + extend
                    deletion_trace[index] = 1
                current_insertions[j], deletion_state = insertion, deletion
            score = max(diagonal, insertion, deletion) if anchored else max(0, diagonal, insertion, deletion)
            current[j] = score
            if anchored or score:
                if score == diagonal:
                    trace[index] = 1
                elif score == insertion and (not reference_gap_first or score != deletion):
                    trace[index] = 2
                else:
                    trace[index] = 3
                wins = score > best or (reference_first and score == best and j < best_j)
                if wins and (not terminal or i == len(sequence) or j == len(reference)):
                    best, best_i, best_j = score, i, j
        previous, current = current, previous
        previous_insertions, current_insertions = current_insertions, previous_insertions
    return best, best_i, best_j


_compiled_alignment_trace = njit(cache=True, nogil=True)(_alignment_trace) if njit is not None else None


def _align(sequence: str, segment: Segment, *,
           scoring: tuple[int, int, int, int | None] = _READ_SCORING, anchored: bool = False,
           terminal: bool = False, reference_first: bool = False) -> Hit | None:
    """Align locally or extend from a known shared boundary, retaining the traceback."""
    reference = segment.sequence
    width = len(reference) + 1
    trace_size = (len(sequence) + 1) * width
    gap_trace_size = trace_size if scoring[3] is not None else 0
    if _compiled_alignment_trace is not None and sequence.isascii() and reference.isascii():
        trace = np.zeros(trace_size, dtype=np.uint8)
        insertion_trace = np.zeros(gap_trace_size, dtype=np.uint8)
        deletion_trace = np.zeros(gap_trace_size, dtype=np.uint8)
        best, best_i, best_j = _compiled_alignment_trace(
            sequence.encode("ascii"), reference.encode("ascii"), scoring, anchored,
            trace, insertion_trace, deletion_trace, np.zeros((4, width), dtype=np.int64), ord("N"), terminal, reference_first,
        )
        trace = memoryview(trace)
        insertion_trace = memoryview(insertion_trace)
        deletion_trace = memoryview(deletion_trace)
    else:
        trace = bytearray(trace_size)
        insertion_trace = bytearray(gap_trace_size)
        deletion_trace = bytearray(gap_trace_size)
        best, best_i, best_j = _alignment_trace(
            sequence, reference, scoring, anchored, trace, insertion_trace, deletion_trace,
            [[0] * width for _ in range(4)], "N", terminal, reference_first,
        )
    if not best:
        return None
    return _hit_from_trace(sequence, segment, best, best_i, best_j, trace, insertion_trace, deletion_trace)


def _hit_from_trace(sequence, segment, best, best_i, best_j, trace, insertion_trace, deletion_trace):
    reference = segment.sequence
    width = len(reference) + 1
    affine = bool(len(insertion_trace))
    i, j = best_i, best_j
    projected = None
    edits = []
    positions = [(j, i)]
    step = trace[i * width + j]
    while step:
        index = i * width + j
        next_step = 0
        if step == 1:
            if segment.anchor == j - 1:
                projected = i - 1
            if reference[j - 1] != sequence[i - 1]:
                edits.append(f"S{reference[j - 1]}{j - 1}{sequence[i - 1]}")
            i -= 1
            j -= 1
        elif step == 2:
            edits.append(f"I{j}{sequence[i - 1]}")
            i -= 1
            if affine and insertion_trace[index]:
                next_step = 2
        else:
            edits.append(f"D{reference[j - 1]}{j - 1}")
            j -= 1
            if affine and deletion_trace[index]:
                next_step = 3
        positions.append((j, i))
        step = next_step or trace[i * width + j]
    return Hit(segment, best, i, best_i, projected, j, best_j, tuple(reversed(edits)),
               tuple(reversed(positions)))


def _align_read_segment(sequence, segment, score):
    if score > 0 and (ending := exact_read_trace(sequence, segment.sequence, score)) is not None:
        best_i, best_j, trace = ending
        return _hit_from_trace(sequence, segment, score, best_i, best_j, trace, (), ())
    return _align(sequence, segment)


def _reference_segments(path, preset):
    if path.name.endswith((".json", ".json.gz", ".jar")):
        yield from ((preset.variable_feature, segment) for segment in
                    load_repseqio(path, preset.variable_feature, align_constant=preset.align_constant))
        return
    with path.open(newline="", encoding="utf-8") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if missing := _REFERENCE_FIELDS - set(rows.fieldnames or ()):
            raise ValueError(f"Missing germline columns in {path}: {', '.join(sorted(missing))}")
        for row in rows:
            points = tuple((name, int(position)) for name, sep, position in
                           (value.strip().partition("=") for value in (row.get("ref_points") or "").split(";"))
                           if sep)
            anchor = row["cdr3_anchor"]
            yield row.get("feature") or "", Segment(row["name"], row["chain"], row["segment"], row["sequence"].upper(),
                                                    int(anchor) if anchor not in {"", "."} else None, points)


class _ReadGroups:
    """Keep exact score bounds until a caller needs the ranked V/J geometry."""

    def __init__(self, panel, sequence, candidates, detailed, batch=None):
        self.panel = panel
        self.sequence = sequence
        self.candidates = candidates
        self.detailed = detailed
        self.batch = batch
        self.resolved = {}
        self.geometries = {}
        self.alignments = {}

    def bound(self, key):
        return max(float("inf") if score is None else score for _, score, _ in self.candidates[key])

    def get(self, key):
        if key not in self.resolved:
            self.resolved[key] = self._resolve(key) if key in self.candidates else ()
        return self.resolved[key]

    def _short_circuit(self, segment, score):
        rules = self.panel.read_rules[segment.kind]
        stop, ref_stop = self.panel.batch_scores.ending(self.batch, segment.sequence)
        if stop < rules.minimum_length:
            return True, None
        if score % 5 == 0 and stop < score // 5 + 16:
            return True, self._early_ungapped(segment, score, stop, ref_stop, rules.minimum_length)
        anchor = segment.anchor
        if anchor is None or (score + 4) // 5 < rules.minimum_length:
            return False, None
        # Each deletion beyond the stop's maximum diagonal count costs 21.
        # This bounds how far left the exact winning path could have started.
        ref_start_bound = ref_stop - stop - (5 * stop - score) // 21
        if ref_start_bound <= anchor < ref_stop:
            return False, None
        if segment.kind == "J" and anchor < ref_stop and ref_start_bound <= anchor + 3:
            return False, None
        if self.panel.preset.extend_tcr and segment.chain.startswith("TR"):
            if segment.kind == "V" and ref_stop > anchor and ref_start_bound <= anchor + 7:
                return False, None
            if segment.kind == "J" and stop == len(self.sequence) and ref_stop < anchor + 3:
                return False, None
        # Keep the score and ranking slot. This hit cannot project the
        # anchor or supply an extension, and its length is already certified.
        return True, Hit(segment, score, stop - rules.minimum_length, stop, None, 0, ref_stop)

    @staticmethod
    def _early_ungapped(segment, score, stop, ref_stop, minimum_length):
        # Both penalty magnitudes are 1 modulo 5. A path scoring a multiple
        # of 5 therefore needs at least five errors if it has any. Each
        # error adds at least 16/5 consumed query bases above score/5.
        length = score // 5
        if length < minimum_length:
            return None
        start, ref_start = stop - length, ref_stop - length
        anchor = segment.anchor
        projected = start + anchor - ref_start if anchor is not None and ref_start <= anchor < ref_stop else None
        return Hit(segment, score, start, stop, projected, ref_start, ref_stop)

    def _candidate_hit(self, segment, score, batched, scoring):
        key = segment.sequence, scoring
        if batched and not self.detailed:
            if self.batch is not None:
                decided, hit = self._short_circuit(segment, score)
                if decided:
                    return hit
            if key not in self.geometries:
                ending = self.panel.batch_scores.ending(self.batch, segment.sequence) if self.batch is not None else None
                if ending is not None and score > 0 and score % 5 == 0:
                    stop, ref_stop = ending
                    length = score // 5
                    suffix = self.sequence[stop - length:stop]
                    if len(suffix) == length and "N" not in suffix and suffix == segment.sequence[ref_stop - length:ref_stop]:
                        # Any better diagonal prefix would exceed the exact peak.
                        # The traceback picks this diagonal when a gap ties it.
                        rules = self.panel.read_rules[segment.kind]
                        return self._early_ungapped(segment, score, stop, ref_stop, rules.minimum_length)
                self.geometries[key] = exact_read_geometry(self.sequence, segment.sequence, score, ending)
            if (geometry := self.geometries[key]) is not None:
                (stop, ref_stop, start, ref_start), positions = geometry
                anchor = int(positions[segment.anchor]) if segment.anchor is not None else -1
                return Hit(segment, score, start, stop, anchor if anchor >= 0 else None, ref_start, ref_stop)
        if key not in self.alignments:
            self.alignments[key] = (_align_read_segment(self.sequence, segment, score)
                                    if batched and self.detailed else _align(self.sequence, segment, scoring=scoring))
        hit = self.alignments[key]
        if hit is None or hit.segment == segment:
            return hit
        anchor = hit.anchor
        if hit.segment.anchor != segment.anchor:
            anchor = next(
                (query for (ref, query), (next_ref, next_query) in pairwise(hit.positions)
                 if ref == segment.anchor and next_ref == ref + 1 and next_query == query + 1),
                None,
            )
        return replace(hit, segment=segment, anchor=anchor)

    def _short_terminal_joining_hits(self, rules, candidates):
        """Keep an exact terminal J core if one additional column can pass the score cutoff."""
        length = rules.minimum_length - 1
        score_limit = rules.scoring[0] * length
        if score_limit + rules.scoring[1] < rules.minimum_score:
            return ()
        values = []
        for segment, score, _ in candidates:
            if score is not None and score != score_limit:
                continue
            hit = _align(self.sequence, segment, scoring=rules.scoring)
            if (hit is not None and hit.score == score_limit and hit.stop - hit.start == length
                    and hit.stop == len(self.sequence) and hit.anchor is not None
                    and hit.anchor + 3 <= hit.stop and hit.start > 0 and hit.ref_start > 0 and not hit.edits):
                values.append(hit)
        return tuple(sorted(values, key=lambda hit: (-hit.score, hit.segment.name))[:rules.max_hits])

    def _resolve(self, key):
        rules = self.panel.read_rules[key[1]]
        survivors = self.candidates[key]
        ranked_scores = all(score is not None for _, score, _ in survivors)
        if ranked_scores:
            survivors.sort(key=lambda pair: (-pair[1], pair[0].name))
        values = []
        for segment, score, batched in survivors:
            # The relative cutoff starts at the first length-qualified hit.
            if ranked_scores and values and score < rules.relative_score * values[0].score:
                break
            hit = self._candidate_hit(segment, score, batched, rules.scoring)
            if hit is not None and hit.score >= rules.minimum_score and hit.stop - hit.start >= rules.minimum_length:
                values.append(hit)
                if ranked_scores and len(values) == rules.max_hits:
                    break
        if not values:
            if key[1] == "J" and not self.panel.preset.align_constant and not rules.floating_right:
                return self._short_terminal_joining_hits(rules, survivors)
            return ()
        best = max(hit.score for hit in values)
        return tuple(sorted((hit for hit in values if hit.score >= rules.relative_score * best),
                            key=lambda hit: (-hit.score, hit.segment.name))[:rules.max_hits])


class GermlinePanel:
    """Index human V, D, J and C references with zero-based CDR3 anchors."""

    @cached_property
    def seeded_export_validator(self):
        from .immune_seeded_alignment import SeededDnaJunctionValidator

        if self.seeded_validator is not None:
            return self.seeded_validator
        return SeededDnaJunctionValidator(self.segments.values())

    def __init__(self, path: Path, preset: Preset, *, anchor_screen: bool = False,
                 seeded_dna_validation: bool = False, seeded_dna_export: bool = False):
        self.reference = path
        self.preset = preset
        self.anchor_screen_enabled = anchor_screen
        self.seeded_dna_validation = seeded_dna_validation
        self.seeded_validator = None
        self.seeded_dna_export = seeded_dna_export or seeded_dna_validation
        self.by_chain = defaultdict(list)
        self.segments = {}
        self.read_rules = dict(zip("VDJC", preset.read_hits, strict=True))
        self.clone_rules = dict(zip("VDJC", preset.clone_hits, strict=True))
        references = {}
        for feature, segment in _reference_segments(path, preset):
            if (segment.chain not in _CHAINS or segment.kind not in {"V", "D", "J", "C"}
                    or not segment.sequence or set(segment.sequence) - set("ACGTN")):
                raise ValueError(f"Invalid immune reference segment: {segment.name}")
            if (segment.kind in {"V", "J"}
                    and (segment.anchor is None or not 0 <= segment.anchor <= len(segment.sequence) - 3)):
                raise ValueError(f"Missing or invalid CDR3 anchor: {segment.name}")
            if any(position < 0 or position > len(segment.sequence) for _, position in segment.points):
                raise ValueError(f"Out-of-bounds immune reference point: {segment.name}")
            if segment.kind == "V" and feature and feature != preset.variable_feature:
                continue
            if segment.kind == "C" and not preset.align_constant:
                continue
            key = segment.chain, segment.kind, segment.name
            previous = references.get(key)
            if previous is None or feature and not previous[0]:
                references[key] = feature, segment
            elif feature == previous[0] and segment != previous[1]:
                raise ValueError(f"Conflicting immune reference sequence: {segment.name}")
        for key, (_, segment) in references.items():
            self.segments[key] = segment
            self.by_chain[segment.chain, segment.kind].append(segment)
        if not any((chain, "V") in self.by_chain and (chain, "J") in self.by_chain for chain in _CHAINS):
            raise ValueError(f"No chain with both V and J segments in {path}")
        if seeded_dna_validation:
            from .immune_seeded_alignment import SeededDnaJunctionValidator

            self.seeded_validator = SeededDnaJunctionValidator(self.segments.values())
        joining_rule = self.read_rules["J"]
        self.short_joining_width = joining_rule.minimum_length - 1
        self.short_joining_words = set()
        self.overlapping_joining_seeds = defaultdict(list)
        if preset.align_constant and not joining_rule.floating_right and self.short_joining_width >= 3:
            width = self.short_joining_width
            for (chain, kind, _), segment in self.segments.items():
                if kind != "J":
                    continue
                first = max(1, segment.anchor + 3 - width)
                last = min(segment.anchor, len(segment.sequence) - width)
                self.short_joining_words.update(segment.sequence[start:start + width] for start in range(first, last + 1))
                if width == 14 and joining_rule.scoring == _READ_SCORING:
                    for size in range(9, width):
                        first = max(1, segment.anchor + 3 - size)
                        last = min(segment.anchor, len(segment.sequence) - size)
                        for start in range(first, last + 1):
                            bases = segment.sequence[start:start + size]
                            if "N" not in bases:
                                self.overlapping_joining_seeds[bases].append((chain, segment, start))
        self.seed_index = ReceptorSeedIndex(
            (segment for segment in self.segments.values() if segment.kind in {"V", "J"}),
            self.read_rules, preset.extend_tcr,
        )
        self.anchor_screen = AnchorScoreScreen.create(
            self.seed_index.segments, self.read_rules, preset.extend_tcr, project_j=True,
        ) if anchor_screen else None
        self.batch_scores = BatchReadScores(
            self.seed_index.segments, self.read_rules,
            compact=preset.align_constant or self.anchor_screen is not None,
            surviving_endpoints_only=True,
        )
        self._anchor_candidates = None
        if self.anchor_screen is not None:
            self._anchor_candidates = lru_cache(maxsize=512)(self._screen_read)
            self._paired_flags = lru_cache(maxsize=512)(self._screen_pair)
            self._purpose_read_groups = lru_cache(maxsize=512)(self._scope_read_groups)
            self._scoped_scores = lru_cache(maxsize=512)(self._score_groups)
        self.hits = lru_cache(maxsize=512)(self._hits)
        self.read_groups = lru_cache(maxsize=512)(self._read_groups)

    def _eligible_read_segments(self, sequence):
        candidates = self.seed_index.mapper_candidates(sequence)
        return self.seed_index.eligible_candidates(sequence, candidates)

    def _screen_read(self, sequence):
        candidates = self._eligible_read_segments(sequence)
        return candidates, self.anchor_screen.j_flags(sequence, candidates)

    def _screen_pair(self, sequence):
        candidates, j_flags = self._anchor_candidates(sequence)
        return self.anchor_screen.scope_flags(sequence, candidates, j_flags, paired=True)

    def _can_pair(self, sequence):
        return self._anchor_candidates is None or bool(self._paired_flags(sequence))

    def _scope_read_groups(self, sequence, paired):
        eligible, j_flags = self._anchor_candidates(sequence)
        flags = (self._paired_flags(sequence) if paired else
                 self.anchor_screen.scope_flags(sequence, eligible, j_flags, paired=False))
        # Unanchored alleles in a surviving group still affect its relative
        # threshold, top-hit count and extension tie handling.
        scoped = eligible & self.anchor_screen.candidate_mask(flags)
        return self._scoped_scores(sequence, scoped, False, eligible)

    def _groups_for(self, sequence, paired):
        if getattr(self, "_anchor_candidates", None) is None:
            return self.read_groups(sequence)
        return self._purpose_read_groups(sequence, paired)

    def _hits(self, sequence):
        hits = defaultdict(list)
        groups = self._read_groups(sequence, detailed=True)
        for key in groups.candidates:
            if group := groups.get(key):
                hits[key] = list(group)
        return hits

    def _read_groups(self, sequence, detailed=False):
        eligible = self._eligible_read_segments(sequence)
        if self.anchor_screen is not None and not detailed and not self.anchor_screen.flags(sequence, eligible):
            eligible = 0
        return self._score_groups(sequence, eligible, detailed)

    def _score_groups(self, sequence, eligible, detailed, full_candidates=None):
        groups = defaultdict(list)
        if not eligible:
            return _ReadGroups(self, sequence, groups, detailed)
        batch_scores, eligible = self.batch_scores.scores(sequence, eligible, full_candidates=full_candidates)
        if not eligible:
            return _ReadGroups(self, sequence, groups, detailed)
        score_filter = None
        scores = {}
        for segment in self.seed_index.iter_segments(eligible):
            rules = self.read_rules[segment.kind]
            score = self.batch_scores.score(batch_scores, segment.sequence, rules.scoring)
            batched = score is not None
            if batched:
                keep = True
            else:
                if score_filter is None:
                    score_filter = ReadScoreFilter(sequence)
                key = segment.sequence, rules.scoring, rules.minimum_score
                if key not in scores:
                    scores[key] = score_filter.screen(segment.sequence, rules.scoring, rules.minimum_score)
                keep, score = scores[key]
            if keep:
                groups[segment.chain, segment.kind].append((segment, score, batched))
        return _ReadGroups(self, sequence, groups, detailed, batch_scores)

    def _optional_calls(self, sequence, chain, left, right, rna):
        calls = {"V": left, "J": right}
        optional_regions = [("D", sequence[left.stop:right.start])]
        if rna:
            optional_regions.append(("C", sequence[right.stop:]))
        for kind, span in optional_regions:
            rules = self.read_rules[kind]
            if len(span) < rules.minimum_length or len(span) * rules.scoring[0] < rules.minimum_score:
                continue
            fits = (_align(span, segment, scoring=rules.scoring) for segment in self.by_chain.get((chain, kind), ()))
            hit = min((hit for hit in fits if hit is not None and hit.score >= rules.minimum_score
                       and hit.stop - hit.start >= rules.minimum_length),
                      key=lambda fit: (-fit.score, fit.segment.name), default=None)
            if hit is not None:
                calls[kind] = hit
        return calls

    def _junction_candidates(self, read, overlaps, projected, short_terminal_j=False):
        for oriented in dict.fromkeys((read, read.reverse())):
            sequence = oriented.sequence
            if not self._can_pair(sequence):
                continue
            groups = self._groups_for(sequence, paired=True)
            for chain in sorted(_CHAINS):
                left_key, right_key = (chain, "V"), (chain, "J")
                if left_key not in groups.candidates or right_key not in groups.candidates:
                    continue
                right_hits = None
                for left in groups.get(left_key):
                    if left.anchor is None:
                        continue
                    if right_hits is None:
                        right_hits = groups.get(right_key)
                        if not right_hits and short_terminal_j:
                            right_hits = groups._short_terminal_joining_hits(
                                self.read_rules["J"], groups.candidates[right_key])
                    for right in right_hits:
                        inferred = right.anchor is None
                        if inferred:
                            if right.segment.anchor is None:
                                continue
                            missing = right.ref_start - right.segment.anchor
                            if not 0 < missing <= 3 or right.start < missing:
                                continue
                            # Project the unaligned part of the anchor codon
                            # onto bases already present immediately before J.
                            right = replace(right, anchor=right.start - missing)
                        stop = right.anchor + 3
                        if (stop > len(sequence) or not self.preset.min_clone_length <= stop - left.anchor <= 300
                                or left.start >= right.start):
                            continue
                        candidate = chain, oriented, left, right
                        if inferred:
                            projected.append(candidate)
                        elif left.stop - right.start <= self.preset.vj_overlap_window:
                            yield candidate
                        else:
                            overlaps.append(candidate)

    def _reconcile_vj_boundaries(self, overlaps):
        rules = self.read_rules["V"]
        for chain, oriented, left, right in overlaps:
            stop = right.start + self.preset.vj_overlap_window
            if stop < left.anchor + 3:
                continue
            # Re-align V up to the independently supported J boundary.
            hit = _align(oriented.sequence[:stop], left.segment, scoring=rules.scoring)
            if (hit is not None and hit.anchor == left.anchor and hit.start < right.start
                    and hit.score >= rules.minimum_score and hit.stop - hit.start >= rules.minimum_length):
                yield chain, oriented, hit, right

    def _select_junction(self, candidates, rna):
        proposal = None
        best_rank = None
        ambiguous = False
        for chain, oriented, left, right in candidates:
            sequence = oriented.sequence
            cdr3 = sequence[left.anchor:right.anchor + 3]
            calls = self._optional_calls(sequence, chain, left, right, rna)
            score = left.score + right.score + sum(
                calls[kind].score for kind in self.preset.include_optional_scores if kind in calls
            )
            if score < self.preset.minimum_alignment_score:
                continue
            rank = score, min(left.score, right.score)
            if best_rank is None or rank > best_rank:
                best_rank = rank
                proposal = chain, cdr3, oriented, left, right, calls
                ambiguous = False
            elif rank == best_rank:
                if (chain, cdr3) != proposal[:2]:
                    ambiguous = True
                elif (left.segment.name, right.segment.name) < (proposal[3].segment.name,
                                                               proposal[4].segment.name):
                    proposal = chain, cdr3, oriented, left, right, calls
        if proposal is None or ambiguous:
            return None, ambiguous
        chain, cdr3, oriented, left, right, calls = proposal
        return Junction(chain, Read(cdr3, oriented.quality[left.anchor:right.anchor + 3]), best_rank, calls,
                        (left.stop - left.anchor, right.start - left.anchor), oriented, left.anchor), False

    def _short_terminal_rna_alternative(self, junction):
        """Allow a terminal short J candidate after a verified endpoint rescore."""
        rules = self.read_rules["J"]
        target = junction.target
        incumbent = junction.calls["J"]
        if (target is None or rules != _READ_HITS[2] or incumbent.stop != len(target.sequence) - 1
                or incumbent.ref_stop >= len(incumbent.segment.sequence)):
            return junction
        variable = junction.calls["V"]
        start = max(0, variable.stop - self.preset.vj_overlap_window)
        span = target.sequence[start:]
        alternatives = {}
        for segment in self.by_chain.get((junction.chain, "J"), ()):
            hit = _align(span, segment, scoring=rules.scoring, terminal=True)
            if (hit is not None and hit.anchor is not None and hit.anchor + start == incumbent.anchor
                    and hit.stop == len(span) and hit.score >= rules.minimum_score):
                alternatives[segment.name] = replace(
                    hit, start=hit.start + start, stop=hit.stop + start, anchor=incumbent.anchor,
                    positions=tuple((ref, query + start) for ref, query in hit.positions),
                )
        terminal_incumbent = alternatives.get(incumbent.segment.name)
        if (terminal_incumbent is None or terminal_incumbent.start != incumbent.start
                or terminal_incumbent.ref_start != incumbent.ref_start
                or terminal_incumbent.positions[:len(incumbent.positions)] != incumbent.positions):
            return junction

        from .immune_seeded_alignment import _absolute_steps, float32, seeded_terminal_joining

        terminal_j = self.by_chain.get((junction.chain, "J"), ())
        threshold = max(60, terminal_incumbent.score * float32(0.97))
        candidates = []
        for segment, seeded in seeded_terminal_joining(terminal_j, target.sequence, start):
            hit = alternatives.get(segment.name)
            if (hit is None or hit.score < threshold or variable.stop > hit.start
                    or (hit.ref_start, hit.ref_stop, hit.start, hit.stop, hit.score)
                    != (seeded.r0, seeded.r1, seeded.q0, seeded.q1, seeded.score)):
                continue
            path = tuple((ref, query) for ref, query, _ in _absolute_steps(seeded))
            if hit.positions == (*path, (seeded.r1, seeded.q1)):
                candidates.append((junction.chain, target, variable, hit))
        candidate, _ = self._select_junction(candidates, rna=True)
        if candidate is not None and candidate.key == junction.key and candidate.rank > junction.rank:
            return candidate
        return junction

    def junction(self, read: Read, *, rna: bool, short_terminal_j=False):
        """Find a supported V/J junction and assign optional D/C hits."""
        overlaps = []
        projected = []
        result, ambiguous = self._select_junction(self._junction_candidates(read, overlaps, projected, short_terminal_j), rna)
        if rna and result is not None and overlaps:
            start = result.target_offset
            stop = start + len(result.read.sequence)
            # Compare chain assignments only for the same observed junction.
            rivals = (
                (chain, oriented, left, right) for chain, oriented, left, right in overlaps
                if chain != result.chain and oriented == result.target
                and left.anchor == start and right.anchor + 3 == stop
                and left.score > result.calls["V"].score and right.score > result.calls["J"].score
            )
            stronger = (
                rival for rival in self._reconcile_vj_boundaries(rivals)
                if rival[2].score > result.calls["V"].score
            )
            alternative, _ = self._select_junction(stronger, rna)
            if alternative is not None and alternative.rank > result.rank:
                return alternative
        if result is None and not ambiguous and overlaps:
            result, ambiguous = self._select_junction(self._reconcile_vj_boundaries(overlaps), rna)
        if result is None and not ambiguous and projected:
            bounded = [hit for hit in projected if hit[2].stop - hit[3].start <= self.preset.vj_overlap_window]
            result, ambiguous = self._select_junction(bounded, rna)
            if result is None and not ambiguous and len(bounded) < len(projected):
                remaining = (hit for hit in projected if hit[2].stop - hit[3].start > self.preset.vj_overlap_window)
                result, _ = self._select_junction(self._reconcile_vj_boundaries(remaining), rna)
        if rna and result is not None:
            return self._short_terminal_rna_alternative(result)
        return result

    def partial(self, reads: tuple[Read, ...]):
        pending = []
        for read in reads:
            for oriented in dict.fromkeys((read, read.reverse())):
                groups = self._groups_for(oriented.sequence, paired=False)
                for key in groups.candidates:
                    pending.append((groups.bound(key), len(pending), groups, key, oriented))
        choices = []
        best = -1
        for bound, order, groups, key, oriented in sorted(pending, key=lambda row: -row[0]):
            if bound < best:
                break
            for index, hit in enumerate(groups.get(key)):
                if hit.score < best:
                    break
                if hit.anchor is None:
                    continue
                if key[1] == "V" and len(oriented.sequence) - hit.stop >= _MIN_N_OVERLAP:
                    piece = Read(oriented.sequence[hit.anchor:], oriented.quality[hit.anchor:])
                    partial = Partial(piece, hit, hit.stop - hit.anchor, oriented)
                elif key[1] == "J" and hit.start >= _MIN_N_OVERLAP and hit.anchor + 3 <= len(oriented.sequence):
                    stop = hit.anchor + 3
                    piece = Read(oriented.sequence[:stop], oriented.quality[:stop])
                    partial = Partial(piece, hit, hit.start, oriented)
                else:
                    continue
                if hit.score > best:
                    best = hit.score
                    choices.clear()
                choices.append((partial, order, index))
        if not choices:
            return None
        hit, _, _ = min(choices, key=lambda item: (item[0].hit.segment.name, item[0].read.sequence, item[1], item[2]))
        identity = hit.hit.segment.chain, hit.hit.segment.kind, hit.read.sequence
        if any((part.hit.segment.chain, part.hit.segment.kind, part.read.sequence) != identity
               for part, _, _ in choices):
            return None
        return hit

    def extend_tcr(self, reads: tuple[Read, ...], *, rna: bool):
        """Complete a missing conserved CDR3 edge when its germline is unambiguous."""
        extensions = {}
        for read in reads:
            for oriented in dict.fromkeys((read, read.reverse())):
                if not self._can_pair(oriented.sequence):
                    continue
                groups = self._groups_for(oriented.sequence, paired=True)
                for chain in ("TRA", "TRB", "TRD", "TRG"):
                    left_key, right_key = (chain, "V"), (chain, "J")
                    if (left_key not in groups.candidates or right_key not in groups.candidates
                            or groups.bound(left_key) < self.preset.minimum_extend_v_score
                            or groups.bound(right_key) < self.preset.minimum_extend_j_score):
                        continue
                    left = [hit for hit in groups.get(left_key) if hit.score >= self.preset.minimum_extend_v_score]
                    if not left:
                        continue
                    prefix = self._anchor_extension(left, oriented, before=True)
                    if prefix is None:
                        continue
                    right = [hit for hit in groups.get(right_key) if hit.score >= self.preset.minimum_extend_j_score]
                    if not right:
                        continue
                    suffix = self._anchor_extension(right, oriented, before=False)
                    if suffix is None or not (prefix or suffix):
                        continue
                    quality = (self.preset.extension_quality,)
                    target = Read(prefix + oriented.sequence + suffix,
                                  quality * len(prefix) + oriented.quality + quality * len(suffix))
                    junction = self.junction(target, rna=rna)
                    if junction is not None and junction.chain == chain:
                        if suffix:
                            chosen = junction.calls["J"].segment.name
                            observed = next((hit for hit in right if hit.segment.name == chosen), None)
                            if observed is not None:
                                junction.imputed_joining_score = chosen, observed.score
                        previous = extensions.get(junction.key)
                        if previous is None or junction.rank > previous.rank:
                            extensions[junction.key] = junction
        return next(iter(extensions.values())) if len(extensions) == 1 else None

    @staticmethod
    def _anchor_extension(hits, read, *, before):
        score = max(hit.score for hit in hits)
        alternatives = set()
        for hit in hits:
            if hit.score != score:
                continue
            anchor = hit.segment.anchor
            if before and hit.anchor is not None:
                alternatives.add("")
            elif not before and hit.anchor is not None and hit.anchor + 3 <= len(read.sequence):
                alternatives.add("")
            elif before and hit.start == 0 and 0 < hit.ref_start - anchor <= 7:
                alternatives.add(hit.segment.sequence[anchor:hit.ref_start])
            elif not before and hit.stop == len(read.sequence) and hit.ref_stop < anchor + 3:
                alternatives.add(hit.segment.sequence[hit.ref_stop:anchor + 3])
            else:
                return None
        return next(iter(alternatives)) if len(alternatives) == 1 else None


def _merge_reads(left: Read, right: Read, overlap: int, *, sum_equal=False, max_quality=93,
                 zero_wildcard_quality=False) -> Read:
    sequence, quality = [], []
    for a, b, qa, qb in zip(left.sequence[-overlap:], right.sequence[:overlap],
                            left.quality[-overlap:], right.quality[:overlap], strict=True):
        if zero_wildcard_quality:
            # The FASTQ reader's replacement base has zero Phred. Its arbitrary
            # identity does not change a confident observation on the other mate.
            if a == "N":
                qa = 0
            if b == "N":
                qb = 0
        if a == b:
            sequence.append(a)
            quality.append(min(max_quality, qa + qb if sum_equal else max(qa, qb)))
        elif qa == qb:
            sequence.append("N")
            quality.append(0)
        else:
            sequence.append(a if qa > qb else b)
            quality.append(min(max_quality, abs(qa - qb)))
    return Read(left.sequence[:-overlap] + "".join(sequence) + right.sequence[overlap:],
                left.quality[:-overlap] + tuple(quality) + right.quality[overlap:])


def _mate_overlap_length(first, second, first_quality, second_quality, unknown, minimum_overlap,
                         minimum_match_quality, minimum_identity):
    distinct = set()
    for offset in range(len(first) - 1, -1, -1):
        distinct.add(first[offset])
        if len(distinct) == 3:
            minimum_overlap = max(minimum_overlap, len(first) - offset)
            break
    else:
        return 0

    max_possible_quality = min(max(first_quality) if len(first_quality) else 0,
                               max(second_quality) if len(second_quality) else 0)
    best = -1, 0, 0
    for length in range(min(len(first), len(second)), minimum_overlap - 1, -1):
        if length * max_possible_quality < max(best[0], minimum_match_quality):
            break
        offset = len(first) - length
        matched = total = 0
        for i in range(length):
            base = first[offset + i]
            weight = min(first_quality[offset + i], second_quality[i])
            total += weight
            if base == second[i] and base != unknown:
                matched += weight
        if matched >= minimum_match_quality and matched >= minimum_identity * total:
            rank = matched, matched - total, length
            if rank > best:
                best = rank
    return best[2]


_compiled_mate_overlap = njit(cache=True, nogil=True)(_mate_overlap_length) if njit is not None else None


def _merge_mates(first: Read, second: Read, preset: Preset) -> Read | None:
    if len(first.sequence) != len(first.quality) or len(second.sequence) != len(second.quality):
        raise ValueError("MiXCR mate sequences and qualities must have matching lengths")
    reverse = second.reverse()
    settings = preset.minimum_mate_overlap, preset.minimum_mate_match_quality, preset.minimum_mate_identity
    if _compiled_mate_overlap is not None and first.sequence.isascii() and reverse.sequence.isascii():
        length = _compiled_mate_overlap(first.sequence.encode("ascii"), reverse.sequence.encode("ascii"),
                                        np.asarray(first.quality, dtype=np.int64),
                                        np.asarray(reverse.quality, dtype=np.int64), ord("N"), *settings)
    else:
        length = _mate_overlap_length(first.sequence, reverse.sequence, first.quality, reverse.quality, "N", *settings)
    if not length:
        return None
    merged = _merge_reads(first, reverse, length, max_quality=preset.max_mate_quality,
                          zero_wildcard_quality=preset.replace_wildcards)
    # Only the two outer read tips map unambiguously to the pre-trim insert.
    if not first.trimmed_tips[1] and not reverse.trimmed_tips[0]:
        return replace(merged, trimmed_tips=(first.trimmed_tips[0], reverse.trimmed_tips[1]))
    return merged


def _partial_overlaps(partials: list[Partial], panel: GermlinePanel, *, min_n_overlap: int = _MIN_N_OVERLAP,
                      min_n_share: float = 0,
                      rounds: int = 1, minimum_overlap: int = _MIN_OVERLAP, seed_length: int = _MIN_OVERLAP,
                      identity: float = 1, max_quality: int = 45):
    for _ in range(rounds):
        if not partials:
            break
        recovered, partials = _assemble_partial_round(partials, panel, min_n_overlap, min_n_share,
                                                     minimum_overlap, seed_length, identity, max_quality)
        yield from recovered
        if not recovered:
            break


def _assemble_partial_round(partials, panel, min_n_overlap, min_n_share, minimum_overlap, seed_length, identity,
                            max_quality):
    @lru_cache(maxsize=8192)
    def align_target(sequence):
        # V/J placement uses the bases. Read qualities are restored from each
        # actual merged fragment before it contributes to a clone.
        return panel.junction(Read(sequence, (40,) * len(sequence)), rna=panel.preset.align_constant)

    right_index = defaultdict(list)
    for index, part in enumerate(partials):
        if part.hit.segment.kind == "J":
            right_index[part.hit.segment.chain, part.read.sequence[:seed_length]].append(index)
    used = set()
    recovered = []
    for left_index, left in enumerate(partials):
        if left.hit.segment.kind != "V":
            continue
        left_length = len(left.read.sequence)
        candidates = []
        for offset in range(left_length - max(seed_length, minimum_overlap) + 1):
            seed = left.read.sequence[offset:offset + seed_length]
            if "N" in seed:
                continue
            overlap = left_length - offset
            for right_index_value in right_index.get((left.hit.segment.chain, seed), ()):
                if right_index_value in used:
                    continue
                right = partials[right_index_value]
                if overlap >= len(right.read.sequence):
                    continue
                shared_n_start = max(left.template_edge, offset)
                shared_n_stop = min(left_length, offset + right.template_edge)
                novel = left.read.sequence[shared_n_start:shared_n_stop]
                if (shared_n_stop - shared_n_start < min_n_overlap
                        or len(novel) < min_n_share * overlap or len(set(novel)) < 3 or "N" in novel):
                    continue
                matches = sum(a == b and a != "N" for a, b in
                              zip(left.read.sequence[offset:], right.read.sequence[:overlap], strict=True))
                if matches < identity * overlap:
                    continue
                merged = _merge_reads(left.read, right.read, overlap, sum_equal=True, max_quality=max_quality)
                if not 12 <= len(merged.sequence) <= 300:
                    continue
                rank = (overlap, min(left.hit.score, right.hit.score))
                candidates.append((rank, merged, right_index_value))
        best = None
        for rank, merged, index in sorted(candidates, key=lambda item: (item[0], -item[2]), reverse=True):
            if best is not None:
                if rank != best_rank:
                    break
                if merged.sequence == best.read.sequence:
                    continue
            right = partials[index]
            left_target, right_target = left.target or left.read, right.target or right.read
            prefix = len(left_target.sequence) - len(left.read.sequence)
            suffix = len(right.read.sequence)
            target = Read(left_target.sequence[:prefix] + merged.sequence + right_target.sequence[suffix:],
                          (*left_target.quality[:prefix], *merged.quality, *right_target.quality[suffix:]))
            # Independent half-read hits can overlap without supporting a joint V/J alignment.
            aligned = align_target(target.sequence)
            if aligned is None or aligned.key != (left.hit.segment.chain, merged.sequence):
                continue
            if best is not None:
                best = None
                break
            best, best_rank, best_index, best_target = aligned, rank, index, target
        if best is None:
            continue
        oriented = best_target if best.target.sequence == best_target.sequence else best_target.reverse()
        start = best.target_offset
        qualities = oriented.quality[start:start + len(best.read.sequence)]
        used.add(best_index)
        used.add(left_index)
        recovered.append(replace(best, read=Read(best.read.sequence, qualities), target=oriented,
                                 calls=best.calls.copy()))
    return recovered, [part for index, part in enumerate(partials) if index not in used]


def _record_read(record, preset: Preset) -> Read:
    quality = (tuple(ord(value) - 33 for value in record.quality) if record.quality is not None
               else (40,) * len(record.sequence))
    sequence = "".join(base if base in _BASES else "N" for base in record.sequence.upper())
    start, stop = read_quality_island(quality, preset.trim_quality, preset.trim_window)
    return Read(sequence[start:stop], quality[start:stop], (sequence[:start], sequence[stop:]))


def _low_quality_positions(read: Read, threshold: int) -> tuple[int, ...]:
    return tuple(i for i, (base, score) in enumerate(zip(read.sequence, read.quality, strict=True))
                 if base not in _BASES or score < threshold)


def _accept_or_defer(junction, counts, deferred, quality_threshold, max_bad_fraction):
    bad = _low_quality_positions(junction.read, quality_threshold)
    if not bad:
        counts[junction.chain].setdefault(junction.read.sequence, Clone()).add(junction)
    elif len(bad) <= max_bad_fraction * len(junction.read.sequence):
        deferred.append((junction, bad))


@lru_cache(maxsize=256)
def _mapping_neighborhood_limits(bad_positions: int, variant_budget: int) -> tuple[int, int]:
    """Find the largest substitution radius whose total neighborhood fits the budget."""
    size = 1
    for edits in range(1, bad_positions + 1):
        expanded = size + comb(bad_positions, edits) * 3 ** edits
        if expanded > variant_budget:
            return edits - 1, size
        size = expanded
    return bad_positions, size


def _mapping_neighbors(sequence, bad, clones, radius, neighborhood_size):
    # Bound the extra alternatives when an ambiguous base can change to any nucleotide.
    largest_neighborhood = neighborhood_size * 2 ** min(radius, sequence.count("N"))
    if largest_neighborhood <= len(clones):
        for distance in range(1, radius + 1):
            for positions in combinations(bad, distance):
                alternatives = [tuple(base for base in _BASES if base != sequence[i]) for i in positions]
                for bases in product(*alternatives):
                    changed = list(sequence)
                    for i, base in zip(positions, bases, strict=True):
                        changed[i] = base
                    candidate = "".join(changed)
                    if candidate in clones:
                        yield distance, candidate
        return
    allowed = frozenset(bad)
    for candidate in clones:
        if len(candidate) != len(sequence):
            continue
        changes = tuple(i for i, (a, b) in enumerate(zip(sequence, candidate, strict=True)) if a != b)
        if 0 < len(changes) <= radius and allowed.issuperset(changes):
            yield len(changes), candidate


def _rescue_low_quality(deferred, counts, mapping_variant_budget):
    abundance = {chain: {sequence: clone.count for sequence, clone in clones.items()}
                 for chain, clones in counts.items()}
    for junction, bad in deferred:
        clones = counts.get(junction.chain, {})
        sequence = junction.read.sequence
        if sequence in clones:
            clones[sequence].add(junction, mapped=True)
            continue
        radius, size = _mapping_neighborhood_limits(len(bad), mapping_variant_budget)
        if not radius or not clones:
            continue
        choices = [((distance, -abundance[junction.chain][candidate]), candidate)
                   for distance, candidate in _mapping_neighbors(sequence, bad, clones, radius, size)
                   if _compatible(junction.calls, clones[candidate])]
        if choices:
            best_rank = min(rank for rank, _ in choices)
            best = [candidate for rank, candidate in choices if rank == best_rank]
            if len(best) == 1:
                clones[best[0]].add(junction, corrected_cdr3=best[0], mapped=True)


def _compatible(calls, clone):
    for kind in ("V", "J"):
        if kind in calls and clone.genes.get(kind):
            name = calls[kind].segment.name.partition("*")[0]
            if not any(other.partition("*")[0] == name for other, _ in clone.genes[kind]):
                return False
    return True


class _EditIndex:
    """Use three disjoint blocks to find all candidates with at most two edits."""

    def __init__(self, sequences):
        self.blocks = {}
        self.index = defaultdict(set)
        for size in {len(sequence) for sequence in sequences}:
            thirds = 0, size // 3, 2 * size // 3, size
            self.blocks[size] = tuple(zip(thirds[:-1], thirds[1:], strict=True))
        for sequence in sequences:
            for size in range(len(sequence) - 2, len(sequence) + 3):
                for i, (lo, hi) in enumerate(self.blocks.get(size, ())):
                    for offset in range(max(0, lo - 2), min(len(sequence) - (hi - lo), lo + 2) + 1):
                        self.index[size, i, sequence[offset:offset + hi - lo]].add(sequence)

    def neighbors(self, sequence):
        return set().union(*(self.index.get((len(sequence), i, sequence[lo:hi]), ())
                             for i, (lo, hi) in enumerate(self.blocks.get(len(sequence), ()))))


def _clustering_edit_paths(parent, child, quality, n_region, *, n_mutations, substitution_rate, indel_rate):
    """Return error probabilities keyed by edit count and non-template edit count."""
    n_lo, n_hi = n_region
    length = len(parent)
    previous = {}
    for i in range(length + 1):
        current = {}
        for j in range(max(0, i - 2), min(len(child), i + 2) + 1):
            if not i and not j:
                current[0] = {(0, 0): 1.0}
                continue
            sources = []
            if i and j and j - 1 in previous:
                if parent[i - 1] == child[j - 1]:
                    sources.append((previous[j - 1], 0, False, 1.0))
                else:
                    probability = max(substitution_rate, 10 ** (-quality[i - 1] / 10))
                    sources.append((previous[j - 1], 1, n_lo <= i - 1 < n_hi, probability))
            if i and j in previous:
                probability = max(indel_rate, 10 ** (-quality[i - 1] / 10))
                sources.append((previous[j], 1, n_lo <= i - 1 < n_hi, probability))
            if j - 1 in current:
                probability = max(indel_rate, 10 ** (-quality[min(i, length - 1)] / 10))
                sources.append((current[j - 1], 1, n_lo <= i < n_hi, probability))
            options = {}
            for states, edit, novel, probability in sources:
                for (errors, n_errors), old in states.items():
                    key = errors + edit, n_errors + novel
                    if key[0] <= 2 and key[1] <= n_mutations:
                        options[key] = max(options.get(key, 0), old * probability)
            if options:
                current[j] = options
        previous = current
    return previous.get(len(child), {})


def _error_probability(parent, child, quality, n_region, *, n_mutations=1, substitution_rate=0.002,
                       indel_rate=0.0002) -> float | None:
    paths = _clustering_edit_paths(parent, child, quality, n_region, n_mutations=n_mutations,
                                  substitution_rate=substitution_rate, indel_rate=indel_rate)
    return max(paths.values(), default=None)


def _cluster_corrections(clones, preset, *, merge_counts: bool):
    """Use edit neighbors, relative abundance, and base errors to remove small satellites."""
    ranked = sorted(clones, key=lambda sequence: (-clones[sequence].count, sequence))
    index = _EditIndex(ranked)
    parents = {}
    depth = {}
    for child in ranked:
        tail = clones[child]
        choices = []
        for parent in index.neighbors(child):
            head = clones[parent]
            if head.count <= tail.count or depth.get(parent, 0) >= preset.cluster_depth:
                continue
            compatible = True
            for kind in ("V", "J"):
                a = {name.partition("*")[0] for name, _ in head.genes.get(kind, ())}
                b = {name.partition("*")[0] for name, _ in tail.genes.get(kind, ())}
                if a and b and not a.intersection(b):
                    compatible = False
                    break
            if not compatible:
                continue
            region = head.n_regions.most_common(1)[0][0]
            paths = _clustering_edit_paths(parent, child, head.quality, region, n_mutations=preset.cluster_n_mutations,
                                           substitution_rate=preset.cluster_substitution_rate,
                                           indel_rate=preset.cluster_indel_rate)
            if not paths:
                continue
            if preset.cluster_mutation_probability is None:
                evidence = binom.sf(tail.count - 1, head.count, max(paths.values()))
                minimum = preset.cluster_correction_power
            else:
                mutations = min(edits for edits, _ in paths)
                templated_rna_indel = preset.align_constant and mutations == 1 and (1, 1) not in paths
                if len(parent) != len(child) and (mutations == 2 or templated_rna_indel):
                    # A length-changing satellite needs enough read-level
                    # indel evidence even when the relative size test passes.
                    tail_probability = binom.sf(tail.count - 1, head.count, max(paths.values()))
                    if tail_probability < preset.cluster_correction_power:
                        continue
                evidence = head.count * (len(parent) * preset.cluster_mutation_probability) ** mutations
                minimum = tail.count
            if evidence >= minimum:
                choices.append((-evidence, -head.count, parent))
        if choices:
            parent = min(choices)[2]
            parents[child] = parent
            depth[child] = depth.get(parent, 0) + 1
    for child in reversed(ranked):
        if child in parents:
            if merge_counts:
                clones[parents[child]].merge(clones[child])
            del clones[child]


def _mate_supported_variable(panel: GermlinePanel, junction: Junction, source: Read, mate: Read) -> Hit:
    first = junction.calls["V"]
    hits = panel._groups_for(junction.target.sequence, paired=True).get((junction.chain, "V"))
    geometry = first.score, first.start, first.stop, first.anchor
    tied = [hit for hit in hits if (hit.score, hit.start, hit.stop, hit.anchor) == geometry]
    if len(tied) < 2:
        return first
    partner = mate.reverse() if junction.target == source else mate
    rules = panel.read_rules["V"]
    best_score = 0
    best = None
    ambiguous = False
    for hit in tied:
        aligned = _align(partner.sequence, hit.segment, scoring=rules.scoring)
        # Count only independent upstream evidence in the paired orientation.
        if (aligned is None or aligned.score < rules.minimum_score
                or aligned.stop - aligned.start < rules.minimum_length or aligned.ref_stop > hit.ref_start):
            continue
        if aligned.score > best_score:
            best_score, best, ambiguous = aligned.score, hit, False
        elif aligned.score == best_score:
            ambiguous = True
    return first if best is None or ambiguous else best


def _dna_mate_variable(panel: GermlinePanel, junction: Junction, source: Read, mate: Read) -> Hit:
    """Use disjoint V alignments on both mates for the same TCR junction."""
    primary = junction.calls["V"]
    if primary.start != 0:
        return primary
    group = panel._groups_for(junction.target.sequence, paired=True)
    boundary = junction.calls["J"].start + panel.preset.vj_overlap_window
    candidates = [hit for hit in group.get((junction.chain, "V"))
                  if hit.start == primary.start and hit.anchor == primary.anchor and hit.stop <= boundary]
    if len(candidates) < 2:
        return primary

    partner = mate.reverse() if junction.target == source else mate
    rule = panel.read_rules["V"]
    primary_score = primary.score
    qualifying = []
    for hit in candidates:
        upstream = _align(partner.sequence, hit.segment, scoring=rule.scoring)
        if (upstream is None or upstream.score < rule.minimum_score
                or upstream.stop - upstream.start < rule.minimum_length or upstream.ref_stop >= hit.ref_start):
            continue
        score = hit.score + upstream.score
        if hit.segment == primary.segment:
            primary_score = score
        elif upstream.start == 0 and upstream.stop == len(partner.sequence):
            qualifying.append((score, hit))
    if not qualifying:
        return primary
    strongest = max(score for score, _ in qualifying)
    if strongest <= primary_score:
        return primary
    winners = [hit for score, hit in qualifying if score == strongest]
    return winners[0] if len(winners) == 1 else primary


def _reference_supported_overlap(left, right, left_length):
    projections = tuple(
        {ref: query for (ref, query), (next_ref, next_query) in pairwise(hit.positions)
         if next_ref == ref + 1 and next_query == query + 1}
        for hit in (left, right)
    )
    shared = projections[0].keys() & projections[1].keys()
    offsets = {projections[0][ref] - projections[1][ref] for ref in shared}
    if len(offsets) != 1:
        return 0
    offset, = offsets
    overlap = left_length - offset
    return overlap if 0 < overlap <= len(shared) else 0


def _joining_supported_overlap(panel, junction, source, mate):
    target = junction.target
    if target is None or "C" in junction.calls:
        return None
    # The mate must extend the oriented read downstream across the same J gene.
    partner = mate.reverse() if target == source else mate
    segment = junction.calls["J"].segment
    rules = panel.read_rules["J"]
    left = _align(target.sequence, segment, scoring=rules.scoring)
    right = _align(partner.sequence, segment, scoring=rules.scoring)
    if (left is None or right is None or left.stop != len(target.sequence) or right.start != 0
            or right.ref_stop <= left.ref_stop or right.score < rules.minimum_score
            or right.stop - right.start < rules.minimum_length):
        return None

    overlap = _reference_supported_overlap(left, right, len(target.sequence))
    if not 0 < overlap < min(panel.preset.minimum_mate_overlap, len(partner.sequence)):
        return None
    overlap_sequence = target.sequence[-overlap:]
    if overlap_sequence != partner.sequence[:overlap] or "N" in overlap_sequence or len(set(overlap_sequence)) < 3:
        return None
    quality = sum(min(a, b) for a, b in zip(target.quality[-overlap:], partner.quality[:overlap], strict=True))
    if quality < panel.preset.minimum_mate_match_quality:
        return None

    merged = _merge_reads(target, partner, overlap, max_quality=panel.preset.max_mate_quality)
    recovered = panel.junction(merged, rna=True)
    if (recovered is not None and recovered.key == junction.key and "C" in recovered.calls
            and all(recovered.calls[kind].segment.name == junction.calls[kind].segment.name for kind in "VJ")):
        return recovered
    return None


def _short_joining_mate_overlap(panel: GermlinePanel, reads: tuple[Read, Read]) -> Junction | None:
    """Join a short exact mate overlap independently anchored to the same J allele."""
    preset = panel.preset
    left, mate = reads
    right = mate.reverse()
    maximum = min(preset.minimum_mate_overlap - 1, len(left.sequence) - 1, len(right.sequence) - 1)
    candidates = {}
    for overlap in range(maximum, 3, -1):
        bases = left.sequence[-overlap:]
        if bases != right.sequence[:overlap] or len(set(bases)) < 3 or "N" in bases:
            continue
        if min((*left.quality[-overlap:], *right.quality[:overlap])) < preset.min_clone_quality:
            continue
        merged = _merge_reads(left, right, overlap, max_quality=preset.max_mate_quality)
        junction = panel.junction(merged, rna=True)
        if junction is None or not junction.chain.startswith("TR") or "C" not in junction.calls:
            continue
        upstream = left if junction.target == merged else right
        begin = len(upstream.sequence) - overlap
        end = begin + overlap
        if junction.calls["V"].stop > begin or junction.calls["J"].anchor < end:
            continue
        joining = junction.calls["J"].segment
        rule = panel.read_rules["J"]
        alignment = _align(junction.target.sequence, joining, scoring=rule.scoring)
        if alignment is None or alignment.stop - end < rule.minimum_length:
            continue
        positions = {query: ref for ref, query in alignment.positions if begin <= query < end}
        first = positions.get(begin)
        if first is None or any(positions.get(begin + i) != first + i for i in range(overlap)):
            continue
        if junction.target.sequence[begin:end] != joining.sequence[first:first + overlap]:
            continue
        previous = candidates.get(junction.key)
        if previous is None or junction.rank > previous.rank:
            candidates[junction.key] = junction
    return next(iter(candidates.values())) if len(candidates) == 1 else None


def _mate_supported_short_variable(panel, reads, chain):
    """Recover a read-edge V anchor corroborated by a disjoint upstream mate."""
    variable_key, joining_key = (chain, "V"), (chain, "J")
    rules = panel.read_rules["V"]
    candidates = []
    for first, second in (reads, reads[::-1]):
        for target, mate in ((first, second.reverse()), (first.reverse(), second)):
            joining = panel._groups_for(target.sequence, paired=False).get(joining_key)
            joining = [hit for hit in joining if hit.anchor is not None
                       and 12 <= hit.anchor + 3 <= min(300, len(target.sequence))]
            if not joining:
                continue
            for upstream in panel._groups_for(mate.sequence, paired=False).get(variable_key):
                if upstream.start != 0 or upstream.stop != len(mate.sequence) or upstream.score < 2 * rules.minimum_score:
                    continue
                variable = _align(target.sequence, upstream.segment, scoring=rules.scoring)
                if (variable is None or variable.anchor != 0 or variable.start != 0 or variable.edits
                        or not 10 <= variable.stop < rules.minimum_length or upstream.ref_stop >= variable.ref_start):
                    continue
                for right in joining:
                    if variable.stop - right.start <= panel.preset.vj_overlap_window:
                        candidates.append((chain, target, variable, right, mate))
    result, _ = panel._select_junction((item[:4] for item in candidates), False)
    if result is None:
        return None
    mates = {mate for _, target, variable, joining, mate in candidates if target == result.target
             and variable == result.calls["V"] and joining == result.calls["J"]}
    if len(mates) != 1:
        return None
    result.mate, = mates
    return result


def _recover_extended_mate(panel, reads, junction):
    """Retain a V-supported mate when the selected TCR junction needed J imputation."""
    target = junction.target
    if target is None or junction.imputed_joining_score is None:
        return junction
    matches = []
    for first, second in (reads, reads[::-1]):
        for observed, upstream in ((first, second.reverse()), (first.reverse(), second)):
            if target.sequence.startswith(observed.sequence):
                matches.append((observed, upstream))
    if len(matches) != 1:
        return junction
    (observed, upstream), = matches
    variable, joining = (junction.calls[kind].segment for kind in "VJ")
    rules = panel.read_rules["V"]
    left, right = (_align(read.sequence, variable, scoring=rules.scoring) for read in (upstream, observed))
    if (left is None or right is None or min(left.score, right.score) < 2 * rules.minimum_score
            or left.start != 0 or left.stop != len(upstream.sequence) or right.start != 0):
        return junction
    if left.ref_stop < right.ref_start:
        junction.mate = upstream
        return junction
    if not panel.preset.overlap_paired_reads:
        return junction
    overlap = _reference_supported_overlap(left, right, len(upstream.sequence))
    if not 4 <= overlap < min(panel.preset.minimum_mate_overlap, len(observed.sequence)):
        return junction
    shared = upstream.sequence[-overlap:]
    if (shared != observed.sequence[:overlap] or "N" in shared or len(set(shared)) < 3
            or min((*upstream.quality[-overlap:], *observed.quality[:overlap])) < panel.preset.bad_quality):
        return junction
    merged = _merge_reads(upstream, observed, overlap, max_quality=panel.preset.max_mate_quality)
    extended = panel.extend_tcr((merged,), rna=False)
    if (extended is not None and extended.key == junction.key
            and extended.calls["V"].segment == variable and extended.calls["J"].segment == joining
            and extended.imputed_joining_score == junction.imputed_joining_score):
        return extended
    return junction


def _overlapping_short_joining(panel, reads):
    """Use a short terminal J seed when both mates observe the entire same insert."""
    words = panel.overlapping_joining_seeds
    if len(reads) != 3 or not words:
        return None
    first, second, merged = reads
    if first.sequence != merged.sequence or second.sequence.translate(COMPLEMENT)[::-1] != merged.sequence:
        return None
    hypotheses = []
    for read in (merged, merged.reverse()):
        groups = panel._groups_for(read.sequence, paired=False)
        maximum = min(panel.short_joining_width - 1, len(read.sequence) - 1)
        for width in range(maximum, 8, -1):
            seed = read.sequence[-width:]
            matches = words.get(seed)
            if not matches or min(read.quality[-width:]) < panel.preset.min_clone_quality:
                continue
            start = len(read.sequence) - width
            for chain, segment, reference_start in matches:
                anchor = start + segment.anchor - reference_start
                right = Hit(segment, width * _READ_SCORING[0], start, len(read.sequence), anchor,
                            reference_start, reference_start + width)
                for left in groups.get((chain, "V")):
                    if (left.anchor is not None and left.start < right.start
                            and left.stop - right.start <= panel.preset.vj_overlap_window
                            and panel.preset.min_clone_length <= anchor + 3 - left.anchor <= 300):
                        hypotheses.append((chain, read, left, right))
    junction, _ = panel._select_junction(hypotheses, rna=True)
    return junction


def _rna_terminal_joining(panel, reads):
    width, words = panel.short_joining_width, panel.short_joining_words
    if not words:
        return None
    candidates = []
    for read in dict.fromkeys(reads):
        if (read.sequence[-width:] not in words
                and read.sequence[:width].translate(COMPLEMENT)[::-1] not in words):
            continue
        if (junction := panel.junction(read, rna=True, short_terminal_j=True)) is not None:
            candidates.append(junction)
    if candidates:
        strongest = max(junction.rank for junction in candidates)
        tied = [junction for junction in candidates if junction.rank == strongest]
        if len({junction.key for junction in tied}) != 1:
            return None
        best = max(tied, key=lambda junction: (min(junction.read.quality), sum(junction.read.quality)))
    else:
        best = _overlapping_short_joining(panel, reads)
    if best is not None:
        best.terminal_joining_rescue = True
    return best


def _exact_mate_overlap(left: Read, right: Read, merged: Read) -> bool:
    overlap = len(left.sequence) + len(right.sequence) - len(merged.sequence)
    return (overlap > 0 and "N" not in left.sequence[-overlap:]
            and left.sequence[-overlap:] == right.sequence.translate(COMPLEMENT)[::-1][:overlap])


def _has_saturated_truncated_v(panel, junction):
    """Identify left-truncated V evidence that fills all read-hit slots with one trace."""
    primary = junction.calls["V"]
    fr3 = dict(primary.segment.points).get("FR3Begin")
    if primary.start != 0 or fr3 is None or primary.ref_start <= fr3:
        return False
    group = panel._groups_for(junction.target.sequence, paired=True).get((junction.chain, "V"))
    return len(group) == panel.read_rules["V"].max_hits and all(
        (hit.score, hit.anchor, hit.start, hit.stop) == (primary.score, primary.anchor, primary.start, primary.stop)
        for hit in group
    )


def _trim_stable_overlap_target(panel, junction):
    """Trim outer low-quality bases when a stable interval contains the junction."""
    target = junction.target
    settings = panel.preset.contig_parameters
    threshold = settings.trim_quality
    qualities = target.quality
    start = next((pos for pos, quality in enumerate(qualities) if quality >= threshold), len(qualities))
    stop = len(qualities) - next((pos for pos, quality in enumerate(reversed(qualities)) if quality >= threshold), len(qualities))
    if ((start, stop) == (0, len(qualities)) or stop - start < settings.trim_window
            or not start <= junction.target_offset <= junction.target_offset + len(junction.read.sequence) <= stop
            or min(qualities[start:stop]) < threshold):
        return junction
    trimmed = Read(target.sequence[start:stop], qualities[start:stop])
    recovered = panel.junction(trimmed, rna=False)
    if (recovered is None or recovered.key != junction.key or recovered.read != junction.read
            or recovered.target_offset != junction.target_offset - start
            or any(recovered.calls[kind].segment != junction.calls[kind].segment for kind in "VJ")):
        return junction
    return recovered


def _read_evidence(panel, sequences):
    preset = panel.preset
    merged = _merge_mates(*sequences, preset) if len(sequences) == 2 and preset.overlap_paired_reads else None
    candidates = {bases: panel.junction(bases, rna=preset.align_constant)
                  for bases in dict.fromkeys((*sequences, merged)) if bases is not None}
    ordered = sorted((item for item in candidates.values() if item is not None),
                     key=lambda item: item.rank, reverse=True)
    if not ordered:
        extension_inputs = tuple(value for value in (*sequences, merged) if value is not None)
        extension = panel.extend_tcr(extension_inputs, rna=preset.align_constant) if preset.extend_tcr else None
        if extension is not None:
            if not preset.assemble_contigs:
                extension.target = None
            elif len(sequences) == 2 and not preset.align_constant:
                extension = _recover_extended_mate(panel, sequences, extension)
            return extension
        if (preset.overlap_paired_reads and merged is None and len(sequences) == 2 and preset.align_constant
                and preset.extend_tcr and preset.assemble_contigs):
            short_joined = _short_joining_mate_overlap(panel, sequences)
            if short_joined is not None:
                return short_joined
        if preset.align_constant and preset.assemble_contigs:
            terminal = _rna_terminal_joining(panel, extension_inputs)
            if terminal is not None:
                return terminal
        partial = panel.partial(sequences) if preset.partial_rounds else None
        if (len(sequences) == 2 and not preset.align_constant and partial is not None
                and partial.hit.segment.kind == "J"):
            return _mate_supported_short_variable(panel, sequences, partial.hit.segment.chain) or partial
        return partial
    best = ordered[0]
    if any(item.rank == best.rank and item.key != best.key for item in ordered[1:]):
        return None
    best = max((item for item in ordered if item.key == best.key and item.rank == best.rank),
               key=lambda item: (min(item.read.quality), sum(item.read.quality)))
    paired = candidates.get(merged)
    validator = getattr(panel, "seeded_validator", None)
    if paired is not None and paired.key == best.key:
        verify_truncated = (validator is None and getattr(panel, "seeded_dna_export", False)
                            and _has_saturated_truncated_v(panel, paired))
        if (validator is not None or verify_truncated) and _exact_mate_overlap(*sequences, merged):
            if validator is None:
                validator = panel.seeded_export_validator
            if not validator.supports(merged.sequence, *best.key):
                return None
            paired.verified_truncated_v = verify_truncated
    if (paired is not None and paired is not best and paired.key == best.key
            and all(paired.calls[kind].segment.name == best.calls[kind].segment.name for kind in "VJ")):
        bad = _low_quality_positions(best.read, preset.bad_quality)
        if (0 < len(bad) <= preset.max_bad_fraction * len(best.read.sequence)
                and not _low_quality_positions(paired.read, preset.bad_quality)
                and not any(item.key != best.key and item.rank >= paired.rank for item in ordered)):
            # Prefer the verified consensus for the already selected CDR3 when it avoids quality deferral.
            best = paired
    if (preset.assemble_contigs and paired is not None and paired is not best
            and paired.key == best.key and paired.rank == best.rank and paired.calls == best.calls
            and paired.read == best.read and paired.target_offset == best.target_offset
            and paired.target.sequence == best.target.sequence and paired.target.quality != best.target.quality
            and all(consensus >= single for consensus, single in
                    zip(paired.target.quality, best.target.quality, strict=True))):
        best = paired
    if (preset.assemble_contigs and not preset.align_constant and paired is not None and paired is not best
            and paired.key == best.key and paired.rank == best.rank and paired.calls == best.calls
            and paired.target_offset == best.target_offset and paired.target.sequence.startswith(best.target.sequence)
            and len(paired.target.sequence) > len(best.target.sequence)
            and paired.read.quality == best.read.quality):
        # The same junction can keep its full exact-overlap target even when
        # the second mate raises quality elsewhere in the overlapping segment.
        if _exact_mate_overlap(*sequences, merged):
            if paired.target.quality[:len(best.target.sequence)] != best.target.quality:
                observed = paired
                paired = _trim_stable_overlap_target(panel, observed)
                start = observed.target_offset - paired.target_offset
                original = observed.target.sequence
                end = start + len(paired.target.sequence)
                prefix, suffix = observed.target.trimmed_tips
                paired.overlap_seed_context = (prefix + original[:start], original[end:] + suffix,
                                               original != merged.sequence)
            best = paired
    if best is paired and best.overlap_seed_context is None and any(best.target.trimmed_tips):
        if _exact_mate_overlap(*sequences, merged):
            prefix, suffix = best.target.trimmed_tips
            best.overlap_seed_context = prefix, suffix, best.target.sequence != merged.sequence
    if not preset.assemble_contigs:
        best.target = None
    elif len(sequences) == 2:
        for source, mate in (sequences, sequences[::-1]):
            if candidates[source] is best and mate != source and candidates[mate] is None:
                best.mate = mate
                if merged is None and preset.align_constant:
                    if (preset.overlap_paired_reads
                            and (supported := _joining_supported_overlap(panel, best, source, mate)) is not None):
                        return supported
                    best.calls["V"] = _mate_supported_variable(panel, best, source, mate)
                elif merged is None and best.chain.startswith("TR"):
                    best.calls["V"] = _dna_mate_variable(panel, best, source, mate)
                break
    return best


def _validated_reads(sources, preset):
    for records in zip(*sources, strict=True):
        if len(records) == 2 and records[0].name.removesuffix("/1") != records[1].name.removesuffix("/2"):
            raise ValueError("Clonotype FASTQ mates have different names")
        yield tuple(_record_read(record, preset) for record in records)


_read_worker_panel = None


def _initialize_read_worker(reference, preset, anchor_screen, seeded_dna_validation, seeded_dna_export):
    global _read_worker_panel
    _read_worker_panel = GermlinePanel(reference, preset, anchor_screen=anchor_screen,
                                       seeded_dna_validation=seeded_dna_validation,
                                       seeded_dna_export=seeded_dna_export)


def _read_chunk(chunk):
    return tuple(_read_evidence(_read_worker_panel, sequences) for sequences in chunk)


def _ordered_read_chunks(chunks, pool, workers):
    """Refill finished worker slots while keeping a bounded input-order window."""
    active = {}
    completed = {}
    next_submit = next_output = 0
    exhausted = False
    worker_window = workers * 2
    order_window = workers * 6
    while True:
        for future in tuple(active):
            if future.done():
                completed[active.pop(future)] = future
        while not exhausted and len(active) < worker_window and next_submit - next_output < order_window:
            chunk = next(chunks, None)
            if chunk is None:
                exhausted = True
                break
            active[pool.submit(_read_chunk, chunk)] = next_submit
            next_submit += 1
        if next_output in completed:
            yield from completed.pop(next_output).result()
            next_output += 1
        elif active:
            wait(active, return_when=FIRST_COMPLETED)
        else:
            return


def _read_results(sequences, panel, workers):
    if workers == 1:
        for read in sequences:
            yield _read_evidence(panel, read)
        return
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                             initializer=_initialize_read_worker,
                             initargs=(panel.reference, panel.preset, panel.anchor_screen_enabled,
                                       panel.seeded_dna_validation, panel.seeded_dna_export)) as pool:
        chunks = iter(lambda: tuple(islice(sequences, 64)), ())
        yield from _ordered_read_chunks(chunks, pool, workers)


def _clones(reads: tuple[Path, ...], panel: GermlinePanel, preset: Preset, *, quality_threshold: int,
            max_bad_fraction: float, merge_cluster_counts: bool, read_workers: int = 1):
    counts = defaultdict(dict)
    deferred = []
    partials = []
    terminal = defaultdict(list)
    with ExitStack() as stack:
        sources = [stack.enter_context(FastxFile(str(path))) for path in reads]
        for evidence in _read_results(_validated_reads(sources, preset), panel, read_workers):
            if isinstance(evidence, Junction):
                if evidence.terminal_joining_rescue:
                    terminal[evidence.key].append(evidence)
                else:
                    _accept_or_defer(evidence, counts, deferred, quality_threshold, max_bad_fraction)
            elif isinstance(evidence, Partial):
                partials.append(evidence)
    for junction in _partial_overlaps(partials, panel, min_n_overlap=preset.minimum_n_overlap,
                                      min_n_share=preset.minimum_n_overlap_share, rounds=preset.partial_rounds,
                                      minimum_overlap=preset.minimum_partial_overlap, seed_length=preset.partial_seed_length,
                                      identity=preset.minimum_partial_identity, max_quality=preset.max_partial_quality):
        if not preset.assemble_contigs:
            junction.target = None
        _accept_or_defer(junction, counts, deferred, quality_threshold, max_bad_fraction)
    # Terminal evidence can seed a missing clonotype. Leave the support and
    # consensus of clones with an ordinary read or merged partial unchanged.
    for (chain, sequence), junctions in terminal.items():
        if sequence not in counts.get(chain, {}):
            for junction in junctions:
                _accept_or_defer(junction, counts, deferred, quality_threshold, max_bad_fraction)
    _rescue_low_quality(deferred, counts, preset.mapping_variant_budget)
    if preset.cluster_clones:
        for clones in counts.values():
            _cluster_corrections(clones, preset, merge_counts=merge_cluster_counts)
    return counts


def _hit_text(hit: Hit, *, score: int | None = None) -> str:
    score = hit.score if score is None else score
    return "|".join(map(str, (hit.ref_start, hit.ref_stop, len(hit.segment.sequence), hit.start, hit.stop,
                             "".join(hit.edits), float(score))))


def _contig_hit_score(hit, sequence, start, stop, core_scoring, extension_scoring):
    """Score the traced CDR3 core and its extension with their respective models."""
    if start <= hit.start and hit.stop <= stop:
        return hit.score
    score = 0
    previous_gap = None
    for (reference, query), (next_reference, next_query) in pairwise(hit.positions):
        in_core = start <= query < stop
        match, mismatch, opening, extension = core_scoring if in_core else extension_scoring
        if next_reference > reference and next_query > query:
            base = sequence[query]
            if base == "N" and not in_core:
                # An unknown extension base uses the mean score over the four bases.
                score += (match + 3 * mismatch) // 4
            else:
                score += match if base != "N" and base == hit.segment.sequence[reference] else mismatch
            previous_gap = None
        else:
            gap = (next_reference > reference, in_core)
            score += extension if gap == previous_gap and extension is not None else opening
            previous_gap = gap
    return score


def _ranked_hits(panel, chain, kind, clone, sequence, start=0, stop=None, *, rules=None):
    support = Counter()
    for (name, _), count in clone.genes.get(kind, {}).items():
        support[name] += count
    aligned = []
    rules = panel.clone_rules[kind] if rules is None else rules
    span = sequence[start:stop]
    for name in support:
        segment = panel.segments[chain, kind, name]
        hit = _align(span, segment, scoring=rules.scoring)
        if hit is not None:
            if start:
                hit = replace(hit, start=hit.start + start, stop=hit.stop + start,
                              anchor=hit.anchor + start if hit.anchor is not None else None,
                              positions=tuple((ref, query + start) for ref, query in hit.positions))
            aligned.append(hit)
    strongest = max((hit.score for hit in aligned), default=0)
    threshold = max(rules.minimum_score, strongest * rules.relative_score)
    return sorted((hit for hit in aligned if hit.score >= threshold),
                  key=lambda hit: (-hit.score, -support[hit.segment.name], hit.segment.name))[:rules.max_hits]


def _joining_cdr3_core_start(sequence, lo, hi, joining, scoring):
    """Find the best supported J suffix ending at the CDR3 boundary."""
    if joining.segment.anchor is None:
        return joining.start
    reference = joining.segment.sequence
    reference_stop = joining.segment.anchor + 3
    if (joining.anchor != hi - 3 or reference[reference_stop - 3:reference_stop] != sequence[hi - 3:hi]
            or "N" in sequence[hi - 3:hi]):
        return joining.start
    try:
        end = joining.positions.index((reference_stop, hi))
    except ValueError:
        return joining.start
    best_start = hi
    best_score = score = 0
    for index in range(end - 1, -1, -1):
        ref, query = joining.positions[index]
        next_ref, next_query = joining.positions[index + 1]
        if query < lo:
            break
        if next_ref != ref + 1 or next_query != query + 1:
            return joining.start
        score += scoring[0] if sequence[query] == reference[ref] and sequence[query] != "N" else scoring[1]
        if score > best_score:
            best_start, best_score = query, score
    return best_start if best_score > 0 else joining.start


def _complete_contig_d_hits(panel, chain, sequence, lo, hi, variable, joining, d_hits, *, verified_singleton=False):
    """Recover additional D alignments on a verified core V/J interval."""
    rules = panel.preset.contig_d_hits
    if len(d_hits) >= rules.max_hits:
        return d_hits
    start = variable.stop
    stop = _joining_cdr3_core_start(sequence, lo, hi, joining, panel.read_rules["J"].scoring)
    if stop < joining.start or not lo <= start < stop <= hi:
        return d_hits
    same_window = stop == joining.start
    if same_window and not verified_singleton:
        return d_hits
    alignments = []
    span = sequence[start:stop]
    for segment in panel.by_chain.get((chain, "D"), ()):
        hit = _align(span, segment, scoring=rules.scoring)
        if hit is not None and hit.score >= rules.minimum_score:
            positions = tuple((ref, query + start) for ref, query in hit.positions)
            alignments.append(replace(hit, start=hit.start + start, stop=hit.stop + start, positions=positions))
    if not alignments:
        return d_hits
    alignments.sort(key=lambda hit: (-hit.score, hit.segment.name))
    strongest = alignments[0]
    if alignments[:len(d_hits)] != d_hits:
        return d_hits
    top = alignments[:rules.max_hits]
    if same_window:
        # Require a fully resolved cap and exact hits for an unchanged read target.
        if (len(top) != rules.max_hits
                or any(hit.edits or hit.score != strongest.score for hit in top)
                or len(alignments) > len(top) and alignments[len(top)].score == strongest.score):
            return d_hits
    threshold = strongest.score * rules.relative_score
    return [hit for hit in top if hit.score >= threshold]


def _clipped_d_read_score(panel, clone, sequence, read_v_stop, contig_j_start, hit):
    """Keep the observed D score when the contig V clips an exact D prefix."""
    evidence = clone.genes.get("D")
    if not evidence or len(evidence) != 1:
        return hit.score
    (name, score), count = next(iter(evidence.items()))
    if name != hit.segment.name or count != 1 or score <= hit.score or read_v_stop >= hit.start:
        return hit.score
    rules = panel.read_rules["D"]
    raw = _align(sequence[read_v_stop:contig_j_start], hit.segment, scoring=rules.scoring)
    if raw is None or raw.score != score or raw.edits != hit.edits:
        return hit.score
    clipped = hit.start - read_v_stop - raw.start
    if (clipped <= 0 or raw.score != hit.score + clipped * rules.scoring[0]
            or tuple((ref, pos + read_v_stop) for ref, pos in raw.positions[clipped:]) != hit.positions):
        return hit.score
    return score


def _complete_dna_contig_d_hits(panel, chain, sequence, start, stop, current):
    """Rescore a D-only interval with the local aligner's reference-first ties."""
    if len(current) != 1:
        return current
    rule = panel.preset.contig_d_hits
    primary, = current
    candidates = []
    span = sequence[start:stop]
    for segment in panel.by_chain.get((chain, "D"), ()):
        hit = _align(span, segment, scoring=rule.scoring, reference_first=True)
        if hit is not None and hit.score >= max(rule.minimum_score, primary.score * rule.relative_score):
            candidates.append(replace(hit, start=hit.start + start, stop=hit.stop + start,
                                      positions=tuple((ref, pos + start) for ref, pos in hit.positions)))
    if not candidates or len(candidates) > rule.max_hits:
        return current
    candidates.sort(key=lambda hit: (-hit.score, hit.segment.name))
    if (candidates[0].segment != primary.segment or candidates[0].score != primary.score
            or any(hit.edits for hit in candidates)):
        return current
    return candidates


def _terminal_contig_joining_hit(panel, sequence, lo, hi, hit):
    """Extend a short J suffix when the previously aligned path is preserved."""
    reference_length = len(hit.segment.sequence)
    missing = reference_length - hit.ref_stop
    if not 0 < missing <= 3 or hit.anchor != hi - 3 or hit.stop + missing > len(sequence):
        return hit
    terminal = _align(sequence[lo:], hit.segment, scoring=panel.clone_rules["J"].scoring, terminal=True)
    if terminal is None or terminal.ref_stop != reference_length or terminal.stop + lo != hit.stop + missing:
        return hit
    positions = tuple((reference, query + lo) for reference, query in terminal.positions)
    suffix = tuple((hit.ref_stop + step, hit.stop + step) for step in range(1, missing + 1))
    if positions != (*hit.positions, *suffix):
        return hit
    diagonal = replace(terminal, start=terminal.start + lo, stop=terminal.stop + lo,
                       anchor=hit.anchor, positions=positions)
    # The exported suffix uses the read model. Consider its single-insertion
    # path only if it preserves every established local-alignment position.
    if hit.stop < hi or diagonal.stop == len(sequence):
        return diagonal
    read_rule = panel.read_rules["J"]
    inserted = _align(sequence[lo:], hit.segment, scoring=read_rule.scoring, terminal=True)
    if (inserted is None or inserted.ref_stop != reference_length or inserted.stop + lo != diagonal.stop + 1
            or inserted.anchor is None or inserted.anchor + lo != hit.anchor):
        return diagonal
    inserted_positions = tuple((reference, query + lo) for reference, query in inserted.positions)
    if inserted_positions[:len(hit.positions)] != hit.positions:
        return diagonal
    tail = inserted_positions[len(hit.positions) - 1:]
    insertion_count = 0
    for (reference, query), (next_reference, next_query) in pairwise(tail):
        if next_reference == reference and next_query == query + 1:
            insertion_count += 1
        elif (next_reference != reference + 1 or next_query != query + 1
              or hit.segment.sequence[reference] != sequence[query] or sequence[query] == "N"):
            return diagonal
    if insertion_count != 1:
        return diagonal
    inserted = replace(inserted, start=inserted.start + lo, stop=inserted.stop + lo,
                       anchor=hit.anchor, positions=inserted_positions)
    core = panel.clone_rules["J"].scoring
    if _contig_hit_score(inserted, sequence, lo, hi, core, read_rule.scoring) <= _contig_hit_score(
            diagonal, sequence, lo, hi, core, read_rule.scoring):
        return diagonal
    return inserted


def _contig_variable_hit(hits, cdr3_start, j_start, primary, primary_score):
    if not hits:
        return None
    lead = hits[0]
    if (lead.segment.name != primary.segment.name or lead.score != primary_score
            or lead.anchor != cdr3_start or lead.stop > j_start + 3):
        return None
    # On the preserved read target, count distinct reference positions covered
    # by each hit. Requiring the same projection keeps this single-read rule
    # separate from support spread across multiple reads or conflicting anchors.
    eligible = [hit for hit in hits[1:] if hit.anchor == cdr3_start and hit.start == lead.start
                and hit.ref_start == lead.ref_start and hit.stop <= j_start + 3]
    if not eligible:
        return None
    longest = max(hit.ref_stop - hit.ref_start for hit in eligible)
    if longest <= lead.ref_stop - lead.ref_start:
        return None
    covered = [hit for hit in eligible if hit.ref_stop - hit.ref_start == longest]
    highest = max(hit.score for hit in covered)
    best = [hit for hit in covered if hit.score == highest]
    return best[0] if len(best) == 1 else None


def _project_demoted_variable_core(cdr3, offset, hit, scoring):
    """Keep the original CDR3 alignment for a V hit displaced by a contig coverage winner."""
    core = _align(cdr3, hit.segment, scoring=scoring)
    if core is None or core.anchor != 0:
        return hit
    positions = tuple((ref, query + offset) for ref, query in core.positions)
    end = offset + len(cdr3)
    if positions != tuple((ref, query) for ref, query in hit.positions if offset <= query <= end):
        return hit
    return replace(core, start=core.start + offset, stop=core.stop + offset, anchor=offset, positions=positions)


def _verified_contig_v_hits(candidates, winner, cdr3, offset, boundary, scoring):
    for hit in candidates[1:]:
        if hit is winner or hit.anchor != offset or hit.start != winner.start or hit.stop > boundary:
            continue
        projected = _project_demoted_variable_core(cdr3, offset, hit, scoring)
        if projected is not hit:
            yield projected, hit.score


def _uses_custom_regions(preset):
    settings = preset.contig_parameters
    return preset.assemble_contigs and bool(settings.subcloning_regions or settings.assembling_regions
                                            or settings.post_filter_regions)


def _assembled_variants(panel, chain, cdr3, clone):
    def preferred(kind):
        counts = Counter()
        for (name, _), count in clone.genes.get(kind, {}).items():
            counts[name] += count
        name = min(counts, key=lambda name: (-counts[name], name), default=None)
        return panel.segments.get((chain, kind, name))

    v, j, c = (preferred(kind) for kind in "VJC")
    left = v.sequence[:v.anchor][::-1] if v is not None else ""
    right = j.sequence[j.anchor + 3:] if j is not None else ""
    points = {"CDR3Begin": 0, "FR4Begin": len(cdr3)}
    if _uses_custom_regions(panel.preset):
        if v is not None:
            points.update((name, offset - v.anchor) for name, offset in v.points if name != "CDR3Begin")
            if (hit := _align(cdr3, v)) is not None and hit.start == 0:
                points["VEndTrimmed"] = hit.stop
        if j is not None:
            start = len(cdr3) - j.anchor - 3
            points.update((name, start + offset) for name, offset in j.points if name != "FR4Begin")
            if (hit := _align(cdr3, j)) is not None and hit.stop == len(cdr3):
                points["JBeginTrimmed"] = hit.start
        if (d := preferred("D")) is not None:
            first, last = points.get("VEndTrimmed", 0), points.get("JBeginTrimmed", len(cdr3))
            if (hit := _align(cdr3[first:last], d)) is not None and hit.score >= panel.clone_rules["D"].minimum_score:
                points.update(DBeginTrimmed=first + hit.start, DEndTrimmed=first + hit.stop)
                coordinates = dict(hit.positions)
                points.update((name, first + coordinates[offset]) for name, offset in d.points if offset in coordinates)
        if c is not None:
            points.update((name, len(cdr3) + len(right) + offset) for name, offset in c.points)
        if "L1Begin" in points and "UTR5Begin" in points:
            points["V5UTRBeginTrimmed"] = points["UTR5Begin"]
    if c is not None:
        right += c.sequence

    @lru_cache(maxsize=128)
    def align(bases, guide, *, anchored):
        return _align(bases, Segment("", chain, "", guide, None), scoring=(5, -8, -16, -3), anchored=anchored)

    settings = panel.preset.contig_parameters
    if not panel.preset.align_constant:
        settings = replace(settings, project_detached_v_edge=True, dna_clone_quality=panel.preset.beta_quality)
    if panel.preset.beta_quality and clone.count > 1:
        settings = replace(settings, beta_quality=True)
    return assemble_contigs(cdr3, clone.quality, clone.fragments, clone.count, (left, right), points, align, settings)


def _feature_amino_acids(sequence, *, anchor_at_start=False):
    codons, remainder = divmod(len(sequence), 3)
    if not remainder:
        return translate(sequence)
    if anchor_at_start:
        return translate(sequence) + "_"
    left = 3 * ((codons + 1) // 2)
    return translate(sequence[:left]) + "_" + translate(sequence[left + remainder:])


def _segment_end_change(hit, anchor, *, left):
    reference = dict(hit.segment.points).get(anchor)
    if reference is None:
        return ""
    return reference - hit.ref_start if left else hit.ref_stop - reference


@lru_cache(maxsize=256)
def _constant_read_alignment(sequence, segment, scoring, terminal):
    return _align(sequence, segment, scoring=scoring, terminal=terminal)


def _constant_contig_scores(panel, chain, clone, original):
    rules = panel.read_rules["C"]
    clone_rules = panel.clone_rules["C"]
    germline = panel.by_chain.get((chain, "C"), ())
    totals, support = Counter(), Counter()
    full_mate_support = set()
    for (suffix, mate), count in clone.constant_reads.items():
        mates = tuple(dict.fromkeys((mate, mate.translate(COMPLEMENT)[::-1]))) if mate else ()
        scored = []
        for segment in germline:
            primary = _constant_read_alignment(suffix, segment, rules.scoring, False) if suffix else None
            primary_score = (primary.score if primary is not None and primary.ref_start == 0
                             and primary.stop - primary.start >= rules.minimum_length
                             and primary.score >= rules.minimum_score else 0)
            partner_hits = [hit for bases in mates
                            if (hit := _constant_read_alignment(bases, segment, rules.scoring, True)) is not None
                            and (hit.start == 0 or hit.stop == len(bases))
                            and hit.score >= rules.minimum_score and hit.stop - hit.start >= rules.minimum_length]
            partner_score = max((hit.score for hit in partner_hits), default=0)
            if primary_score + partner_score >= rules.minimum_score:
                full_mate = any(hit.score == partner_score and hit.start == 0 and hit.stop == len(mate)
                                for hit in partner_hits)
                scored.append((segment.name, primary_score + partner_score, full_mate))
        top = max((score for _, score, _ in scored), default=0)
        for name, score, full_mate in scored:
            if score >= top * clone_rules.relative_score:
                totals[name] += score * count
                support[name] += count
                if full_mate:
                    full_mate_support.add(name)

    ranked = sorted(((name, value / support[name]) for name, value in totals.items()),
                    key=lambda hit: (-hit[1], hit[0]))
    if not ranked:
        return original
    floor = ranked[0][1] * clone_rules.relative_score
    selected = [(name, round(score, 1)) for name, score in ranked if score >= floor][:clone_rules.max_hits]
    names = [name for name, _ in selected]
    if names == [name for name, _ in original] or not original and full_mate_support.issuperset(names):
        return selected
    return original


def _fixed_upstream_v_prefix(block, hit, rule, tolerance):
    """Extend a left-bounded V hit along its already placed upstream target."""
    segment = hit.segment
    width = hit.start
    ref_begin = hit.ref_start - width
    if (rule.floating_left or not 0 < width <= tolerance or hit.stop != len(block.sequence)
            or ref_begin < 0 or ref_begin != segment.anchor - block.distance_stop
            or "N" in block.sequence[:width]):
        return hit
    score = hit.score
    edits = []
    for index, (ref_base, query_base) in enumerate(zip(segment.sequence[ref_begin:hit.ref_start],
                                                       block.sequence[:width], strict=True)):
        if ref_base == query_base:
            score += rule.scoring[0]
        else:
            score += rule.scoring[1]
            edits.append(f"S{ref_base}{ref_begin + index}{query_base}")
    if score < rule.minimum_score:
        return hit
    positions = tuple((ref_begin + index, index) for index in range(width))
    return replace(hit, score=score, start=0, ref_start=ref_begin,
                   edits=(*edits, *hit.edits), positions=(*positions, *hit.positions))


def _upstream_v_targets(panel, contig, v_hits):
    if contig is None or not contig.upstream or not v_hits:
        return ()
    rules = panel.read_rules["V"]
    tolerance = panel.preset.contig_parameters.edge_delta
    boundaries = [hit.ref_start for hit in v_hits]
    targets = []
    for block in reversed(contig.upstream):
        projections = []
        for hit, boundary in zip(v_hits, boundaries, strict=True):
            segment = hit.segment
            fitting = _align(block.sequence, segment, scoring=rules.scoring, terminal=True)
            if (fitting is None or fitting.score < rules.minimum_score or fitting.ref_stop > boundary
                    or fitting.stop - fitting.start < rules.minimum_length or segment.anchor is None
                    or abs(fitting.ref_stop - (segment.anchor - block.distance_start)) > tolerance
                    or abs(fitting.ref_start - (segment.anchor - block.distance_stop)) > tolerance):
                fitting = None
            if fitting is not None and not panel.preset.align_constant:
                fitting = _fixed_upstream_v_prefix(block, fitting, rules, tolerance)
            projections.append(fitting)
        primary = projections[0]
        if primary is None:
            continue
        coordinates = dict(primary.positions)
        points = {name: coordinates[position] for name, position in primary.segment.points if position in coordinates}
        germline = dict(primary.segment.points)
        leader = germline.get("L1Begin", germline.get("V5UTREnd"))
        if leader is not None and primary.ref_start < leader:
            points["V5UTRBeginTrimmed"] = primary.start
        targets.append((block, projections, points))
        boundaries = [hit.ref_start if hit is not None else boundary
                      for hit, boundary in zip(projections, boundaries, strict=True)]
    return tuple(reversed(targets))


def _disjoint_mate_hit_scores(clone, upstream, v_hits, j_hits):
    if not upstream or len(v_hits) != 1:
        return {}
    paired_support = sum(count for (fragment, mate), count in clone.fragments.items()
                         if fragment is not None and mate is not None)
    if paired_support != clone.count:
        return {}
    scores = {}
    primary = v_hits[0].segment.name
    extra = sum(projections[0].score for _, projections, _ in upstream if projections[0] is not None)
    for (name, score), support in clone.genes["V"].items():
        if name == primary and support == clone.count:
            scores["V", name] = score + extra
    if len(j_hits) == 1 and not clone.imputed_joining_scores:
        primary = j_hits[0].segment.name
        for (name, score), support in clone.genes["J"].items():
            if name == primary and support == clone.count:
                scores["J", name] = score
    return scores


def _detached_dna_variable_hits(panel, chain, cdr3, contig, clone, lo, hi, primary, upstream, reported):
    """Keep alternate V evidence confirmed on both original mate targets."""
    if not panel.seeded_dna_export or len(upstream) != 1 or sum(clone.fragments.values()) != clone.count:
        return []
    block, (mate_primary,), _ = upstream[0]
    sequence = contig.sequence
    if (not clone.fragments or mate_primary.start != 0 or mate_primary.stop != len(block.sequence)
            or any(fragment is None or (fragment[0], *fragment[2:]) != (sequence, lo, hi)
                   or mate is None or mate[0] != block.sequence for fragment, mate in clone.fragments)):
        return []
    expected = reported - mate_primary.score
    rules = panel.read_rules["V"]
    scoring = rules.scoring
    reads = [(segment, hit) for segment, hit in panel.seeded_export_validator.variable_on_observed_target(sequence)
             if segment.chain == chain]
    if reads and (reads[0][1].score != expected
                  or not any(segment == primary.segment and hit.score == expected for segment, hit in reads)):
        return []

    from .immune_seeded_alignment import _absolute_steps

    mate_seeds = {segment: hit for segment, hit in panel.seeded_export_validator.variable_on_observed_target(block.sequence)
                  if segment.chain == chain}
    if not reads:
        # The CDR3-bearing mate can have too little V sequence to seed. Require
        # the primary V identity on the other mate and the exact local trace.
        primary_seed = mate_seeds.get(primary.segment)
        observed = _align(sequence[:hi], primary.segment, scoring=scoring)
        if (primary_seed is None or primary_seed.score != mate_primary.score
                or observed is None or observed.score != expected or observed.positions != primary.positions
                or clone.core_vj_scores.get("V") != Counter({(primary.segment.name, expected): clone.count})):
            return []
    target_seeds = dict(reads)
    alternatives = []
    for segment in target_seeds.keys() | mate_seeds.keys():
        if segment == primary.segment:
            continue
        local = _align(sequence[:hi], segment, scoring=scoring)
        target_seed = target_seeds.get(segment)
        if local is None:
            continue
        read_score = local.score
        if target_seed is not None:
            path = tuple((ref, pos) for ref, pos, _ in _absolute_steps(target_seed))
            if local.score != target_seed.score or local.positions != (*path, (target_seed.r1, target_seed.q1)):
                continue
        else:
            min_score = panel.preset.v_edge_realign_min_score
            fr3_start = dict(segment.points).get("FR3Begin")
            minimum = rules.minimum_score if min_score is None else min_score
            if fr3_start is None or local.ref_start < fr3_start or local.stop != primary.stop:
                continue
            if local.start != 0:
                ref_start = segment.anchor - lo
                if (rules.floating_left or local.anchor != lo or ref_start < fr3_start
                        or clone.core_vj_scores.get("V") != Counter({(primary.segment.name, expected): clone.count})):
                    continue
                guide = replace(segment, sequence=segment.sequence[ref_start:], anchor=lo)
                fixed = _align(sequence[:hi], guide, scoring=scoring, anchored=True)
                if (fixed is None or fixed.anchor != lo or fixed.stop != local.stop
                        or tuple((ref + ref_start, q) for ref, q in fixed.positions if q >= lo)
                        != tuple((ref, q) for ref, q in local.positions if q >= lo)):
                    continue
                read_score = fixed.score
            if read_score < minimum:
                continue
        core = _anchored_variable_core(cdr3, lo, local, scoring, allow_edits=True)
        if core is None:
            continue
        blocks = _upstream_v_targets(panel, contig, (primary, local))
        if not blocks:
            continue
        mate_alternate = blocks[0][1][1]
        if (mate_alternate is None or mate_alternate.start != 0
                or mate_alternate.stop != len(block.sequence)):
            continue
        mate_score = mate_alternate.score
        if target_seed is None:
            # A hit found on the other mate can realign over the short junction
            # edge. Verify the original placement independently of contig fitting.
            mate_seed = mate_seeds[segment]
            if mate_seed.q1 < len(block.sequence) - panel.preset.alignment_boundary_tolerance:
                continue
            path = (*((ref, pos) for ref, pos, _ in _absolute_steps(mate_seed)), (mate_seed.r1, mate_seed.q1))
            if mate_alternate.positions != path or mate_alternate.score != mate_seed.score:
                observed = _align(block.sequence, segment, scoring=scoring)
                if (observed is None or observed.score != mate_seed.score or observed.positions != path
                        or mate_alternate.positions[:len(path)] != path):
                    continue
            mate_score = mate_seed.score
        if mate_score < mate_primary.score * rules.relative_score:
            continue
        score = read_score + mate_score
        if score <= reported:
            alternatives.append((core, score))
    alternatives.sort(key=lambda item: (-item[1], item[0].segment.name))
    return alternatives[:panel.clone_rules["V"].max_hits - 1]


def _dense_tied_singleton_v_hits(panel, chain, cdr3, clone, contig, lo, hi, v_hits, read_scores):
    """Test the published tie order on confirmed, equal singleton contig paths."""
    if clone.count != 1 or contig is None or contig.upstream or len(v_hits) != 1:
        return v_hits
    sequence = contig.sequence
    if not getattr(panel, "seeded_dna_validation", False) and (
            clone.verified_truncated_v_reads != 1 or not any(
                part is not None and (part[0], *part[2:]) == (sequence, lo, hi) and mate is None
                for part, mate in clone.fragments)):
        return v_hits
    primary, = v_hits
    score = read_scores.get(("V", primary.segment.name))
    if score is None or primary.anchor != lo or primary.edits:
        return v_hits
    read_rule = panel.read_rules["V"]
    groups = panel._read_groups(sequence, detailed=True)
    candidates = groups.candidates.get((chain, "V"), ())
    if any(value is None or value > score for _, value, _ in candidates):
        return v_hits
    tied = [item for item in candidates if item[1] == score]
    if len(tied) <= read_rule.max_hits:
        return v_hits
    alignments = [groups._candidate_hit(segment, value, batched, read_rule.scoring)
                  for segment, value, batched in tied]
    if any(hit is None or hit.score != score or hit.edits or hit.anchor != lo
           or hit.start != primary.start or hit.stop != primary.stop for hit in alignments):
        return v_hits
    # The inner cutoff retains the full score tie. The outer read limit takes
    # hits in reverse reference-ID order, and clone output sorts them by ID.
    limit = panel.clone_rules["V"].max_hits
    retained = sorted(alignments, key=lambda hit: hit.segment.name)[-limit:]
    leading = _align(sequence[:hi], retained[0].segment, scoring=panel.clone_rules["V"].scoring)
    if (leading is None or leading.anchor != lo or leading.edits
            or (leading.start, leading.stop) != (primary.start, primary.stop)):
        return v_hits
    projected = [_project_demoted_variable_core(cdr3, lo, hit, read_rule.scoring) for hit in retained[1:]]
    if any(hit is original for hit, original in zip(projected, retained[1:], strict=True)):
        return v_hits
    read_scores.update({("V", hit.segment.name): score for hit in retained})
    return [leading, *projected]


def _equivalent_singleton_v_hits(panel, chain, clone, sequence, qualities, lo, hi, v_hits, read_scores):
    """Retain tied RNA V alleles that are indistinguishable over the observed read."""
    rule = panel.clone_rules["V"]
    if not panel.preset.align_constant or clone.count != 1 or len(v_hits) != 1 or rule.max_hits < 2:
        return v_hits
    primary, = v_hits
    key = "V", primary.segment.name
    if key not in read_scores or not any(
        part is not None and part == (sequence, qualities, lo, hi) for part, _ in clone.fragments
    ):
        return v_hits
    hits = panel._read_groups(sequence, detailed=True).get((chain, "V")) or ()
    anchored = [hit for hit in hits if hit.anchor == lo]
    if len(anchored) < 2 or (anchored[0].segment.name, anchored[0].score) != (key[1], read_scores[key]):
        return v_hits

    def covered_alignment(hit):
        bases = hit.segment.sequence[hit.ref_start:hit.ref_stop]
        positions = tuple((reference - hit.ref_start, position) for reference, position in hit.positions)
        return hit.score, hit.start, hit.stop, bases, positions

    lead = anchored[0]
    observed, assembled = covered_alignment(lead), covered_alignment(primary)
    additions = []
    for hit in anchored[1:]:
        if hit.score != lead.score:
            break
        if covered_alignment(hit) != observed:
            continue
        projected = _align(sequence[:hi], hit.segment, scoring=rule.scoring)
        if projected is None or projected.anchor != lo or covered_alignment(projected) != assembled:
            continue
        additions.append(projected)
        if len(additions) == rule.max_hits - 1:
            break
    read_scores.update({("V", hit.segment.name): lead.score for hit in additions})
    return [primary, *additions]


def _anchored_variable_core(cdr3, offset, read_hit, scoring, *, allow_edits=False):
    segment = read_hit.segment
    anchor = segment.anchor
    if anchor is None or read_hit.anchor != offset:
        return None
    component = replace(segment, sequence=segment.sequence[anchor:], anchor=0)
    hit = _align(cdr3, component, scoring=scoring, anchored=True)
    if hit is None or hit.anchor != 0 or (hit.edits and not allow_edits):
        return None
    positions = tuple((ref + anchor, query + offset) for ref, query in hit.positions)
    if positions != tuple((ref, query) for ref, query in read_hit.positions if query >= offset):
        return None
    edits = []
    for (ref, query), (next_ref, next_query) in pairwise(positions):
        if ref == next_ref:
            edits.append(f"I{ref}{cdr3[query - offset]}")
        elif query == next_query:
            edits.append(f"D{segment.sequence[ref]}{ref}")
        elif segment.sequence[ref] != cdr3[query - offset]:
            edits.append(f"S{segment.sequence[ref]}{ref}{cdr3[query - offset]}")
    return replace(hit, segment=segment, start=offset, stop=hit.stop + offset, anchor=offset,
                   ref_start=anchor, ref_stop=hit.ref_stop + anchor, positions=positions,
                   edits=tuple(edits))


def _shared_target_variable_hits(panel, chain, cdr3, clone, contig, lo, hi, v_hits, read_scores):
    """Preserve V alleles reproduced by every core read on one observed target."""
    if (contig is None or contig.upstream or not panel.preset.align_constant or len(v_hits) != 1
            or clone.count < 2 or clone.beta_reads != clone.count):
        return v_hits
    observed = (contig.sequence, lo, hi)
    if (sum(clone.fragments.values()) != clone.count or any(
            fragment is None or (fragment[0], *fragment[2:]) != observed
            for fragment, _ in clone.fragments)):
        return v_hits
    primary, = v_hits
    rule = panel.clone_rules["V"]
    candidates = panel._read_groups(contig.sequence, detailed=True).get((chain, "V"))
    if not candidates:
        return v_hits
    lead = candidates[0]
    evidence = clone.core_vj_scores.get("V")
    if (lead.segment != primary.segment or lead.anchor != lo or not evidence
            or evidence != Counter({(lead.segment.name, lead.score):clone.count})):
        return v_hits
    additions = []
    for hit in candidates[1:rule.max_hits]:
        if hit.score < lead.score * rule.relative_score:
            break
        projected = _anchored_variable_core(cdr3, lo, hit, panel.read_rules["V"].scoring)
        if projected is None:
            return v_hits
        additions.append((projected, hit.score))
    if not additions:
        return v_hits
    read_scores["V", lead.segment.name] = lead.score
    read_scores.update({("V", hit.segment.name): score for hit, score in additions})
    return [primary, *(hit for hit, _ in additions)]


def _supported_terminal_dna_v_score(panel, clone, sequence, lo, hi, hit):
    """Keep the read score for an unchanged left-bounded V alignment."""
    support = clone.core_vj_scores.get("V")
    if (hit.anchor != lo or hit.start and hit.ref_start or not support or len(support) != 1
            or sum(clone.fragments.values()) != clone.count):
        return None
    (name, score), count = next(iter(support.items()))
    if name != hit.segment.name or count != clone.count:
        return None
    observed = _align(sequence[:hi], hit.segment, scoring=panel.read_rules["V"].scoring)
    if observed is None or observed.score != score or observed.positions != hit.positions:
        return None
    candidates = panel._read_groups(sequence, detailed=True).get((hit.segment.chain, "V")) or ()
    if (not candidates or candidates[0].segment != hit.segment or candidates[0].score != score
            or len(candidates) > 1 and candidates[1].score >= score):
        return None
    return score if _read_backed_v_span(clone.fragments, sequence, lo, hit) else None


def _read_backed_v_span(fragments, sequence, lo, hit):
    bases = sequence[hit.start:hit.stop]
    relative_start, relative_stop = hit.start - lo, hit.stop - lo
    for part, _ in fragments:
        if part is None:
            return False
        target, _, start, _ = part
        left, right = start + relative_start, start + relative_stop
        if not 0 <= left < right <= len(target) or target[left:right] != bases:
            return False
    return True


def _continuous_paired_dna_support(clone, sequence, lo, hi, stop):
    """Verify contiguous target coordinates on the observed overlapping mates."""
    if not clone.fragments or sum(clone.fragments.values()) != clone.count:
        return False
    for part, mate in clone.fragments:
        if part is None or mate is None:
            return False
        bases, _, start, end = part
        preceding, _ = mate
        offset = lo - start
        last = max(stop, len(preceding))
        if (hi - end != offset or not 0 < offset < len(preceding) or last - offset > len(bases)
                or not sequence.startswith(preceding) or sequence.find(preceding, 1) != -1
                or bases[:last - offset] != sequence[offset:last]):
            return False
    return True


def _paired_dna_v_score(panel, clone, sequence, lo, hi, primary):
    """Use the non-floating V read score only for a physically confirmed trace."""
    if (not panel.seeded_dna_export or primary.start != 0 or primary.anchor != lo
            or not _continuous_paired_dna_support(clone, sequence, lo, hi, primary.stop)):
        return None
    local = _align(sequence[:hi], primary.segment, scoring=panel.read_rules["V"].scoring)
    if local is None or local.positions != primary.positions:
        return None
    from .immune_seeded_alignment import _absolute_steps

    candidates = panel.seeded_export_validator.variable_on_observed_target(sequence)
    if not candidates or candidates[0][1].score != local.score:
        return None
    for allele, observed in candidates:
        if observed.score < local.score:
            break
        if allele != primary.segment:
            continue
        positions = tuple((ref, pos) for ref, pos, _ in _absolute_steps(observed))
        if local.positions == (*positions, (observed.r1, observed.q1)):
            return local.score
    return None


def _seed_verified_dna_left_prefix(panel, chain, sequence, primary, score):
    """Project an observed V prefix when both kernels agree on the retained path."""
    rule = panel.read_rules["V"]
    left = primary.start
    if not panel.seeded_dna_export or rule.floating_left or left == 0 or score is None:
        return primary, score
    ref_begin = primary.ref_start - left
    if ref_begin < 0 or "N" in sequence[:left]:
        return primary, score

    from .immune_seeded_alignment import _absolute_steps

    candidates = [item for item in panel.seeded_export_validator.variable_on_observed_target(sequence)
                  if item[0].chain == chain]
    if not candidates:
        return primary, score
    allele, hit = candidates[0]
    if (allele != primary.segment or hit.q0 != 0 or hit.r0 != ref_begin
            or (hit.r1, hit.q1) != (primary.ref_stop, primary.stop)):
        return primary, score
    steps = tuple(_absolute_steps(hit))
    if (len(steps) <= left or any(op not in "=X" for _, _, op in steps[:left])
            or (*((ref, pos) for ref, pos, _ in steps[left:]), (hit.r1, hit.q1)) != primary.positions):
        return primary, score
    prefix_score = sum(rule.scoring[0] if op == "=" else rule.scoring[1] for _, _, op in steps[:left])
    if score + prefix_score != hit.score:
        return primary, score
    edits = tuple(f"S{allele.sequence[ref]}{ref}{sequence[pos]}" for ref, pos, op in steps[:left] if op == "X")
    positions = tuple((ref, pos) for ref, pos, _ in steps[:left])
    return replace(primary, start=0, ref_start=ref_begin, edits=(*edits, *primary.edits),
                   positions=(*positions, *primary.positions)), hit.score


def _clipped_v_indel_prefix(hit, local_start):
    """Return the deletion coordinates of an upstream, phase-restored gap path."""
    r, q = hit.r0, hit.q0
    deletions = []
    insertions = 0
    for op in hit.path:
        if q >= local_start:
            break
        if op == "D":
            deletions.append((r, q))
        elif op == "I":
            insertions += 1
        r += op != "I"
        q += op != "D"
    if deletions and len(deletions) == insertions:
        return hit.r0, hit.q0, hit.r1, hit.q1, tuple(deletions)
    return None


def _seed_verified_dna_v_hits(panel, chain, cdr3, sequence, lo, hi, v_hits, read_scores, *,
                              full_target_without_disjoint_mate, fragments=None, overlap_seed_context=None,
                              supported_stop=None):
    """Project read-backed V alternatives without changing the contig leader."""
    if not panel.seeded_dna_export or len(v_hits) != 1:
        return v_hits
    primary, = v_hits
    expected = read_scores.get(("V", primary.segment.name))
    if expected is None:
        return v_hits

    from .immune_seeded_alignment import _absolute_steps

    validator = panel.seeded_export_validator
    if overlap_seed_context is None:
        seeded_hits = validator.variable_on_observed_target(sequence)
    else:
        prefix, suffix, reverse_merged = overlap_seed_context
        seeded_hits = validator.variable_on_observed_target(
            sequence, reverse_merged=reverse_merged, prefix=prefix, suffix=suffix,
        )
    candidates = [item for item in seeded_hits if item[0].chain == chain]
    if (not candidates or candidates[0][1].score != expected
            or not any(segment == primary.segment and hit.score == expected for segment, hit in candidates)):
        return v_hits
    rule = panel.clone_rules["V"]
    if rule.max_hits < 2:
        return v_hits
    tied_primary_on_disjoint_mate = not full_target_without_disjoint_mate and candidates[0][0] != primary.segment
    if tied_primary_on_disjoint_mate:
        # With another mate in the pair, its candidate ordering cannot settle
        # weaker V hits. Project only the verified, untruncated best-score group.
        candidates = [(segment, hit) for segment, hit in candidates if hit.score == expected]
        if len(candidates) > rule.max_hits:
            return v_hits
    read_rule = panel.read_rules["V"]
    scoring = read_rule.scoring
    secondary = [(segment, hit) for segment, hit in candidates
                 if segment != primary.segment and hit.score >= expected * rule.relative_score]
    if len(secondary) >= rule.max_hits:
        # An entire set of indistinguishable hits still needs the dedicated
        # read-level tie policy. Resolve only a smaller tie at the cutoff.
        cutoff = secondary[rule.max_hits - 2][1].score
        if (not full_target_without_disjoint_mate
                or sum(hit.score == cutoff for _, hit in secondary) >= rule.max_hits):
            return v_hits
    tied_lead = (full_target_without_disjoint_mate or tied_primary_on_disjoint_mate) and sum(
        hit.score == expected for _, hit in candidates
    ) > 1
    selected = []
    for segment, seeded in secondary[:rule.max_hits - 1]:
        if supported_stop is not None and seeded.q1 > supported_stop:
            return v_hits
        read = _align(sequence[:hi], segment, scoring=scoring)
        seed_path = (*((ref, query) for ref, query, _ in _absolute_steps(seeded)), (seeded.r1, seeded.q1))
        if read is None or fragments is not None and not _read_backed_v_span(fragments, sequence, lo, read):
            return v_hits
        core = None
        below_read_floor = False
        if read.score != seeded.score or read.positions != seed_path:
            if not tied_lead:
                lead = candidates[0][1]
                if (not full_target_without_disjoint_mate or primary.start != 0 or primary.anchor != lo
                        or lead.q0 != 0 or (lead.r0, lead.r1, lead.q1) != (
                            primary.ref_start, primary.ref_stop, primary.stop)
                        or primary.positions != (*((ref, query) for ref, query, _ in _absolute_steps(lead)),
                                                  (lead.r1, lead.q1))):
                    return v_hits
                below_read_floor = seeded.score < expected * read_rule.relative_score
                if below_read_floor:
                    # The local path can omit a compensated gap in the fixed prefix.
                    # Require a verified alternate through the same gap and core.
                    prefix = _clipped_v_indel_prefix(seeded, read.start)
                    if prefix is None:
                        break
                    core = _anchored_variable_core(cdr3, lo, read, scoring, allow_edits=True)
                    if core is None or not any(
                        replace(core, segment=known.segment) == known
                        and len(core.segment.sequence) == len(known.segment.sequence)
                        and core.segment.sequence[core.ref_start:core.ref_stop]
                            == known.segment.sequence[known.ref_start:known.ref_stop]
                        and prefix == _clipped_v_indel_prefix(known_seeded, known_start)
                        for known, known_seeded, known_start in selected
                    ):
                        break
            if (read_rule.floating_left or seeded.q0 != 0
                    or read.anchor != lo or read.start == 0 or segment.anchor is None
                    or tuple((ref, query) for ref, query in seed_path if query >= lo)
                    != tuple((ref, query) for ref, query in read.positions if query >= lo)):
                if below_read_floor:
                    break
                return v_hits
            guide = replace(segment, sequence=segment.sequence[seeded.r0:], anchor=segment.anchor - seeded.r0)
            fixed = _align(sequence[:hi], guide, scoring=scoring, anchored=True)
            if (fixed is None or fixed.score != seeded.score
                    or tuple((ref + seeded.r0, query) for ref, query in fixed.positions) != seed_path):
                if below_read_floor:
                    break
                return v_hits
        if core is None:
            core = _anchored_variable_core(cdr3, lo, read, scoring, allow_edits=True)
        if core is None:
            return v_hits
        selected.append((core, seeded, read.start))
    if not selected:
        return v_hits
    read_scores.update({("V", hit.segment.name): seeded.score for hit, seeded, _ in selected})
    selected.sort(key=lambda item: (-item[1].score, item[0].segment.name))
    return [primary, *(hit for hit, _, _ in selected)]


def _fixed_variable_read_score(panel, sequence, cdr3_end, primary, observed_score):
    """Rescore a certified V prefix when the preset fixes its left endpoint."""
    rule = panel.read_rules["V"]
    if rule.floating_left or primary.start != 0 or primary.anchor is None:
        return observed_score
    local = _align(sequence[:cdr3_end], primary.segment, scoring=rule.scoring)
    if (local is None or local.start == 0 or local.score != observed_score
            or local.anchor != primary.anchor or (local.ref_stop, local.stop) != (primary.ref_stop, primary.stop)):
        return observed_score
    shared = len(primary.positions) - len(local.positions)
    if shared <= 0 or primary.positions[shared:] != local.positions:
        return observed_score

    prefix_score = 0
    for (ref, query), (next_ref, next_query) in pairwise(primary.positions[:shared + 1]):
        if next_ref != ref + 1 or next_query != query + 1:
            return observed_score
        base = sequence[query]
        prefix_score += (rule.scoring[0] if base == primary.segment.sequence[ref] and base != "N"
                         else rule.scoring[1])
    score = observed_score + prefix_score
    return score if score >= rule.minimum_score else observed_score


def _direct_dna_j_score(clone, sequence, hi, hit):
    """Verify that every direct read supports the same J span and score."""
    support = clone.core_vj_scores.get("J")
    if (not support or len(support) != 1 or clone.imputed_joining_scores
            or sum(clone.fragments.values()) != clone.count):
        return None
    (name, score), count = next(iter(support.items()))
    if name != hit.segment.name or count != clone.count:
        return None
    bases = sequence[hit.start:hit.stop]
    relative_start, relative_stop = hit.start - hi, hit.stop - hi
    for part, _ in clone.fragments:
        if part is None:
            return None
        target, _, _, end = part
        start, stop = end + relative_start, end + relative_stop
        if not 0 <= start < stop <= len(target) or target[start:stop] != bases:
            return None
    return score


def _supported_terminal_dna_j_score(panel, clone, sequence, lo, hi, hit):
    """Retain the original J read score when the contig only extends its left side."""
    rules = panel.read_rules["J"]
    complete = hit.ref_stop == len(hit.segment.sequence)
    if hit.anchor != hi - 3 or not (complete or hit.stop == len(sequence) and not rules.floating_right):
        return None
    score = _direct_dna_j_score(clone, sequence, hi, hit)
    if score is None:
        return _individual_dna_vj_score(clone, sequence, lo, hi, hit, rules.scoring) if complete else None
    observed = _align(sequence[lo:], hit.segment, scoring=rules.scoring, terminal=not complete)
    if observed is None or observed.score != score:
        return None
    positions = tuple((ref, lo + query) for ref, query in observed.positions)
    if complete:
        return score if positions == hit.positions else None
    if (observed.anchor is not None and observed.anchor + lo == hit.anchor
            and observed.ref_stop == hit.ref_stop and observed.stop + lo == hit.stop
            and positions == hit.positions[-len(positions):]):
        return score
    return None


def _individual_dna_vj_score(clone, sequence, lo, hi, hit, scoring):
    """Average verified core-read scores across an ambiguous contig base."""
    kind = hit.segment.kind
    support = clone.core_vj_scores.get(kind)
    if (not support or len(support) < 2 or clone.imputed_joining_scores
            or "N" not in sequence[hit.start:hit.stop]):
        return None
    scores = Counter()
    for (part, mate), count in clone.fragments.items():
        if part is None or mate is not None:
            return None
        bases, _, start, stop = part
        if (len(bases) != len(sequence) or (start, stop) != (lo, hi)
                or any(a != b and a != "N" for a, b in zip(sequence, bases, strict=True))):
            return None
        offset, end_of_span = (0, hi) if kind == "V" else (lo, len(bases))
        observed = _align(bases[offset:end_of_span], hit.segment, scoring=scoring)
        if (observed is None or tuple((ref, offset + q) for ref, q in observed.positions) != hit.positions):
            return None
        scores[hit.segment.name, observed.score] += count
    if scores != support or scores.total() != clone.count:
        return None
    summed = sum(score * count for (_, score), count in scores.items())
    tenth, remainder = divmod(summed * 10, clone.count)
    return (tenth + (2 * remainder >= clone.count)) / 10


def _tied_dna_j_alternate(panel, chain, clone, sequence, lo, hi, primary):
    """Preserve exact tied read evidence while projecting only the CDR3 core."""
    if (panel.clone_rules["J"].max_hits < 2 or primary.stop != len(sequence)
            or primary.edits or not lo <= primary.start <= hi <= primary.stop):
        return None
    score = _direct_dna_j_score(clone, sequence, hi, primary)
    if score is None:
        return None
    bases = sequence[primary.start:primary.stop]
    exact = [hit for hit in panel._read_groups(sequence, detailed=True).get((chain, "J")) or ()
             if hit.score == score and not hit.edits and hit.start == primary.start and hit.stop == primary.stop
             and hit.segment.sequence[hit.ref_start:hit.ref_stop] == bases]
    if len(exact) != 2 or not any(hit.segment == primary.segment and hit.positions == primary.positions
                                for hit in exact):
        return None
    alternate, = (hit for hit in exact if hit.segment != primary.segment)
    scoring = panel.read_rules["J"].scoring
    rescored = _align(sequence[lo:], alternate.segment, scoring=scoring)
    if (rescored is None or rescored.score != score
            or tuple((ref, lo + query) for ref, query in rescored.positions) != alternate.positions):
        return None
    positions = tuple((ref, query) for ref, query in alternate.positions if query <= hi)
    ref_stop, stop = positions[-1]
    if stop != hi:
        return None
    return replace(alternate, score=(stop - alternate.start) * scoring[0],
                   ref_stop=ref_stop, stop=stop, positions=positions), score


def _equivalent_singleton_j_hit(panel, chain, clone, sequence, qualities, lo, hi, primary, primary_score):
    """Report the shared anchor for a tied J allele with the same observed suffix."""
    reference = primary.segment
    anchor = hi - 3
    if (clone.count != 1 or clone.imputed_joining_scores or panel.clone_rules["J"].max_hits < 2
            or primary.anchor != anchor or reference.anchor is None):
        return None
    complete_reference = primary.start == anchor and primary.ref_start == reference.anchor \
        and primary.ref_stop == len(reference.sequence)
    if not complete_reference and primary.stop != len(sequence):
        return None
    if not any(part == (sequence, qualities, lo, hi) for part, _ in clone.fragments):
        return None
    if sequence[anchor:hi] != reference.sequence[reference.anchor:reference.anchor + 3]:
        return None
    scoring = panel.read_rules["J"].scoring
    observed = _align(sequence, reference, scoring=scoring, terminal=True)
    if (observed is None or observed.score != primary_score or observed.start != anchor
            or observed.ref_start != reference.anchor or observed.stop != primary.stop):
        return None
    suffix = reference.sequence[observed.ref_start:observed.ref_stop]
    hits = panel._read_groups(sequence, detailed=True).get((chain, "J")) or ()
    anchored = [hit for hit in hits if hit.anchor == hit.start == anchor and hit.ref_start == hit.segment.anchor]
    lead = next((hit for hit in anchored if hit.segment.name == reference.name), None)
    if lead is None:
        return None
    tied = [hit for hit in anchored if hit.segment != reference and hit.score == lead.score
            and hit.stop == lead.stop and hit.segment.sequence[hit.ref_start:hit.ref_stop] == suffix]
    if len(tied) != 1:
        return None
    segment = tied[0].segment
    alternative = _align(sequence, segment, scoring=scoring, terminal=True)
    if (alternative is None or alternative.score != observed.score or alternative.anchor != anchor
            or alternative.start != observed.start or alternative.stop != observed.stop
            or alternative.ref_start != segment.anchor
            or segment.sequence[alternative.ref_start:alternative.ref_stop] != suffix
            or (complete_reference and alternative.ref_stop != len(segment.sequence))):
        return None
    observed_path = tuple((ref - reference.anchor, query) for ref, query in observed.positions)
    alternative_path = tuple((ref - segment.anchor, query) for ref, query in alternative.positions)
    if observed_path != alternative_path:
        return None
    reference_anchor = segment.anchor
    positions = tuple((reference_anchor + offset, anchor + offset) for offset in range(4))
    return Hit(segment, 3 * scoring[0], anchor, hi, anchor, reference_anchor, reference_anchor + 3, (), positions)


def _trim_joining_overlap(sequence, variable, joining):
    """Project a single shared V/J base onto the preceding V alignment."""
    end = joining.start + 1
    reference_end = joining.ref_start + 1
    if (variable.stop != end or joining.anchor is None or end > joining.anchor
            or variable.positions[-2:] != ((variable.ref_stop - 1, joining.start), (variable.ref_stop, end))
            or len(joining.positions) < 2
            or joining.positions[:2] != ((joining.ref_start, joining.start), (reference_end, end))
            or sequence[joining.start] == "N"
            or sequence[joining.start] != joining.segment.sequence[joining.ref_start]):
        return joining
    return replace(joining, start=end, ref_start=reference_end, positions=joining.positions[1:])


def _project_dna_vj_overlap(sequence, variable, joining, preceding_v):
    """Assign a short exact V/J overlap on a terminally supported J trace."""
    overlap = variable.stop - joining.start
    if (overlap not in (1, 2) or joining.anchor is None or variable.anchor is None
            or joining.start < variable.anchor or variable.stop > joining.anchor
            or joining.stop != len(sequence) and joining.ref_stop != len(joining.segment.sequence)):
        return variable, joining
    # An unresolved seam in the same V alignment can change the target
    # carrying the overlap. Leave those coordinates to contig assembly.
    if preceding_v is not None and 0 <= variable.ref_start - preceding_v.ref_stop < overlap:
        return variable, joining
    bases = sequence[joining.start:variable.stop]
    v_start = variable.ref_stop - overlap
    j_stop = joining.ref_start + overlap
    if ("N" in bases or variable.segment.sequence[v_start:variable.ref_stop] != bases
            or joining.segment.sequence[joining.ref_start:j_stop] != bases):
        return variable, joining
    v_path = tuple((v_start + i, joining.start + i) for i in range(overlap + 1))
    j_path = tuple((joining.ref_start + i, joining.start + i) for i in range(overlap + 1))
    if variable.positions[-overlap - 1:] != v_path or joining.positions[:overlap + 1] != j_path:
        return variable, joining
    if overlap == 2:
        variable = replace(variable, stop=variable.stop - 1, ref_stop=variable.ref_stop - 1,
                           positions=variable.positions[:-1])
    joining = replace(joining, start=joining.start + 1, ref_start=joining.ref_start + 1,
                      positions=joining.positions[1:])
    return variable, joining


def _bounded_paired_contig_vj(panel, chain, sequence, lo, hi, clone, variable, joining):
    """Verify a V-constrained J start on an observed contiguous pair."""
    from .immune_seed_sampling import Well19937c, merged_read_seed
    from .immune_seeded_alignment import _absolute_steps

    boundary = variable.stop - panel.preset.vj_overlap_window
    if (not lo <= joining.start < boundary <= joining.anchor or boundary >= variable.stop
            or not _continuous_paired_dna_support(clone, sequence, lo, hi, joining.stop)):
        return None
    v_prefix = tuple((ref, q) for ref, q in variable.positions if q <= boundary)
    j_suffix = tuple((ref, q) for ref, q in joining.positions if q >= boundary)
    if (v_prefix[-1][1] != boundary or j_suffix[0][1] != boundary
            or len(v_prefix) != len(variable.positions) - panel.preset.vj_overlap_window
            or len(j_suffix) != len(joining.positions) - (boundary - joining.start)
            or not any(sequence[q] != joining.segment.sequence[ref]
                       for ref, q in joining.positions[:boundary - joining.start])):
        return None
    j_rules = panel.read_rules["J"]
    exact_j = _align(sequence[boundary:], joining.segment, scoring=j_rules.scoring, terminal=True)
    if (exact_j is None or exact_j.anchor != joining.anchor - boundary
            or exact_j.ref_stop != len(joining.segment.sequence)
            or tuple((ref, q + boundary) for ref, q in exact_j.positions) != j_suffix):
        return None
    validator = panel.seeded_export_validator
    random = Well19937c(merged_read_seed(sequence))
    variables = validator._align("V", sequence, 0, random)
    if not variables or variables[0][0] != variable.segment or variables[0][1].q1 != variable.stop:
        return None
    compatible = set().union(*(validator.joining_by_chain[segment.chain] for segment, _ in variables))
    supporting_j = validator._align("J", sequence, boundary, random, compatible or None)
    if not supporting_j:
        return None
    allele, hit = supporting_j[0]
    j_path = tuple((ref, q) for ref, q, _ in _absolute_steps(hit))
    if allele != joining.segment or hit.score != exact_j.score or (*j_path, (hit.r1, hit.q1)) != j_suffix:
        return None
    v_ref = v_prefix[-1][0]
    if variable.edits:
        return None
    revised_v = replace(variable, ref_stop=v_ref, stop=boundary, positions=v_prefix)
    revised_j = replace(exact_j, start=boundary, stop=joining.stop, anchor=joining.anchor, positions=j_suffix)
    v_rules = panel.read_rules["V"]
    v_score = variables[0][1].score
    alternate_v = []
    for allele, candidate in variables[1:panel.clone_rules["V"].max_hits]:
        if allele.chain != chain or candidate.score < v_score * v_rules.relative_score:
            continue
        physical = _align(sequence[:hi], allele, scoring=v_rules.scoring)
        steps = tuple((ref, q) for ref, q, _ in _absolute_steps(candidate))
        if (physical is None or physical.score != candidate.score
                or physical.positions != (*steps, (candidate.r1, candidate.q1))):
            continue
        core = _anchored_variable_core(sequence[lo:hi], lo, physical, v_rules.scoring, allow_edits=True)
        if core is not None:
            alternate_v.append((core, physical.score))
    alternate_v.sort(key=lambda item: (-item[1], item[0].segment.name))
    return revised_v, revised_j, exact_j.score, alternate_v


def _export_clone(panel, chain, cdr3, clone, *, assemble_contigs=True, contig=None):
    if contig is None and assemble_contigs:
        variants = _assembled_variants(panel, chain, cdr3, clone)
        contig = variants[0] if variants else None
    target, lo = ((Read(contig.sequence, contig.quality), contig.cdr3_start) if contig is not None
                  else (Read(cdr3, tuple(clone.quality)), 0))
    sequence = target.sequence
    hi = lo + len(cdr3)
    qualities = target.quality
    # A singleton contig that preserves the read target has its original V/J
    # evidence score. The reconstructed alignments retain their affine scores.
    read_scores = {}
    if clone.count == 1 and any(fragment is not None and fragment[:2] == (sequence, qualities)
                                for fragment, _ in clone.fragments):
        read_scores = {(kind, name): score for kind in "VJ" for name, score in clone.genes.get(kind, ())}
    v_hits = _ranked_hits(panel, chain, "V", clone, sequence, stop=hi)
    j_hits = _ranked_hits(panel, chain, "J", clone, sequence, start=lo)
    original_v_stop = None
    if clone.count == 1 and len(v_hits) == 1 and j_hits:
        primary = v_hits[0]
        raw_score = next((score for name, score in clone.genes.get("V", ())
                          if name == primary.segment.name), None)
        j_start = j_hits[0].start
        boundary = j_start + 3
        # Extension beyond the V/J boundary may change the target suffix. The
        # entire projected V region must still be the original read evidence.
        fragment = next((piece for piece, _ in clone.fragments if piece is not None
                         and piece[2] == lo and piece[0][:boundary] == sequence[:boundary]
                         and piece[1][:boundary] == qualities[:boundary]), None)
        if raw_score is not None and fragment is not None:
            candidates = panel._read_groups(fragment[0], detailed=True).get((chain, "V"))
            covered = _contig_variable_hit(candidates, lo, j_start, primary, raw_score)
            if covered is not None:
                extended = _align(sequence[:hi], covered.segment, scoring=panel.clone_rules["V"].scoring)
                if extended is not None and extended.anchor == lo and extended.stop <= boundary:
                    if panel.preset.align_constant and contig is not None and not contig.upstream:
                        original_v_stop = candidates[0].stop
                    v_hits.insert(0, extended)
                    # The original contig assembler promotes its coverage winner
                    # above the best pre-contig read score.
                    read_scores["V", primary.segment.name] = raw_score
                    read_scores["V", extended.segment.name] = raw_score + 1
                    if contig is not None and not contig.upstream:
                        rule = panel.read_rules["V"]
                        demoted = _project_demoted_variable_core(cdr3, lo, primary, rule.scoring)
                        v_hits[1] = demoted
                        additional = panel.clone_rules["V"].max_hits - len(v_hits)
                        if demoted is not primary and additional > 0:
                            verified = _verified_contig_v_hits(candidates, covered, cdr3, lo, boundary, rule.scoring)
                            for hit, score in islice(verified, additional):
                                v_hits.append(hit)
                                read_scores["V", hit.segment.name] = score
    if read_scores and j_hits and not panel.read_rules["J"].floating_right:
        hit = j_hits[0]
        key = ("J", hit.segment.name)
        rules = panel.read_rules["J"]
        if key in read_scores and hit.stop < len(sequence) and hit.ref_stop < len(hit.segment.sequence):
            terminal_j = _align(sequence[lo:], hit.segment, scoring=rules.scoring, terminal=True)
            if (terminal_j is not None and rules.minimum_score <= terminal_j.score <= read_scores[key]
                    and terminal_j.start + lo == hit.start and terminal_j.ref_start == hit.ref_start
                    and terminal_j.anchor == hi - lo - 3):
                read_scores[key] = terminal_j.score
    if len(clone.imputed_joining_scores) == 1:
        (name, observed_score), support = next(iter(clone.imputed_joining_scores.items()))
        if support == clone.count:
            read_scores["J", name] = observed_score
    v_hits = _dense_tied_singleton_v_hits(panel, chain, cdr3, clone, contig, lo, hi, v_hits, read_scores)
    v_count_before_aliases = len(v_hits)
    v_hits = _equivalent_singleton_v_hits(panel, chain, clone, sequence, qualities, lo, hi, v_hits, read_scores)
    has_variable_aliases = len(v_hits) > v_count_before_aliases
    v_hits = _shared_target_variable_hits(panel, chain, cdr3, clone, contig, lo, hi, v_hits, read_scores)
    if contig is not None and not contig.upstream and panel.preset.align_constant and len(v_hits) == 1:
        primary = v_hits[0]
        key = "V", primary.segment.name
        if key in read_scores:
            read_scores[key] = _fixed_variable_read_score(panel, sequence, hi, primary, read_scores[key])
    upstream = _upstream_v_targets(panel, contig, v_hits)
    if not panel.preset.align_constant:
        read_scores.update(_disjoint_mate_hit_scores(clone, upstream, v_hits, j_hits))
    verified_dna_target = (contig is not None and not panel.preset.align_constant
                           and not upstream and sum(clone.fragments.values()) == clone.count
                           and all(fragment is not None and (fragment[0], *fragment[2:]) == (sequence, lo, hi)
                                   and (clone.count == 1 or mate is None)
                                   for fragment, mate in clone.fragments))
    full_dna_target = verified_dna_target and clone.count > 1
    if contig is not None and (panel.preset.align_constant or full_dna_target):
        for kind, hits in (("V", v_hits), ("J", j_hits)):
            if len(hits) != 1:
                continue
            name = hits[0].segment.name
            key = kind, name
            support = clone.core_vj_scores.get(kind)
            if key in read_scores or not support or any(allele != name for allele, _ in support):
                continue
            # The hit summary retains the read-backed score for a unanimous allele.
            # The separate alignment field keeps the score of the assembled target.
            count = support.total()
            score = sum(value * reads for (_, value), reads in support.items())
            tenth, remainder = divmod(score * 10, count)
            read_scores[key] = (tenth + (2 * remainder >= count)) / 10
    locally_verified_dna_v = False
    paired_dna_v = False
    if contig is not None and not upstream and not panel.preset.align_constant and len(v_hits) == 1:
        primary, = v_hits
        key = "V", primary.segment.name
        if key not in read_scores:
            score = _supported_terminal_dna_v_score(panel, clone, sequence, lo, hi, primary)
            if score is not None:
                read_scores[key] = score
                locally_verified_dna_v = True
            else:
                score = _paired_dna_v_score(panel, clone, sequence, lo, hi, primary)
                paired_dna_v = score is not None
                if score is None:
                    score = _individual_dna_vj_score(clone, sequence, lo, hi, primary, panel.read_rules["V"].scoring)
                if score is not None:
                    read_scores[key] = score
    single_v_before_export = len(v_hits) == 1
    if verified_dna_target and clone.count == 1 and single_v_before_export and not clone.overlap_seed_contexts:
        primary, = v_hits
        key = "V", primary.segment.name
        fixed, observed = _seed_verified_dna_left_prefix(panel, chain, sequence, primary, read_scores.get(key))
        if fixed is not primary:
            v_hits = [fixed]
            read_scores[key] = observed
    if verified_dna_target or locally_verified_dna_v:
        overlap_context = next(iter(clone.overlap_seed_contexts), None)
        v_hits = _seed_verified_dna_v_hits(
            panel, chain, cdr3, sequence, lo, hi, v_hits, read_scores,
            full_target_without_disjoint_mate=(verified_dna_target
                                               and all(mate is None for _, mate in clone.fragments)),
            fragments=None if verified_dna_target else clone.fragments,
            overlap_seed_context=overlap_context if verified_dna_target
            and clone.overlap_seed_contexts[overlap_context] == clone.count else None,
        )
    if contig is not None and not panel.preset.align_constant and len(j_hits) == 1:
        primary, = j_hits
        key = "J", primary.segment.name
        if key not in read_scores:
            score = _supported_terminal_dna_j_score(panel, clone, sequence, lo, hi, primary)
            if score is not None:
                read_scores[key] = score
        alternate = _tied_dna_j_alternate(panel, chain, clone, sequence, lo, hi, primary)
        if alternate is not None:
            projected, score = alternate
            read_scores[key] = score
            read_scores["J", projected.segment.name] = score
            j_hits.append(projected)
    d_hits = (_ranked_hits(panel, chain, "D", clone, sequence, v_hits[0].stop, j_hits[0].start,
                           rules=panel.preset.contig_d_hits if contig is not None else None)
              if v_hits and j_hits and v_hits[0].stop < j_hits[0].start else [])
    if contig is not None and d_hits and j_hits and v_hits:
        if panel.preset.align_constant:
            verified_singleton = (clone.count == contig.count == 1 and not contig.upstream
                                  and clone.fragments.get(((sequence, qualities, lo, hi), None)) == 1)
            d_hits = _complete_contig_d_hits(
                panel, chain, sequence, lo, hi, v_hits[0], j_hits[0], d_hits, verified_singleton=verified_singleton,
            )
            if (original_v_stop is not None and len(d_hits) == 1
                    and original_v_stop < v_hits[0].stop == d_hits[0].start):
                hit, = d_hits
                observed_score = _clipped_d_read_score(panel, clone, sequence, original_v_stop, j_hits[0].start, hit)
                if observed_score != hit.score:
                    d_hits = [replace(hit, score=observed_score)]
        else:
            d_hits = _complete_dna_contig_d_hits(panel, chain, sequence, v_hits[0].stop, j_hits[0].start, d_hits)
    c_hits = _ranked_hits(panel, chain, "C", clone, sequence, start=j_hits[0].stop if j_hits else hi)
    alignments = {"V": v_hits, "D": d_hits, "J": j_hits, "C": c_hits}
    reported_hits = {
        kind: [(hit.segment.name, read_scores.get((kind, hit.segment.name), float(hit.score))) for hit in hits]
        for kind, hits in alignments.items()
    }
    if (contig is not None and contig.count == clone.count and panel.preset.align_constant
            and clone.constant_reads):
        reported_hits["C"] = _constant_contig_scores(panel, chain, clone, reported_hits["C"])
    if (contig is not None and len(j_hits) == 1 and (panel.preset.align_constant or not upstream)
            and not panel.read_rules["J"].floating_right):
        primary = _terminal_contig_joining_hit(panel, sequence, lo, hi, j_hits[0])
        alignments["J"] = [primary]
        name, score = reported_hits["J"][0]
        if panel.preset.align_constant and ("J", name) in read_scores:
            alias = _equivalent_singleton_j_hit(panel, chain, clone, sequence, qualities, lo, hi, primary, score)
            if alias is not None:
                alignments["J"].append(alias)
                reported_hits["J"].append((alias.segment.name, score))
    unprojected = {}
    if (contig is not None and (single_v_before_export or has_variable_aliases)
            and len(alignments["J"]) == 1 and not d_hits):
        variable = v_hits[0]
        joining, = alignments["J"]
        if panel.preset.align_constant:
            projected_v, projected_j = variable, _trim_joining_overlap(sequence, variable, joining)
            if has_variable_aliases and projected_j is not joining:
                scoring = panel.read_rules["V"].scoring
                aliases = [_project_demoted_variable_core(cdr3, lo, hit, scoring) for hit in v_hits[1:]]
                if all(before is not after for before, after in zip(v_hits[1:], aliases, strict=True)):
                    alignments["V"] = [variable, *aliases]
                else:
                    projected_j = joining
        else:
            preceding = upstream[-1][1][0] if upstream else None
            bounded = (_bounded_paired_contig_vj(panel, chain, sequence, lo, hi, clone, variable, joining)
                       if paired_dna_v and joining.anchor is not None else None)
            if bounded is None:
                projected_v, projected_j = _project_dna_vj_overlap(sequence, variable, joining, preceding)
            else:
                projected_v, projected_j, raw_j_score, alternatives = bounded
                reported_hits["J"] = [(joining.segment.name, raw_j_score)]
                alignments["V"].extend(hit for hit, _ in alternatives)
                reported_hits["V"].extend((hit.segment.name, score) for hit, score in alternatives)
        for kind, original, projected in (("V", variable, projected_v), ("J", joining, projected_j)):
            if projected is not original:
                alignments[kind] = [projected, *alignments[kind][1:]]
                unprojected[kind] = original
    if paired_dna_v and len(alignments["V"]) == 1 and "V" not in unprojected:
        # The paired score already verifies continuous physical coverage of
        # the primary path. An alternate must stay within that verified span.
        validated = _seed_verified_dna_v_hits(
            panel, chain, cdr3, sequence, lo, hi, v_hits, read_scores,
            full_target_without_disjoint_mate=True, supported_stop=v_hits[0].stop,
        )
        alignments["V"] = validated
        reported_hits["V"].extend((hit.segment.name, read_scores["V", hit.segment.name]) for hit in validated[1:])
    if (contig is not None and not panel.preset.align_constant and upstream and len(v_hits) == 1
            and (reported := read_scores.get(("V", v_hits[0].segment.name))) is not None):
        new_v = _detached_dna_variable_hits(panel, chain, cdr3, contig, clone, lo, hi, v_hits[0], upstream, reported)
        if new_v:
            alignments["V"].extend(hit for hit, _ in new_v)
            reported_hits["V"].extend((hit.segment.name, score) for hit, score in new_v)
            upstream = tuple((block, [*projections, *([None] * len(new_v))], points)
                             for block, projections, points in upstream)
    points = {}
    for kind, hits in alignments.items():
        if kind == "C" and contig is not None:
            continue
        if hits:
            best = hits[0]
            query_positions = dict(best.positions)
            points.update((name, query_positions[position]) for name, position in best.segment.points
                          if position in query_positions)
    points["CDR3Begin"], points["FR4Begin"] = lo, hi
    if alignments["V"]:
        hit = alignments["V"][0]
        points["VEndTrimmed"] = hit.stop
        points["VEndChange"] = _segment_end_change(hit, "VEnd", left=False)
        germline = dict(hit.segment.points)
        leader = germline.get("L1Begin", germline.get("V5UTREnd"))
        if leader is not None and hit.ref_start < leader:
            points["V5UTRBeginTrimmed"] = hit.start
    if alignments["D"]:
        hit = alignments["D"][0]
        points["DBeginTrimmed"], points["DEndTrimmed"] = hit.start, hit.stop
        points["DBeginChange"] = _segment_end_change(hit, "DBegin", left=True)
        points["DEndChange"] = _segment_end_change(hit, "DEnd", left=False)
    if alignments["J"]:
        hit = alignments["J"][0]
        points["JBeginTrimmed"] = hit.start
        points["JBeginChange"] = _segment_end_change(hit, "JBegin", left=True)
    if contig is None and c_hits:
        points.setdefault("CBegin", c_hits[0].start)
    anchors = (
        "V5UTRBeginTrimmed", "L1Begin", "VIntronBegin", "L2Begin", "FR1Begin", "CDR1Begin", "FR2Begin",
        "CDR2Begin", "FR3Begin", "CDR3Begin", "VEndChange", "VEndTrimmed", "DBeginTrimmed", "DBeginChange",
        "DEndChange", "DEndTrimmed", "JBeginTrimmed", "JBeginChange", "FR4Begin", "FR4End", "CBegin", "CExon1End",
    )
    if contig is not None and panel.preset.beta_quality and clone.beta_reads > 1:
        if full_dna_target and clone.beta_reads == clone.count:
            # Identical whole-target reads have no competing base in the
            # contig flanks. Their observed Phred evidence adds up to the cap.
            repeated = tuple((part[1], count) for (part, _), count in clone.fragments.items())
            qualities = tuple(
                min(MAX_CONSENSUS_QUALITY, sum(scores[pos] * count for scores, count in repeated))
                for pos in range(len(sequence))
            )
        core_quality = min(beta_phred(support, support) for support in clone.beta_support)
        if (not panel.preset.align_constant and clone.beta_reads == clone.count
                and sum(clone.fragments.values()) == clone.count
                and all(part is not None for part, _ in clone.fragments)):
            # Contig assembly treats each directly observed CDR3 as one block.
            # Its evidence is the least certain base in that read's block.
            support = sum(min(scores[start:stop]) * count
                          for ((_, scores, start, stop), _), count in clone.fragments.items())
            core_quality = min(MAX_CONSENSUS_QUALITY, support)
        qualities = qualities[:lo] + (core_quality,) * len(cdr3) + qualities[hi:]
    elif contig is not None and clone.count == 1:
        # Contig assembly treats the CDR3 as one block. A single supporting
        # read gives that block its lowest Phred value. Read-backed V/J calls
        # above still use the original per-base evidence.
        cdr3_quality = min(qualities[lo:hi])
        qualities = qualities[:lo] + (cdr3_quality,) * len(cdr3) + qualities[hi:]
    targets = tuple((block.sequence, block.quality, projected) for block, _, projected in upstream)
    targets += ((sequence, qualities, points),)
    starts = tuple(f"{feature}Begin" for feature in _FEATURES)
    windows = []
    amino = []
    for start, stop in zip(starts, (*starts[1:], "FR4End"), strict=True):
        for bases, scores, coordinates in targets:
            first, last = coordinates.get(start), coordinates.get(stop)
            if first is not None and last is not None and 0 <= first < last <= len(bases):
                feature = bases[first:last]
                windows.extend((feature, min(scores[first:last])))
                amino.append(_feature_amino_acids(feature, anchor_at_start=start == "FR4Begin")
                             if set(feature) <= set("ACGTN") else "")
                break
        else:
            windows.extend((_UNCOVERED_FEATURE, _UNCOVERED_FEATURE))
            amino.append(_UNCOVERED_FEATURE)
    alignment_text = []
    for kind, hits in alignments.items():
        if contig is not None and kind == "C":
            # The contig retains the constant-region hits without their read alignments.
            alignment_text.append(";".join("," * len(upstream) for _ in reported_hits["C"]))
            continue
        formatted = []
        for index, hit in enumerate(hits):
            leading = [""] * len(upstream)
            if contig is not None and kind in ("V", "J"):
                core, extension = panel.clone_rules[kind].scoring, panel.read_rules[kind].scoring
                # Boundary projection does not replace the pre-projection alignment score.
                scored = unprojected.get(kind, hit) if index == 0 else hit
                primary = _hit_text(hit, score=_contig_hit_score(scored, sequence, lo, hi, core, extension))
                if kind == "V":
                    leading = [_hit_text(projected[index]) if projected[index] is not None else ""
                               for _, projected, _ in upstream]
            else:
                primary = _hit_text(hit)
            formatted.append(",".join((*leading, primary)))
        alignment_text.append(";".join(formatted))
    return (
        ",".join(bases for bases, _, _ in targets),
        ",".join("".join(chr(max(0, min(93, q)) + 33) for q in scores) for _, scores, _ in targets),
        *(hits[0][0] if hits else "" for hits in reported_hits.values()),
        *(",".join(f"{name}({score})" for name, score in hits) for hits in reported_hits.values()),
        *alignment_text,
        *windows, *amino,
        ",".join(":".join(str(projected.get(anchor, "")) for anchor in anchors) for _, _, projected in targets),
    )


def _release_read_fraction(value):
    if not 0 < value < 0.001:
        return str(value)
    significand, exponent = format(Decimal(str(value)), "E").split("E")
    if "." not in significand:
        significand += ".0"
    return f"{significand}E{int(exponent)}"


def write_immune_clonotypes(reads: tuple[Path, ...], reference: Path, output: Path, stem: str, *,
                           rna: bool, preset_name: str | None = None, preset_spec: Path | None = None,
                           quality_threshold: int | None = None, max_bad_fraction: float | None = None,
                           merge_cluster_counts: bool | None = None, read_workers: int = 1,
                           anchor_screen: bool = False, seeded_dna_validation: bool = False) -> list[Path]:
    if len(reads) not in {1, 2}:
        raise ValueError("Immune clonotype assembly requires one or two FASTQs")
    if read_workers < 1:
        raise ValueError("Immune clonotype read workers must be positive")
    name = preset_name or ("rna-seq" if rna else "exome-seq")
    preset = load_clonotype_preset(name, preset_spec)
    if quality_threshold is None:
        quality_threshold = preset.bad_quality
    if max_bad_fraction is None:
        max_bad_fraction = preset.max_bad_fraction
    if merge_cluster_counts is None:
        merge_cluster_counts = preset.add_cluster_reads
    if quality_threshold < 0 or not 0 <= max_bad_fraction <= 1:
        raise ValueError("Invalid immune clonotype quality thresholds")
    if (quality_threshold, max_bad_fraction) != (preset.bad_quality, preset.max_bad_fraction):
        preset = replace(preset, bad_quality=quality_threshold, max_bad_fraction=max_bad_fraction)
    standard_dna = not rna and name == "exome-seq" and preset_spec is None
    panel = GermlinePanel(reference, preset, anchor_screen=anchor_screen,
                          seeded_dna_validation=seeded_dna_validation and standard_dna,
                          seeded_dna_export=standard_dna)
    counts = _clones(reads, panel, preset, quality_threshold=quality_threshold, max_bad_fraction=max_bad_fraction,
                     merge_cluster_counts=merge_cluster_counts, read_workers=read_workers)
    panel.hits.cache_clear()
    panel.read_groups.cache_clear()
    grouped = defaultdict(list)
    custom = _uses_custom_regions(preset)
    retained = []
    for chain, clones in counts.items():
        for cdr3, clone in clones.items():
            if len(cdr3) < preset.min_clone_length or min(clone.quality) < preset.min_clone_quality:
                continue
            if custom:
                retained.extend((chain, cdr3, clone, variant.count, variant)
                                for variant in _assembled_variants(panel, chain, cdr3, clone))
            else:
                retained.append((chain, cdr3, clone, clone.count, None))
    retained.sort(key=lambda row: (row[0], row[4].sequence if row[4] else "",
                                   row[4].cdr3_start if row[4] else 0))
    # Clone IDs are global and use descending MiXCR nucleotide order for count ties.
    retained.sort(key=lambda row: (row[3], row[1].translate(_CLONE_NUCLEOTIDE_ORDER)), reverse=True)
    for number, (chain, cdr3, clone, count, variant) in enumerate(retained):
        if (chain not in preset.export_chains or preset.filter_out_of_frame and len(cdr3) % 3
                or preset.filter_stops and "*" in _feature_amino_acids(cdr3)):
            continue
        grouped[chain if preset.split_chains else ""].append((number, chain, cdr3, clone, count, variant))
    if not grouped:
        grouped[""] = []
    reports = []
    release_export = preset_spec is None
    export_fields = _RELEASE_EXPORT_FIELDS if release_export else preset.export_fields
    export_columns = tuple((_FIELDS.index(column), release_export and column.endswith("HitsWithScore"))
                           for column in export_fields)
    header = (
        tuple(_RELEASE_EXPORT_NAMES.get(column, column) for column in export_fields)
        if release_export else export_fields
    )
    for group in sorted(grouped):
        path = output / f"{stem}.clones{('_' + group) if group else ''}.tsv"
        reports.append(path)
        entries = grouped[group]
        total = sum(count for _, _, _, _, count, _ in entries)
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            if preset.export_header:
                writer.writerow(header)
            for number, chain, cdr3, clone, count, variant in entries:
                fields = _export_clone(panel, chain, cdr3, clone, assemble_contigs=preset.assemble_contigs, contig=variant)
                fraction = _release_read_fraction(count / total) if release_export else count / total
                row = number, float(count) if release_export else count, fraction, *fields
                writer.writerow(_INTEGRAL_HIT_SCORE.sub("", row[index]) if integral_score else row[index]
                                for index, integral_score in export_columns)
    return reports
