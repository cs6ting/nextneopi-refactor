"""Find read-supported human V(D)J junctions and count clonotypes."""

from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import ExitStack
import csv
from dataclasses import asdict, dataclass, field, replace
from decimal import Decimal
from functools import cached_property, lru_cache
from itertools import chain as chain_iterators, combinations, islice, pairwise, product
from math import comb
from multiprocessing import get_context
from pathlib import Path
import re

import numpy as np
from pysam import FastxFile
from scipy.special import gammainc
from scipy.stats import binom
import yaml

try:
    from numba import njit
except ImportError:
    njit = None

from .coding_sequence import COMPLEMENT, translate
from .immune_anchor_screen import AnchorScoreScreen
from .immune_batch_score import BatchReadScores, exact_read_geometry, exact_read_trace
from .immune_contig_regions import includes_cdr3
from .immune_contigs import ContigParameters, assemble_contigs
from .immune_quality import MAX_CLONE_SUPPORT, MAX_CONSENSUS_QUALITY, beta_phred, beta_quality_weights, read_quality_island
from .immune_reference import Segment, load_repseqio
from .sequence_inputs import FASTQ_SUFFIXES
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
    "-defaultAnchorPoints": ("refPoints",),
}
_CHAINS = frozenset(("IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"))
_REFERENCE_FIELDS = {"name", "chain", "segment", "sequence", "cdr3_anchor"}
_FASTA_SUFFIXES = (".fa", ".fas", ".fasta", ".fna", ".fa.gz", ".fas.gz", ".fasta.gz", ".fna.gz")
_SEED_LENGTH = 5
_MIN_OVERLAP = 12
_MIN_N_OVERLAP = 5
# Native read/overlap heuristics, frozen at their previous release-preset
# behavior. The public align, partial and extend commands do not receive
# cloneAssemblerParameters or assembleContigs trimming parameters. These
# numbers are not reported cutoffs from the external MiXCR aligner.
_NATIVE_JUNCTION_FLOOR = 12
_NATIVE_JUNCTION_CEILING = 300
_NATIVE_SHORT_J_QUALITY = 20
_NATIVE_EXTENDED_MATE_QUALITY = 15
_NATIVE_STABLE_TARGET_QUALITY = 10
_NATIVE_STABLE_TARGET_WINDOW = 8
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
              HitRules(_READ_SCORING, 50, 0.87, 7, 15, floating_right=False), HitRules(_READ_SCORING, 40, 0.87, 7, 15, floating_left=False, floating_right=False))
_CLONE_HITS = (HitRules(_CLONE_AFFINE, 1, 0.8, 5), HitRules(_CLONE_LINEAR, 25, 0.85, 3),
               HitRules(_CLONE_AFFINE, 1, 0.97, 5), HitRules(_CLONE_LINEAR, 1, 0.97, 5))


def _external_parameters(parameters, overlap, clone, *, align_constant, partial_rounds, contig_factory=None):
    """Keep published settings separate from the native scoring functions.

    KAligner candidate thresholds and downstream combined-hit thresholds have
    similarly named fields. The public CLI passes both to the external library
    without defining how combined hits or partial-index limits are calculated.
    """
    values = []

    def collect(path, section, **defaults):
        for key, default in defaults.items():
            value = section.get(key, default)
            if type(value) not in (int, float, bool, str, type(None)):
                raise ValueError(f"Invalid MiXCR parameter {path}.{key}")
            values.append((f"{path}.{key}", value))

    collect("align.parameters", parameters, vjAlignmentOrder="VThenJ", libraryStructure="Unknown",
            allowNoCDR3PartAlignments=False, allowChimeras=False,
            relativeMinVFR3CDR3Score=0.7, minChimeraDetectionScore=120,
            smartForceEdgeAlignments=True, retriesForPartialAlignments=3, fixSeed=True)
    for gene in (("v", "j", "c") if align_constant else ("v", "j")):
        name = f"{gene}Parameters"
        section = parameters.get(name) or {}
        if not isinstance(section, dict):
            continue
        collect(f"align.parameters.{name}", section, minSumScore=40 if gene == "c" else 60,
                relativeMinScore=0.7 if gene == "v" else 0.97, maxHits=5)
        collect(f"align.parameters.{name}.parameters", section.get("parameters") or {},
                mapperAbsoluteMinScore=1.5, mapperRelativeMinScore=0.7 if gene == "v" else 0.75,
                mapperMatchScore=1.0, mapperMismatchPenalty=-0.1, mapperOffsetShiftPenalty=-0.3,
                mapperMinSeedsDistance=4, mapperMaxSeedsDistance=8 if gene == "j" else 10,
                maxAdjacentIndels=2, alignmentStopPenalty=-1000)
    if partial_rounds:
        collect("assemblePartial.parameters", overlap, kOffset=-7, minimalAlignmentMergeIdentity=0.85,
                maxLeftParts=256000, maxLeftMatches=6144)
        collect("assemblePartial.parameters.mergerParameters", overlap.get("mergerParameters") or {},
                minimalOverlap=20, minimalMatchQualitySum=0)
    collect("assemble.cloneAssemblerParameters", clone, maximalPreClusteringRatio=1.0,
            preClusteringScoreFilteringRatio=2.0, preClusteringCountFilteringRatio=2.0)
    # Both published factories define widths for V, J and C. The native
    # alignments do not implement these external factory width controls.
    for path, factory in (
        ("assemble.cloneAssemblerParameters.cloneFactoryParameters", clone.get("cloneFactoryParameters") or {}),
        ("assembleContigs.cloneFactoryParameters", contig_factory),
    ):
        if factory is None:
            continue
        for gene in ("v", "j", "c"):
            name = f"{gene}Parameters"
            collect(f"{path}.{name}", factory.get(name) or {},
                    maxAlignmentWidthLinear=5, maxAlignmentWidthAffine=500)
    return tuple(values)


@dataclass(frozen=True, slots=True)
class QualityCheck:
    type: str = "AlignmentsDroppedLowQuality"
    upper: float = 0.2
    middle: float = 0.1
    label: str = "Alignments dropped due to low sequence quality"


@dataclass(frozen=True, slots=True)
class Preset:
    name: str
    variable_feature: str
    align_constant: bool
    partial_rounds: int = 2
    allow_partial_alignments: bool = True
    drop_partial: bool = False
    overlapped_only: bool = False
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
    split_by_sample: bool = True
    assemble_contigs: bool = True
    contig_parameters: ContigParameters = ContigParameters()
    align_chains: frozenset[str] = _CHAINS
    read_limit: int | None = None
    group_by_chain: bool = False
    sort_by_sequence: bool = False
    export_chains: frozenset[str] = _CHAINS
    export_fields: tuple[str, ...] = _FIELDS
    export_header: bool = True
    explicit_export_fields: bool = False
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
    mate_quality_merging: str = "MaxSubtraction"
    minimum_partial_overlap: int = _MIN_OVERLAP
    minimum_partial_identity: float = 0.95
    partial_seed_length: int = _MIN_OVERLAP
    max_partial_quality: int = 45
    partial_quality_merging: str = "SumSubtraction"
    read_hits: tuple[HitRules, ...] = _READ_HITS
    clone_hits: tuple[HitRules, ...] = _CLONE_HITS
    contig_hits: tuple[HitRules, ...] = (
        replace(_CLONE_HITS[0], relative_score=0.97), _READ_HITS[1], *_CLONE_HITS[2:]
    )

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
    library_name: str = "default"
    diversity_feature: str = "DRegionWithP"
    joining_feature: str = "JRegionWithP"
    quality_checks: tuple[QualityCheck, ...] = (QualityCheck(),)
    configured_cluster_filter: str = "advanced"
    external_parameters: tuple[tuple[str, object], ...] = ()
    poisson_clustering: bool = False
    terminal_insertion_evidence: bool = False

    @property
    def contig_d_hits(self):
        return self.contig_hits[1]


def _release_preset(name, variable_feature, align_constant):
    return Preset(name, variable_feature, align_constant, v_edge_realign_min_score=35,
                  export_fields=_RELEASE_EXPORT_FIELDS, explicit_export_fields=True,
                  external_parameters=_external_parameters({}, {}, {}, align_constant=align_constant,
                                                           partial_rounds=2, contig_factory={}))


_PRESETS = {
    "exome-seq": _release_preset("exome-seq", "VGeneWithP", False),
    "rna-seq": _release_preset("rna-seq", "VTranscriptWithP", True),
}


def _release_exome_alignment(preset):
    return _release_alignment(preset, "exome-seq")


def _release_alignment(preset, name):
    """Compare only alignment inputs, independent of later stages and I/O."""
    released = _PRESETS[name]
    fields = (
        "variable_feature", "diversity_feature", "joining_feature", "library_name",
        "align_constant", "align_chains", "allow_partial_alignments", "replace_wildcards",
        "read_hits", "minimum_alignment_score", "vj_overlap_window", "alignment_boundary_tolerance",
        "v_edge_realign_min_score", "include_optional_scores", "overlap_paired_reads",
        "minimum_mate_overlap", "minimum_mate_match_quality", "minimum_mate_identity",
        "max_mate_quality", "mate_quality_merging",
    )
    if any(getattr(preset, field) != getattr(released, field) for field in fields):
        return False

    def alignment_parameters(profile):
        return {key: value for key, value in profile.external_parameters if key.startswith("align.")}

    return alignment_parameters(preset) == alignment_parameters(released)


_FEATURE_COLUMNS = {"-nFeature": "nSeq", "-aaFeature": "aaSeq", "-minFeatureQuality": "minQual"}
_FEATURE_GROUPS = {
    "-allNFeatures": ("nSeq",), "-allMinFeaturesQuality": ("minQual",),
    "-allNFeaturesWithMinQuality": ("nSeq", "minQual"), "-allAAFeatures": ("aaSeq",),
}


def _export_features(args, assemble_contigs, spec):
    if not args:
        return _FEATURES if assemble_contigs else ("CDR3",)
    # Boundaries between adjacent framework and CDR regions have two names.
    if len(args) == 2:
        bounds = {name + "Begin": i for i, name in enumerate(_FEATURES)}
        bounds.update({name + "End": i + 1 for i, name in enumerate(_FEATURES)})
        start, stop = (bounds.get(point) for point in args)
        if start is not None and stop is not None and start < stop:
            return _FEATURES[start:stop]
    raise ValueError(f"Unsupported native MiXCR feature bounds {args!r} in {spec}")


def _export_columns(export, preset, spec, assemble_contigs):
    entries = export.get("fields")
    if entries is None:
        # Partial native configuration files without a field list predate the
        # release TSV schema. Both published YAML files specify their fields.
        return _FIELDS
    if not isinstance(entries, list):
        raise ValueError(f"Expected a list of MiXCR export fields in {spec}")
    columns = []
    for entry in entries:
        flag = entry.get("field") if isinstance(entry, dict) else entry
        if not isinstance(flag, str) or not flag:
            raise ValueError(f"Missing MiXCR export field name in {spec}")
        args = entry.get("args") if isinstance(entry, dict) else None
        if args is None:
            args = []
        if not isinstance(args, list) or not all(isinstance(value, str) for value in args):
            raise ValueError(f"Invalid native MiXCR export arguments {args!r} in {spec}")
        if flag in _FEATURE_GROUPS:
            features = _export_features(args, assemble_contigs, spec)
            columns.extend(prefix + feature for feature in features for prefix in _FEATURE_GROUPS[flag])
        elif flag in _FEATURE_COLUMNS and len(args) == 1 and args[0] in _FEATURES:
            columns.append(_FEATURE_COLUMNS[flag] + args[0])
        elif flag in _EXPORT_FIELDS and not args:
            columns.extend(_EXPORT_FIELDS[flag])
        else:
            raise ValueError(f"Unsupported native MiXCR export field {entry!r} in {spec}")
    if not columns:
        raise ValueError(f"MiXCR export requires at least one field in {spec}")
    # ExportDefaultOptions.invoke preserves the requested field list.
    # Duplicate output columns are removed later, after field expansion.
    return tuple(columns)


def _parse_chains(value, spec):
    # RepSeq.io Chains.parse merges names and receptor groups separated by commas.
    names = value.replace(",", " ").split() if isinstance(value, str) else value or ()
    groups = {"ALL": _CHAINS, "TRAD": {"TRA", "TRD"},
              "TR": {"TRA", "TRB", "TRD", "TRG"}, "IG": {"IGH", "IGK", "IGL"}}
    selected = set()
    for name in names:
        key = str(name).upper()
        selected.update(groups.get("TR" if key == "TCR" else key, {key}))
    if not selected or not selected <= _CHAINS:
        raise ValueError(f"Unsupported native MiXCR chain selection in {spec}")
    return frozenset(selected)


def _boolean(mapping, key, default):
    value = mapping.get(key, default)
    if not isinstance(value, bool):
        raise ValueError(f"Expected true or false for MiXCR {key}")
    return value


def _quality_checks(document, preset):
    if "qc" not in document:
        # A partial native override inherits the named preset. A fully
        # supplied pipeline with no QC block schedules no QC command.
        return () if "pipeline" in document else preset.quality_checks
    qc = document["qc"]
    if qc is None:
        return ()
    if not isinstance(qc, dict):
        raise ValueError("Expected a list of MiXCR qc.checks")
    if qc.get("checks") is None:
        return ()
    if not isinstance(qc["checks"], list):
        raise ValueError("Expected a list of MiXCR qc.checks")
    checks = []
    for entry in qc["checks"]:
        if not isinstance(entry, dict) or entry.get("type") != "AlignmentsDroppedLowQuality":
            raise ValueError("Only the release AlignmentsDroppedLowQuality QC configuration is supported")
        defaults = QualityCheck()
        check = QualityCheck(upper=float(entry.get("upper", defaults.upper)),
                             middle=float(entry.get("middle", defaults.middle)),
                             label=entry.get("label", defaults.label))
        if not isinstance(check.label, str) or not 0 <= check.middle <= check.upper <= 1:
            raise ValueError("Invalid MiXCR AlignmentsDroppedLowQuality configuration")
        checks.append(check)
    # CommandQcChecks delegates supports() and check() to mixcr-algo. A
    # mandatory QC stop cannot be implemented from native event counts.
    if _boolean(qc, "errorOnFailedCheck", False) and checks:
        raise ValueError("MiXCR errorOnFailedCheck requires the external MiXCR QC checker")
    return tuple(checks)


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
            floating_right=_boolean(values, "floatingRightBound", fallback.floating_right),
            floating_left=_boolean(values, "floatingLeftBound", fallback.floating_left),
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
    # MiXCRParamsResolver.validateBundle checks unresolved flags after
    # mixins. This workflow supplies only the human species mixin.
    flags = document.get("flags", [])
    if not isinstance(flags, list) or not all(isinstance(flag, str) for flag in flags):
        raise ValueError(f"Invalid MiXCR preset flags in {spec}")
    unresolved = [flag for flag in flags if flag != "species"]
    if unresolved:
        raise ValueError(f"Unresolved MiXCR preset flags in {spec}: {', '.join(unresolved)}")
    validation = document.get("validation")
    if validation is not None and (not isinstance(validation, dict) or validation.get("items")):
        raise ValueError(f"Unsupported external MiXCR preset validators in {spec}")
    pipeline = document.get("pipeline")
    if pipeline is not None and (not isinstance(pipeline, list) or not all(isinstance(step, str) for step in pipeline)
                                 or len(set(pipeline)) != len(pipeline) or not {"align", "assemble", "exportClones"} <= set(pipeline)):
        raise ValueError(f"Expected a full MiXCR analysis preset in {spec}")
    if pipeline is not None:
        unsupported = set(pipeline) - {"align", "assemblePartial", "extend", "assemble", "assembleContigs", "exportClones"}
        if unsupported:
            raise ValueError(f"Unsupported native MiXCR analysis steps in {spec}: {sorted(unsupported)}")
        for step in pipeline:
            # Native overrides may omit a block to inherit the named preset.
            # An explicitly null block cannot supply a scheduled command.
            if step in document and not isinstance(document[step], dict):
                raise ValueError(f"Expected MiXCR {step} parameters in {spec}")
    alignment = document.get("align") or {}
    library_name = alignment.get("libraryName", preset.library_name)
    if not isinstance(library_name, str) or "/" in library_name or "\\" in library_name:
        raise ValueError("MiXCR libraryName must be a library name, not a path")
    library_name = re.sub(r"\.json(?:\.gz)?$", "", library_name)
    if not library_name or library_name in {".", ".."}:
        raise ValueError("Missing MiXCR libraryName")
    if str(alignment.get("species") or "").strip().lower() not in {"", "human", "hsa", "hs", "homo sapiens", "homosapiens", "9606"}:
        raise ValueError("Native immune analysis is limited to human references")
    if (any(alignment.get(key) for key in ("tagPattern", "headerExtractors", "sampleTable", "tagsValidations",
                                           "tagTransformationSteps"))
            or _boolean(alignment, "readIdAsCellTag", False)):
        raise ValueError("This native MiXCR workflow requires untagged, single-sample FASTQ input")
    if alignment.get("weightPatternInReadDescription") is not None:
        raise ValueError("This native MiXCR workflow supports unit read weights only")
    read_limit = alignment.get("limit")
    if read_limit is not None and (type(read_limit) is not int or read_limit < 0):
        raise ValueError(f"Invalid MiXCR align.limit in {spec}")
    replace_wildcards = alignment.get("replaceWildcards", preset.replace_wildcards)
    if not isinstance(replace_wildcards, bool):
        raise ValueError(f"Invalid MiXCR replaceWildcards {replace_wildcards!r} in {spec}")
    overlap_paired_reads = alignment.get("overlapPairedReads", preset.overlap_paired_reads)
    if not isinstance(overlap_paired_reads, bool):
        raise ValueError(f"Invalid MiXCR overlapPairedReads {overlap_paired_reads!r} in {spec}")
    parameters = alignment.get("parameters") or {}
    diversity_feature = (parameters.get("dParameters") or {}).get("geneFeatureToAlign", preset.diversity_feature)
    joining_feature = (parameters.get("jParameters") or {}).get("geneFeatureToAlign", preset.joining_feature)
    constant = parameters.get("cParameters") or {}
    if (diversity_feature not in {"DRegion", "DRegionWithP"}
            or joining_feature not in {"JRegion", "JRegionWithP"}
            or isinstance(constant, dict) and constant.get("geneFeatureToAlign", "CExon1") != "CExon1"):
        raise ValueError("Unsupported D, J or C feature for the native human MiXCR presets")
    partial = document.get("assemblePartial") or {}
    allow_partial = parameters.get("allowPartialAlignments", preset.allow_partial_alignments)
    drop_partial = partial.get("dropPartial", preset.drop_partial)
    overlapped_only = partial.get("overlappedOnly", preset.overlapped_only)
    repeats = partial.get("repeats", preset.partial_rounds)
    if pipeline is not None and "assemblePartial" not in pipeline:
        repeats = 0
    if type(repeats) is not int or repeats < 0:
        raise ValueError(f"Invalid MiXCR assemblePartial.repeats in {spec}")
    if not all(isinstance(value, bool) for value in (allow_partial, drop_partial, overlapped_only)):
        raise ValueError(f"Invalid MiXCR allowPartialAlignments, dropPartial or overlappedOnly in {spec}")
    if repeats > 1 and overlapped_only:
        raise ValueError("Native overlappedOnly supports a single assemblePartial round")
    overlap = partial.get("parameters") or {}
    mate_merger = parameters.get("mergerParameters") or {}
    partial_merger = overlap.get("mergerParameters") or {}
    if parameters.get("readsLayout", "Opposite") != "Opposite":
        raise ValueError("Native paired MiXCR input requires readsLayout=Opposite")
    if mate_merger.get("identityType", "MinimalQualityWeighted") != "MinimalQualityWeighted":
        raise ValueError("The native paired-read merger requires MinimalQualityWeighted identity")
    if repeats and (partial_merger.get("identityType", "Unweighted") != "Unweighted"
                    or partial_merger.get("partsLayout", "CollinearDirect") != "CollinearDirect"):
        raise ValueError("The native partial merger requires Unweighted identity and CollinearDirect layout")
    assembly = document.get("assemble") or {}
    # No cell or molecule tags reach this path. As in CommandAssemble,
    # consensus settings alone do not activate barcode consensus assembly.
    _boolean(assembly, "cellLevel", False)
    if repeats:
        _boolean(partial, "cellLevel", False)
    clone = assembly.get("cloneAssemblerParameters") or {}
    if any(_boolean(clone, key, False) for key in ("separateByV", "separateByJ", "separateByC")):
        raise ValueError("This native workflow assembles by CDR3 without separateByV/J/C")
    if clone.get("postFilters"):
        raise ValueError("Unsupported native MiXCR clone postFilters")
    clustering = clone.get("cloneClusteringParameters", {})
    correction = (clustering or {}).get("clusteringFilter") or {}
    default_filter = ("relativeConcentration" if "specificMutationProbability" in correction
                      else preset.configured_cluster_filter)
    cluster_filter = correction.get("type", default_filter)
    read_hits = _hit_rules(parameters, preset.read_hits)
    clone_hits = _hit_rules(clone.get("cloneFactoryParameters") or {}, preset.clone_hits)
    contigs = document.get("assembleContigs") or {}
    assemble_contigs = "assembleContigs" in pipeline if pipeline is not None else preset.assemble_contigs
    if assemble_contigs and assembly.get("clnaOutput") is not None and not _boolean(assembly, "clnaOutput", True):
        raise ValueError(f"MiXCR assembleContigs requires assemble.clnaOutput=true in {spec}")
    contig_factory = contigs.get("cloneFactoryParameters", {})
    contig_hits = clone_hits
    if assemble_contigs and contig_factory is not None:
        # The two release presets set a distinct V cutoff for the contig factory.
        # A null factory instead reuses the initial clone factory unchanged.
        v, _, j, c = clone_hits
        if "cloneFactoryParameters" not in contigs:
            v = replace(v, relative_score=preset.contig_hits[0].relative_score)
        contig_hits = _hit_rules(contig_factory, (v, read_hits[1], j, c))
    extension = document.get("extend") or {}
    if (pipeline is None or "extend" in pipeline) and (
            extension.get("vAnchor", "CDR3Begin") not in {"CDR3Begin", "FR3End"}
            or extension.get("jAnchor", "FR4Begin") not in {"FR4Begin", "CDR3End"}):
        raise ValueError("Native TCR extension requires the CDR3Begin and FR4Begin anchors")
    export = document.get("exportClones") or {}
    if clone.get("assemblingFeatures", ["CDR3"]) != ["CDR3"] or (
        export.get("splitFilesBy", ["chain"]) not in ([], ["chain"])
    ):
        raise ValueError(f"Native clonotype export requires CDR3 assembly and supports optional chain splitting: {spec}")
    if export.get("groupClonesBy", []) not in ([], ["chain"]):
        raise ValueError(f"Unsupported native MiXCR clone grouping in {spec}")
    if export.get("filterOutCloneGroups"):
        raise ValueError("Clone group filters require group assignments unavailable for these two bulk presets")
    if clustering and (clustering.get("searchParameters", "twoMismatchesOrIndels") != "twoMismatchesOrIndels"
                       or cluster_filter not in {"advanced", "relativeConcentration"}):
        raise ValueError(f"Unsupported native MiXCR clone clustering policy in {spec}")
    cluster = clustering or {}
    v_edge_minimum = (parameters.get("vParameters") or {}).get(
        "edgeRealignmentMinScoreOverride", preset.v_edge_realign_min_score)
    adapted = replace(
        preset,
        library_name=library_name,
        diversity_feature=diversity_feature,
        joining_feature=joining_feature,
        quality_checks=_quality_checks(document, preset),
        configured_cluster_filter=cluster_filter,
        external_parameters=_external_parameters(
            parameters, overlap, clone, align_constant=parameters.get("cParameters", preset.align_constant) not in (None, False),
            partial_rounds=repeats, contig_factory=contig_factory if assemble_contigs else None),
        sort_by_sequence=_boolean(assembly, "sortBySequence", preset.sort_by_sequence),
        variable_feature=(parameters.get("vParameters") or {}).get("geneFeatureToAlign", preset.variable_feature),
        align_constant=parameters.get("cParameters", preset.align_constant) not in (None, False),
        partial_rounds=repeats,
        allow_partial_alignments=allow_partial,
        drop_partial=drop_partial,
        overlapped_only=overlapped_only,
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
        add_cluster_reads=_boolean(clone, "addReadsCountOnClustering", preset.add_cluster_reads),
        filter_out_of_frame=_boolean(export, "filterOutOfFrames", preset.filter_out_of_frame),
        filter_stops=_boolean(export, "filterStops", preset.filter_stops),
        split_chains=bool(export["splitFilesBy"]) if "splitFilesBy" in export else preset.split_chains,
        split_by_sample=_boolean(alignment, "splitBySample", preset.split_by_sample),
        assemble_contigs=assemble_contigs,
        contig_parameters=ContigParameters.from_preset(contigs.get("parameters") or {}) if assemble_contigs
                          else preset.contig_parameters,
        align_chains=_parse_chains(alignment.get("chains", "ALL"), spec),
        read_limit=read_limit,
        group_by_chain=bool(export.get("groupClonesBy")),
        export_chains=_parse_chains(export.get("chains", "ALL"), spec),
        export_fields=_export_columns(export, preset, spec, assemble_contigs),
        export_header=not _boolean(export, "noHeader", False),
        explicit_export_fields=export.get("fields") is not None,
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
        mate_quality_merging=mate_merger.get("qualityMergingAlgorithm", preset.mate_quality_merging),
        minimum_partial_overlap=int(overlap.get("minimalAssembleOverlap", preset.minimum_partial_overlap)),
        minimum_partial_identity=float(partial_merger.get("minimalIdentity", preset.minimum_partial_identity)),
        partial_seed_length=int(overlap.get("kValue", preset.partial_seed_length)),
        max_partial_quality=int(partial_merger.get("maxQuality", preset.max_partial_quality)),
        partial_quality_merging=partial_merger.get("qualityMergingAlgorithm", preset.partial_quality_merging),
        read_hits=read_hits,
        clone_hits=clone_hits,
        contig_hits=contig_hits,
        minimum_alignment_score=float(parameters.get("minSumScore", preset.minimum_alignment_score)),
        vj_overlap_window=int(parameters.get("vjOverlapWindow", preset.vj_overlap_window)),
        alignment_boundary_tolerance=int(parameters.get("alignmentBoundaryTolerance",
                                                        preset.alignment_boundary_tolerance)),
        v_edge_realign_min_score=None if v_edge_minimum is None else float(v_edge_minimum),
        include_optional_scores=tuple(kind for kind in "DC" if _boolean(parameters, f"include{kind}Score", True)),
        cluster_clones=clustering is not None,
        cluster_depth=int(cluster.get("searchDepth", preset.cluster_depth)),
        cluster_n_mutations=int(cluster.get("allowedMutationsInNRegions", preset.cluster_n_mutations)),
        cluster_mutation_probability=(float(correction.get("specificMutationProbability", preset.cluster_mutation_probability))
                                      if cluster_filter == "relativeConcentration" else None),
        cluster_correction_power=float(correction.get("correctionPower", preset.cluster_correction_power)),
        cluster_substitution_rate=float(correction.get("backgroundSubstitutionRate", preset.cluster_substitution_rate)),
        cluster_indel_rate=float(correction.get("backgroundIndelRate", preset.cluster_indel_rate)),
    )
    # Both released profiles specify advanced. Its implementation is external.
    # Preserve the established native approximation for this exact set of
    # clustering settings, independently of whether the YAML was expanded.
    # Custom advanced rates/depths retain their existing binomial-tail path.
    # An omitted filter inherits the preset's advanced settings. It does
    # not cancel a custom search depth or N-region mutation limit.
    if (cluster_filter == preset.configured_cluster_filter
            and correction.keys() <= {"type", "correctionPower", "backgroundSubstitutionRate", "backgroundIndelRate"}
            and adapted.cluster_depth == preset.cluster_depth
            and adapted.cluster_n_mutations == preset.cluster_n_mutations
            and adapted.cluster_correction_power == preset.cluster_correction_power
            and adapted.cluster_substitution_rate == preset.cluster_substitution_rate
            and adapted.cluster_indel_rate == preset.cluster_indel_rate):
        adapted = replace(adapted, cluster_mutation_probability=preset.cluster_mutation_probability)
    if assemble_contigs:
        settings = contigs.get("parameters") or {}
        if settings.get("assemblingRegions") is not None:
            if not includes_cdr3(adapted.contig_parameters.assembling_regions):
                raise ValueError(f"MiXCR assemblingRegions must fully include CDR3 in {spec}")
        elif adapted.contig_parameters.post_filter != "NoFiltering" or settings.get("useOnlyFullAlignments") is not None:
            raise ValueError(f"MiXCR contig post-filter or useOnlyFullAlignments requires assemblingRegions in {spec}")
    quality_mergers = {"MaxSubtraction", "SumSubtraction"}
    if (adapted.mate_quality_merging not in quality_mergers
            or adapted.partial_rounds and adapted.partial_quality_merging not in quality_mergers):
        raise ValueError(f"Unsupported native MiXCR qualityMergingAlgorithm in {spec}")
    if ((adapted.trim_quality > 0 and adapted.trim_window <= 0)
            or adapted.partial_rounds < 0 or adapted.minimum_n_overlap < 0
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
    fallback: "Junction | None" = field(default=None, repr=False, compare=False)
    source_bundles: int = 1


@dataclass(frozen=True, slots=True)
class ExtensionCandidate:
    """An incomplete bundle with observed V and J support, before imputation."""

    reads: tuple[Read, ...]
    merged: Read | None
    partial: Partial | None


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
    extended_bases: tuple[int, int] = (0, 0)
    joined_partials: bool = False
    rna_merged_reverse: bool | None = None
    source_bundles: int = 1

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
    # One bit per reference position in native V/J calls. Alternate alignments
    # discarded by the native aligner are not available for this union.
    guide_coverage: dict[tuple[str, str], int] = field(default_factory=dict)
    # Receipt-only provenance. No read identifiers, sequences or per-read
    # history are needed to follow support through a multi-level cluster.
    rescued_same_sequence: int = field(default=0, repr=False, compare=False)
    rescued_neighbor: int = field(default=0, repr=False, compare=False)

    # Two independent partial alignments yield one consensus observation.
    # Keep original bundle multiplicity separate from assembly support.
    partial_pairs: int = 0
    rna_merged_reverse: bool | None = None
    mapped_partials: int = 0
    terminal_support: int = 0
    mate_support: int = 0
    # Extra sources beyond two in a multi-round assembly.
    additional_bundles: int = 0

    @property
    def source_count(self):
        return (self.count + self.partial_pairs + self.additional_bundles + self.mapped_partials
                + self.terminal_support + self.mate_support)

    def record_observation(self, source_bundles: int) -> None:
        """Count one consensus and its disjoint input bundles independently."""
        if type(source_bundles) is not int or source_bundles < 1:
            raise ValueError("An observation must have at least one source bundle")
        self.count += 1
        if source_bundles > 1:
            self.partial_pairs += 1
            self.additional_bundles += source_bundles - 2

    def add(self, junction: Junction, *, corrected_cdr3: str | None = None, mapped: bool = False) -> None:
        bundles = junction.source_bundles
        if junction.joined_partials and bundles == 1:
            bundles = 2
        self.record_observation(bundles)
        self.rna_merged_reverse = junction.rna_merged_reverse if self.count == 1 and not mapped else None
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
            if kind in ("V", "J") and isinstance(hit, Hit) and 0 <= hit.ref_start < hit.ref_stop <= len(hit.segment.sequence):
                guide = kind, hit.segment.name
                covered = ((1 << (hit.ref_stop - hit.ref_start)) - 1) << hit.ref_start
                self.guide_coverage[guide] = self.guide_coverage.get(guide, 0) | covered
            if kind in ("V", "J") and not mapped and corrected_cdr3 is None:
                if kind not in self.core_vj_scores:
                    self.core_vj_scores[kind] = Counter()
                self.core_vj_scores[kind][key] += 1

    def merge(self, other) -> None:
        self.count += other.count
        self.partial_pairs += other.partial_pairs
        self.additional_bundles += other.additional_bundles
        self.mapped_partials += other.mapped_partials
        self.terminal_support += other.terminal_support
        self.mate_support += other.mate_support
        self.rna_merged_reverse = None
        self.rescued_same_sequence += other.rescued_same_sequence
        self.rescued_neighbor += other.rescued_neighbor
        self.fragments.update(other.fragments)
        self.verified_truncated_v_reads += other.verified_truncated_v_reads
        self.overlap_seed_contexts.update(other.overlap_seed_contexts)
        self.constant_reads.update(other.constant_reads)
        self.imputed_joining_scores.update(other.imputed_joining_scores)
        for guide, covered in other.guide_coverage.items():
            self.guide_coverage[guide] = self.guide_coverage.get(guide, 0) | covered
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


def _reference_segments(path, preset, report=None):
    if path.name.endswith((".json", ".json.gz", ".jar")):
        # CommandAlign excludes wildcard features extracted from the library.
        # A preselected native TSV may instead use N to mask part of a segment.
        for segment in load_repseqio(path, preset.variable_feature, align_constant=preset.align_constant,
                                     diversity_feature=preset.diversity_feature, joining_feature=preset.joining_feature,
                                     chains=preset.align_chains, library_name=preset.library_name, report=report):
            if "N" not in segment.sequence:
                # V fallback is resolved globally inside load_repseqio. The
                # TSV feature selector below applies only to pre-extracted rows.
                yield "", segment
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
        self.check_rna_seeds = (path.name.endswith((".jar", ".json", ".json.gz"))
                                and _release_alignment(preset, "rna-seq"))
        self.by_chain = defaultdict(list)
        self.segments = {}
        self.read_rules = dict(zip("VDJC", preset.read_hits, strict=True))
        self.clone_rules = dict(zip("VDJC", preset.clone_hits, strict=True))
        references = {}
        self.reference_report = {"source": "preselected_tsv", "requested_v_feature": preset.variable_feature}
        for feature, segment in _reference_segments(path, preset, self.reference_report):
            if (segment.chain not in _CHAINS or segment.kind not in {"V", "D", "J", "C"}
                    or not segment.sequence or set(segment.sequence) - set("ACGTN")):
                raise ValueError(f"Invalid immune reference segment: {segment.name}")
            if segment.chain not in preset.align_chains:
                continue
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
        self.reference_report["indexed_segments"] = {
            f"{chain}/{kind}": len(segments) for (chain, kind), segments in sorted(self.by_chain.items())
        }
        for kind in "VJ":
            if not any((chain, kind) in self.by_chain for chain in _CHAINS):
                raise ValueError(f"No {kind} genes to align in {path}")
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
        self.seed_table = self.seed_index.batch_table(self.batch_scores.library)
        self._anchor_candidates = None
        if self.anchor_screen is not None:
            self._anchor_candidates = lru_cache(maxsize=512)(self._screen_read)
            self._paired_flags = lru_cache(maxsize=512)(self._screen_pair)
            self._purpose_read_groups = lru_cache(maxsize=512)(self._scope_read_groups)
            self._scoped_scores = lru_cache(maxsize=512)(self._score_groups)
        self.hits = lru_cache(maxsize=512)(self._hits)
        self.read_groups = lru_cache(maxsize=512)(self._read_groups)

    def _eligible_read_segments(self, sequence):
        return self.seed_index.select(sequence, self.seed_table)

    def _screen_read(self, sequence):
        candidates = self._eligible_read_segments(sequence)
        return candidates, self.anchor_screen.j_flags(sequence, candidates)

    def _screen_pair(self, sequence):
        candidates, j_flags = self._anchor_candidates(sequence)
        return self.anchor_screen.scope_flags(sequence, candidates, j_flags, paired=True)

    def _can_pair(self, sequence):
        return self._anchor_candidates is None or bool(self._paired_flags(sequence))

    def _scope_read_groups(self, sequence, paired, partial=False):
        eligible, j_flags = self._anchor_candidates(sequence)
        flags = (self._paired_flags(sequence) if paired else
                 self.anchor_screen.scope_flags(sequence, eligible, j_flags, paired=False, partial=partial))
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
        # Only surviving segment indices are read below. Inactive lanes may
        # be omitted when an anchor screen retained only short J segments.
        batch_scores, eligible = self.batch_scores.scores(
            sequence, eligible, full_candidates=full_candidates, selected_only=full_candidates is not None,
        )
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
                        if (stop > len(sequence)
                                or not _NATIVE_JUNCTION_FLOOR <= stop - left.anchor <= _NATIVE_JUNCTION_CEILING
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

    def _select_junction(self, candidates, rna, *, pair=None):
        tied = []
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
            if pair is not None and (best_rank is None or rank >= best_rank):
                if rank != best_rank:
                    tied.clear()
                tied.append((chain, oriented, left, right))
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
        if ambiguous and pair is not None:
            supported = _resolve_rna_v_tie(tied, pair, self.read_rules["V"])
            if supported is not None:
                return self._select_junction((supported,), rna)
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

    def junction(self, read: Read, *, rna: bool, short_terminal_j=False, mate=None):
        """Find a supported V/J junction and assign optional D/C hits."""
        overlaps = []
        projected = []
        primary = self._junction_candidates(read, overlaps, projected, short_terminal_j)
        pair = (read, mate) if rna and mate is not None else None
        result, ambiguous = self._select_junction(primary, rna, pair=pair)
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
        projected = (getattr(self, "_anchor_candidates", None) is not None
                     and getattr(self, "seeded_dna_validation", False) is True)
        for read in reads:
            for oriented in dict.fromkeys((read, read.reverse())):
                groups = (self._purpose_read_groups(oriented.sequence, False, True) if projected
                          else self._groups_for(oriented.sequence, paired=False))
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

    def tcr_candidates(self, reads):
        """Retain observed TCR hit pairs without filling in missing bases."""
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
                    right = [hit for hit in groups.get(right_key) if hit.score >= self.preset.minimum_extend_j_score]
                    if right:
                        yield oriented, chain, left, right

    def extend_tcr(self, reads: tuple[Read, ...], *, rna: bool):
        """Complete a missing conserved CDR3 edge when its germline is unambiguous."""
        extensions = {}
        verify_observed = rna and getattr(self, "recover_rna_support", False) is True
        unsupported = set()
        for oriented, chain, left, right in self.tcr_candidates(reads):
            prefix = self._anchor_extension(left, oriented, before=True)
            if prefix is None:
                continue
            suffix = self._anchor_extension(right, oriented, before=False)
            if suffix is None or not (prefix or suffix):
                continue
            if self.seeded_validator is not None:
                observed_v, observed_j = left[0], right[0]
                if not _observed_vj_supported(self, oriented, observed_v, observed_j):
                    if len(reads) != 2:
                        continue
                    mate = next(_disjoint_mates(oriented, reads), None)
                    if mate is None:
                        continue
                    partner, upstream = mate
                    groups = self._read_groups(partner.sequence, detailed=True)
                    if upstream:
                        observed_v = _paired_hit(observed_v, groups, upstream)
                    else:
                        observed_j = _paired_hit(observed_j, groups, upstream)
                    if not _observed_vj_supported(self, oriented, observed_v, observed_j):
                        continue
            quality = (self.preset.extension_quality,)
            target = Read(prefix + oriented.sequence + suffix,
                          quality * len(prefix) + oriented.quality + quality * len(suffix))
            junction = self.junction(target, rna=rna)
            if junction is not None and junction.chain == chain:
                junction.extended_bases = len(prefix), len(suffix)
                if suffix:
                    chosen = junction.calls["J"].segment.name
                    observed = next((hit for hit in right if hit.segment.name == chosen), None)
                    if observed is not None:
                        junction.imputed_joining_score = chosen, observed.score
                # Filled bases cannot contribute evidence for the pre-extension score.
                # Keep conflicting keys visible even when one lacks enough support.
                if verify_observed and not _observed_vj_supported(self, oriented, left[0], right[0]):
                    unsupported.add(junction.key)
                    continue
                previous = extensions.get(junction.key)
                if previous is None or junction.rank > previous.rank:
                    extensions[junction.key] = junction
        if len(extensions.keys() | unsupported) != 1 or not extensions:
            return None
        return next(iter(extensions.values()))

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


def _merge_mate_overlap(first, second, length, preset):
    return _merge_reads(first, second, length, max_quality=preset.max_mate_quality,
                        sum_equal=preset.mate_quality_merging == "SumSubtraction",
                        zero_wildcard_quality=preset.replace_wildcards)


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
    merged = _merge_mate_overlap(first, reverse, length, preset)
    # Only the two outer read tips map unambiguously to the pre-trim insert.
    if not first.trimmed_tips[1] and not reverse.trimmed_tips[0]:
        return replace(merged, trimmed_tips=(first.trimmed_tips[0], reverse.trimmed_tips[1]))
    return merged


def _partial_overlaps(partials: list[Partial], panel: GermlinePanel, *, min_n_overlap: int = _MIN_N_OVERLAP,
                      min_n_share: float = 0,
                      rounds: int = 1, minimum_overlap: int = _MIN_OVERLAP, seed_length: int = _MIN_OVERLAP,
                      identity: float = 1, max_quality: int = 45, drop_partial: bool = False,
                      stats=None, unmerged=None):
    if stats is not None:
        stats.overlaps_by_round = [0] * rounds
        parts_by_kind = Counter(part.hit.segment.kind for part in partials if isinstance(part, Partial))
        stats.v_partial = parts_by_kind["V"]
        stats.j_partial = parts_by_kind["J"]
        stats.drop_partial = drop_partial
    for index in range(rounds):
        if not partials:
            break
        if stats is not None:
            stats.partial_rounds_executed += 1
        recovered, partials = _assemble_partial_round(partials, panel, min_n_overlap, min_n_share,
                                                     minimum_overlap, seed_length, identity, max_quality)
        if stats is not None:
            stats.overlaps_by_round[index] = len(recovered)
        yield from recovered
        # With dropPartial no unresolved half remains for the next round.
        if drop_partial:
            break
    if unmerged is not None:
        # Expose the unresolved objects even when the caller must discard
        # them, so a policy drop is distinguishable from a successful pair.
        unmerged.extend(partials)


def _partial_matches(partials, seed_length, minimum_overlap, min_n_overlap, min_n_share):
    """Index V-side offsets first, then probe the index with J-side reads.

    The CLI exposes this two-pass order, not the PartialAlignmentsAssembler
    seed-placement or conflict rules. Keep the native exact-seed candidates.
    """
    left_index = defaultdict(list)
    for number, part in enumerate(partials):
        if part.hit.segment.kind != "V":
            continue
        sequence = part.read.sequence
        for offset in range(len(sequence) - max(seed_length, minimum_overlap) + 1):
            # The actual right boundary can only reduce this upper bound.
            possible = len(sequence) - max(part.template_edge, offset)
            if possible < min_n_overlap or possible < min_n_share * (len(sequence) - offset):
                continue
            seed = sequence[offset:offset + seed_length]
            if "N" not in seed:
                left_index[part.hit.segment.chain, seed].append((number, offset))

    # Share a list of right-hand candidates for each seed rather than
    # materializing the Cartesian product for replicate fragments.
    matched = defaultdict(list)
    for number, part in enumerate(partials):
        if part.hit.segment.kind == "J":
            key = part.hit.segment.chain, part.read.sequence[:seed_length]
            if key in left_index:
                matched[key].append(number)
    by_left = defaultdict(list)
    for key, right_numbers in matched.items():
        for number, offset in left_index[key]:
            by_left[number].append((offset, right_numbers))
    return by_left


def _assemble_partial_round(partials, panel, min_n_overlap, min_n_share, minimum_overlap, seed_length, identity,
                            max_quality):
    if getattr(panel, "seeded_dna_validation", False) is True:
        from . import immune_dna_evidence
        from .immune_dna_recovery import DnaPartial

        if (partials and isinstance(partials[0], DnaPartial)
                and immune_dna_evidence.supports_round(panel, min_n_overlap, min_n_share, minimum_overlap,
                                                       seed_length, identity, max_quality)):
            return immune_dna_evidence.assemble_round(partials, panel)

    @lru_cache(maxsize=8192)
    def align_target(sequence):
        # V/J placement uses the bases. Read qualities are restored from each
        # actual merged fragment before it contributes to a clone.
        return panel.junction(Read(sequence, (40,) * len(sequence)), rna=panel.preset.align_constant)

    by_left = _partial_matches(partials, seed_length, minimum_overlap, min_n_overlap, min_n_share)
    used = set()
    recovered = []
    for left_index, left in enumerate(partials):
        if left_index not in by_left:
            continue
        left_length = len(left.read.sequence)
        candidates = []
        # Preserve native candidate and tie order independently of the order
        # in which the second pass encountered the matching J-side seeds.
        for offset, right_numbers in sorted(by_left[left_index], key=lambda item: item[0]):
            overlap = left_length - offset
            for right_index_value in right_numbers:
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
                merged = _merge_reads(left.read, right.read, overlap, max_quality=max_quality,
                                      sum_equal=panel.preset.partial_quality_merging == "SumSubtraction")
                if not _NATIVE_JUNCTION_FLOOR <= len(merged.sequence) <= _NATIVE_JUNCTION_CEILING:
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
            if (getattr(panel, "seeded_validator", None) is not None
                    and not panel.seeded_validator.supports(target.sequence, *aligned.key)):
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
        track_sources = (getattr(panel, "count_join_sources", False) is True
                         or getattr(panel, "check_rna_seeds", False) is True)
        sources = left.source_bundles + partials[best_index].source_bundles if track_sources else 1
        recovered.append(replace(best, read=Read(best.read.sequence, qualities), target=oriented,
                                 calls=best.calls.copy(), joined_partials=track_sources,
                                 source_bundles=sources))
    return recovered, [part for index, part in enumerate(partials) if index not in used]


def _record_read(record, preset: Preset) -> Read:
    return _decode_read(record.sequence, record.quality, preset)


def _decode_read(sequence, quality, preset):
    quality = (tuple(ord(value) - 33 for value in quality) if quality is not None
               else (40,) * len(sequence))
    sequence = "".join(base if base in _BASES else "N" for base in sequence.upper())
    start, stop = read_quality_island(quality, preset.trim_quality, preset.trim_window)
    return Read(sequence[start:stop], quality[start:stop], (sequence[:start], sequence[stop:]))


def _low_quality_positions(read: Read, threshold: int) -> tuple[int, ...]:
    return tuple(i for i, (base, score) in enumerate(zip(read.sequence, read.quality, strict=True))
                 if base not in _BASES or score < threshold)


@dataclass(slots=True)
class AssemblyCounts:
    """Observed native events. None of these infer a MiXCR QC verdict."""

    input_bundles: int = 0
    overlaps_by_round: list[int] = field(default_factory=list)
    direct_junctions: int = 0
    rejected_low_quality: int = 0
    deferred_junctions: int = 0
    rescued_junctions: int = 0
    partial_rounds_executed: int = 0
    extension_candidates: int = 0
    extension_attempts: int = 0
    extension_consumed: int = 0
    extension_discarded: int = 0
    extension_only: int = 0
    read_trimming: dict[str, Counter] = field(default_factory=dict)
    extended_v: int = 0
    extended_j: int = 0
    extended_both: int = 0
    extended_v_bases: int = 0
    extended_j_bases: int = 0
    complete: int = 0
    v_partial: int = 0
    j_partial: int = 0
    suppressed_terminal: int = 0
    suppressed_non_overlap: int = 0
    drop_partial: bool = False
    clone_flow: dict[str, Counter] = field(default_factory=dict)
    exported_groups: dict[str, dict] = field(default_factory=dict)
    rescued_same_sequence: int = 0
    rescued_neighbor: int = 0
    dna_recovery: dict = field(default_factory=dict)

    def record_rescue(self, clone, *, same_sequence):
        self.rescued_junctions += 1
        if same_sequence:
            self.rescued_same_sequence += 1
            clone.rescued_same_sequence += 1
        else:
            self.rescued_neighbor += 1
            clone.rescued_neighbor += 1

    def record_cluster_support(self, stage, clones):
        """Count support at this boundary, before contig splitting or export."""
        reads = n_clones = same = neighbor = 0
        for clone in clones:
            n_clones += 1
            reads += clone.count
            same += clone.rescued_same_sequence
            neighbor += clone.rescued_neighbor
        self.record(stage, reads, n_clones)
        # One accepted junction contributes exactly one unit of support.
        # Direct includes completed overlaps and extensions accepted as-is.
        totals = self.clone_flow[stage]
        totals["direct"] += reads - same - neighbor
        totals["rescued_same_sequence"] += same
        totals["rescued_neighbor"] += neighbor

    def record_reads(self, reads):
        # Count each end separately, but count a paired bundle only once
        # for processed-read totals in the alignment and assembly reports.
        for index, read in enumerate(reads, 1):
            name = f"R{index}"
            if name not in self.read_trimming:
                self.read_trimming[name] = Counter()
            counts = self.read_trimming[name]
            left, right = map(len, read.trimmed_tips)
            counts["reads"] += 1
            counts["input_bases"] += len(read.sequence) + left + right
            counts["trimmed_reads"] += int(bool(left or right))
            counts["left_trimmed_bases"] += left
            counts["right_trimmed_bases"] += right
            counts["retained_bases"] += len(read.sequence)
            counts["empty_after_trimming"] += int(not read.sequence)

    def record(self, stage, reads, clones=1):
        if stage not in self.clone_flow:
            self.clone_flow[stage] = Counter()
        self.clone_flow[stage]["clones"] += clones
        self.clone_flow[stage]["reads"] += reads

    def partial_report(self):
        # CommandAssemblePartial subtracts one processed read for each overlap.
        # Unpaired evidence can be dropped without changing that denominator.
        v, j, processed = self.v_partial, self.j_partial, self.input_bundles
        for number, pairs in enumerate(self.overlaps_by_round, 1):
            yield {
                "round": number, "processed_before": processed, "processed_after": processed - pairs,
                "searched": number <= self.partial_rounds_executed,
                "v_parts": v, "j_parts": j, "pairs": pairs, "unmerged": v + j - 2 * pairs,
                "discarded_unmerged": v + j - 2 * pairs if self.drop_partial else 0,
            }
            processed -= pairs
            v, j = (0, 0) if self.drop_partial else (v - pairs, j - pairs)

    def report(self):
        return {
            "input_bundles": self.input_bundles,
            **({"dna_recovery": self.dna_recovery} if self.dna_recovery else {}),
            "read_trimming": {name: dict(events) for name, events in self.read_trimming.items()},
            "extensions": {
                "candidates": self.extension_candidates,
                "consumed_by_overlap": self.extension_consumed,
                "discarded_by_partial_policy": self.extension_discarded,
                "attempted_after_partial": self.extension_attempts,
                "junctions": self.extended_v + self.extended_j - self.extended_both,
                "v": self.extended_v, "j": self.extended_j, "both": self.extended_both,
                "v_bases": self.extended_v_bases, "j_bases": self.extended_j_bases,
            },
            "overlaps_by_round": self.overlaps_by_round.copy(),
            "processed_after_partial": self.input_bundles - sum(self.overlaps_by_round),
            "processed_after_extension": self.input_bundles - sum(self.overlaps_by_round),
            "direct_junctions": self.direct_junctions,
            "rejected_low_quality": self.rejected_low_quality,
            "deferred_junctions": self.deferred_junctions,
            "rescued_junctions": self.rescued_junctions,
            "rescued_same_sequence": self.rescued_same_sequence,
            "rescued_neighbor": self.rescued_neighbor,
            "unmapped_deferred_junctions": self.deferred_junctions - self.rescued_junctions,
            "evidence": {
                "complete": self.complete, "v_partial": self.v_partial, "j_partial": self.j_partial,
                "extension_only_candidates": self.extension_only,
                "no_junction_or_partial": (self.input_bundles - self.complete - self.v_partial
                                           - self.j_partial - self.extension_only
                                           + self.dna_recovery.get("alternative_partials", 0)),
                "suppressed_terminal": self.suppressed_terminal,
                "suppressed_non_overlap": self.suppressed_non_overlap,
            },
            "partial_rounds": list(self.partial_report()),
            "clone_flow": {stage: dict(events) for stage, events in self.clone_flow.items()},
            "export_files": self.exported_groups.copy(),
        }


def _accept_or_defer(junction, counts, deferred, quality_threshold, max_bad_fraction, stats=None):
    bad = _low_quality_positions(junction.read, quality_threshold)
    if not bad:
        counts[junction.chain].setdefault(junction.read.sequence, Clone()).add(junction)
        if stats is not None:
            stats.direct_junctions += 1
    elif len(bad) <= max_bad_fraction * len(junction.read.sequence):
        deferred.append((junction, bad))
        if stats is not None:
            stats.deferred_junctions += 1
    elif stats is not None:
        stats.rejected_low_quality += 1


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


def _sequence_neighbor_rank(sequence, item):
    """Prefer fewer substitutions, then later sites and T/C/G/A at tied sites.

    This empirical order is independent of clone insertion order and of whether
    _mapping_neighbors enumerated substitutions or scanned the clone set.
    """
    distance, candidate = item
    return distance, tuple((-i, "TCGA".index(base)) for i, base in enumerate(candidate)
                           if base != sequence[i])


def _rescue_low_quality(deferred, counts, mapping_variant_budget, stats=None, *,
                        sequence_mapping=False):
    abundance = {} if sequence_mapping else {chain: {sequence: clone.count for sequence, clone in clones.items()}
                 for chain, clones in counts.items()}
    for junction, bad in deferred:
        clones = counts.get(junction.chain, {})
        sequence = junction.read.sequence
        if sequence in clones:
            clones[sequence].add(junction, mapped=True)
            if stats is not None:
                stats.record_rescue(clones[sequence], same_sequence=True)
            continue
        radius, size = _mapping_neighborhood_limits(len(bad), mapping_variant_budget)
        if not radius or not clones:
            continue
        neighbors = _mapping_neighbors(sequence, bad, clones, radius, size)
        if sequence_mapping:
            # Supported presets do not split clones by V/J/C. Only existing
            # unambiguous core sequences on this chain can receive support.
            nearest = min((item for item in neighbors if not set(item[1]).difference(_BASES)),
                          key=lambda item: _sequence_neighbor_rank(sequence, item), default=None)
            if nearest is None:
                continue
            target = nearest[1]
        else:
            choices = [((distance, -abundance[junction.chain][candidate]), candidate)
                       for distance, candidate in neighbors if _compatible(junction.calls, clones[candidate])]
            if not choices:
                continue
            best_rank = min(rank for rank, _ in choices)
            best = [candidate for rank, candidate in choices if rank == best_rank]
            if len(best) != 1:
                continue
            target = best[0]
        clones[target].add(junction, corrected_cdr3=target, mapped=True)
        if stats is not None:
            stats.record_rescue(clones[target], same_sequence=False)


def _compatible(calls, clone):
    # Deferred reads contribute to export counts, but must not broaden the
    # core gene set used to assign the remaining deferred reads.
    for kind in ("V", "J"):
        support = clone.core_vj_scores.get(kind)
        if kind in calls and support:
            name = calls[kind].segment.name.partition("*")[0]
            if not any(other.partition("*")[0] == name for other, _ in support):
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


def _within_cluster_distance(left, right, budget=2):
    """Bounded global edit distance, including substitutions, insertions and deletions."""
    if abs(len(left) - len(right)) > budget:
        return False
    if not budget or left == right:
        return left == right
    for i, (a, b) in enumerate(zip(left, right)):
        if a != b:
            return (_within_cluster_distance(left[i + 1:], right[i + 1:], budget - 1)
                    or _within_cluster_distance(left[i + 1:], right[i:], budget - 1)
                    or _within_cluster_distance(left[i:], right[i + 1:], budget - 1))
    return True


def _cluster_size(clone, preset):
    # Paired partials contribute two input reads. Never use support assigned
    # after clustering to decide which keys survive the same clustering pass.
    return (clone.count + clone.partial_pairs + clone.additional_bundles
            if preset.poisson_clustering else clone.count)


def _poisson_edit_budget(head, preset):
    """Upper bound the edits that can possibly pass the strict Poisson tail.

    A child has at least one observation. Every non-identical path of length
    d has probability at most peak**d, including indels and ties. At fixed
    mean, P(X > k) decreases as k increases. Only discard paths whose upper
    bound already fails with k=1. The exact edge test still breaks ties.
    """
    if not head.quality or min(head.quality) < 0 or preset.cluster_correction_power <= 0:
        return 2
    peak = min(1.0, max(preset.cluster_substitution_rate + 0.0001,
                        preset.cluster_indel_rate + 0.0001,
                        10 ** (-min(head.quality) / 10)))
    n = _cluster_size(head, preset)
    if gammainc(2, n * peak) < preset.cluster_correction_power:
        # Multiple terminal placements can exceed the single-position bound.
        return int(preset.terminal_insertion_evidence)
    if gammainc(2, n * (peak * peak)) < preset.cluster_correction_power:
        return 1
    return 2


def _terminal_insertion_rate(parent, child, quality, region, preset):
    """Experimental rate for an insertion consistent with a terminal repeat.

    Distinct placements can project to the same parental base. Count each
    observed quality once and the background indel probability once per event.
    """
    size = len(parent)
    if not size or len(child) != size + 1:
        return 0.0
    if child[1:] != parent and child[:-1] != parent:
        return 0.0
    lo, hi = region
    sites = {
        min(i, size - 1)
        for i in range(size + 1)
        if (preset.cluster_n_mutations or not lo <= i < hi)
        and child[:i] + child[i + 1:] == parent
    }
    if len(sites) < 2:
        return 0.0
    probability = sum(10 ** (-min(40, quality[i]) / 10) for i in sorted(sites))
    return min(1.0, preset.cluster_indel_rate + probability)


def _poisson_cluster(parent, child, head, tail, preset):
    """Experimental error model for untagged, non-gene-split clones.

    Use the strict Poisson upper tail P(X > child support). A Q40 error
    component is an empirical approximation, independent of the configured
    background substitution and indel rates. It is not a release parameter.
    """
    n, k = _cluster_size(head, preset), _cluster_size(tail, preset)
    if n <= k or not _within_cluster_distance(parent, child):
        return False
    floor = 10 ** (-40 / 10)
    region = head.n_regions.most_common(1)[0][0]
    paths = _clustering_edit_paths(
        parent, child, head.quality, region, n_mutations=preset.cluster_n_mutations,
        substitution_rate=min(1.0, preset.cluster_substitution_rate + floor),
        indel_rate=min(1.0, preset.cluster_indel_rate + floor))
    rate = max(paths.values(), default=0.0)
    if preset.terminal_insertion_evidence:
        rate = max(rate, _terminal_insertion_rate(parent, child, head.quality, region, preset))
    return bool(rate and gammainc(k + 1, n * rate) >= preset.cluster_correction_power)


def _can_cluster(parent, child, head, tail, preset):
    """Check a single parent-child edge against the configured correction filter."""
    if preset.poisson_clustering:
        return _poisson_cluster(parent, child, head, tail, preset)
    if head.count <= tail.count:
        return False
    for kind in ("V", "J"):
        a = {name.partition("*")[0] for name, _ in head.genes.get(kind, ())}
        b = {name.partition("*")[0] for name, _ in tail.genes.get(kind, ())}
        if a and b and not a.intersection(b):
            return False
    region = head.n_regions.most_common(1)[0][0]
    paths = _clustering_edit_paths(parent, child, head.quality, region, n_mutations=preset.cluster_n_mutations,
                                   substitution_rate=preset.cluster_substitution_rate,
                                   indel_rate=preset.cluster_indel_rate)
    if not paths:
        return False
    if preset.cluster_mutation_probability is None:
        return binom.sf(tail.count - 1, head.count, max(paths.values())) >= preset.cluster_correction_power
    mutations = min(edits for edits, _ in paths)
    templated_rna_indel = preset.align_constant and mutations == 1 and (1, 1) not in paths
    if len(parent) != len(child) and (mutations == 2 or templated_rna_indel):
        # A length-changing satellite needs enough read-level indel evidence
        # even when the relative size test passes.
        tail_probability = binom.sf(tail.count - 1, head.count, max(paths.values()))
        if tail_probability < preset.cluster_correction_power:
            return False
    return head.count * (len(parent) * preset.cluster_mutation_probability) ** mutations >= tail.count


def _cluster_corrections(clones, preset, *, merge_counts: bool, stats=None):
    """Grow one root at a time, in the layer order of MiLib Clustering.performClustering."""
    if not preset.cluster_depth or len(clones) < 2:
        return

    def rank(sequence):
        return _cluster_size(clones[sequence], preset), sequence.translate(_CLONE_NUCLEOTIDE_ORDER)

    ranked = sorted(clones, key=rank, reverse=True)
    index = _EditIndex(ranked)
    parents = {}
    for root in ranked:
        if root in parents:
            continue
        layer = [root]
        for _ in range(preset.cluster_depth):
            following = []
            for parent in layer:
                head = clones[parent]
                if _cluster_size(head, preset) <= 1:
                    continue
                budget = _poisson_edit_budget(head, preset) if preset.poisson_clustering else 2
                if not budget:
                    continue
                previous_children = len(following)
                for child in index.neighbors(parent):
                    if child in parents:
                        continue
                    if budget == 1 and not _within_cluster_distance(parent, child, 1):
                        continue
                    if not _can_cluster(parent, child, head, clones[child], preset):
                        continue
                    # The first eligible parent claims this child. Reparenting
                    # later can give it an extra layer of descendants.
                    parents[child] = parent
                    following.append(child)
                if stats is not None and len(following) > previous_children:
                    # Each head is visited once. This is a diagnostic subset
                    # of before_clustering, including heads at deeper levels.
                    stats.record_cluster_support("parents_before_merging", (head,))
            if not following:
                break
            layer = sorted(following, key=rank, reverse=True)

    if stats is not None:
        # Count each satellite only once, before descendants change its size.
        stats.record_cluster_support("merged_satellites" if merge_counts else "discarded_satellites",
                                     (clones[child] for child in parents))
    # Counts used during traversal must remain fixed. Fold descendants into
    # their parents first, since every parent has a strictly higher count.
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

    merged = _merge_mate_overlap(target, partner, overlap, panel.preset)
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
        if min((*left.quality[-overlap:], *right.quality[:overlap])) < _NATIVE_SHORT_J_QUALITY:
            continue
        merged = _merge_mate_overlap(left, right, overlap, preset)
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
                       and _NATIVE_JUNCTION_FLOOR <= hit.anchor + 3 <= min(_NATIVE_JUNCTION_CEILING, len(target.sequence))]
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
            or min((*upstream.quality[-overlap:], *observed.quality[:overlap])) < _NATIVE_EXTENDED_MATE_QUALITY):
        return junction
    merged = _merge_mate_overlap(upstream, observed, overlap, panel.preset)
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
            if not matches or min(read.quality[-width:]) < _NATIVE_SHORT_J_QUALITY:
                continue
            start = len(read.sequence) - width
            for chain, segment, reference_start in matches:
                anchor = start + segment.anchor - reference_start
                right = Hit(segment, width * _READ_SCORING[0], start, len(read.sequence), anchor,
                            reference_start, reference_start + width)
                for left in groups.get((chain, "V")):
                    if (left.anchor is not None and left.start < right.start
                            and left.stop - right.start <= panel.preset.vj_overlap_window
                            and _NATIVE_JUNCTION_FLOOR <= anchor + 3 - left.anchor <= _NATIVE_JUNCTION_CEILING):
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
    threshold = _NATIVE_STABLE_TARGET_QUALITY
    qualities = target.quality
    start = next((pos for pos, quality in enumerate(qualities) if quality >= threshold), len(qualities))
    stop = len(qualities) - next((pos for pos, quality in enumerate(reversed(qualities)) if quality >= threshold), len(qualities))
    if ((start, stop) == (0, len(qualities)) or stop - start < _NATIVE_STABLE_TARGET_WINDOW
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


@dataclass(frozen=True, slots=True)
class _ConsensusChoice:
    """Two observations of the same selected CDR3 and V/J, never two reads."""

    single: Junction
    paired: Junction

    def resolve(self, threshold, max_bad_fraction):
        bad = _low_quality_positions(self.single.read, threshold)
        if (0 < len(bad) <= max_bad_fraction * len(self.single.read.sequence)
                and not _low_quality_positions(self.paired.read, threshold)):
            return self.paired
        return self.single


def _disjoint_mates(target, reads):
    for source, mate in (reads, reads[::-1]):
        if target == source:
            yield mate.reverse(), False
        elif target == source.reverse():
            yield mate, True


def _paired_hit(hit, groups, upstream):
    """Add mate support only for ordered, nonoverlapping parts of one allele."""
    for same in groups.get((hit.segment.chain, hit.segment.kind)):
        if same.segment != hit.segment:
            continue
        first, second = (same, hit) if upstream else (hit, same)
        if first.ref_stop <= second.ref_start:
            return replace(hit, score=hit.score + same.score)
    return hit


def _observed_vj_supported(panel, target, left, right):
    """Score observed sequence only, before partial assembly or germline extension."""
    if left.start >= right.start or left.stop > right.start + panel.preset.vj_overlap_window:
        return False
    parameters = dict(panel.preset.external_parameters)
    if (left.score < parameters["align.parameters.vParameters.minSumScore"]
            or right.score < parameters["align.parameters.jParameters.minSumScore"]):
        return False
    total = left.score + right.score
    floor = panel.preset.minimum_alignment_score
    if total < floor and "D" in panel.preset.include_optional_scores:
        calls = panel._optional_calls(target.sequence, left.segment.chain, left, right, False)
        if "D" in calls:
            total += calls["D"].score
    return total >= floor


def _partial_supported(panel, partial, reads, merged):
    """Do not borrow score from a different molecule in assemblePartial."""
    hit, target = partial.hit, partial.target
    floor = panel.preset.minimum_alignment_score
    if hit.score >= floor:
        return True
    chain, kind = hit.segment.chain, hit.segment.kind
    other = "J" if kind == "V" else "V"
    rules = panel.read_rules[kind]
    # A weak local island is insufficient for a fixed-bound alignment.
    if ((not rules.floating_left and min(hit.start, hit.ref_start) > panel.preset.alignment_boundary_tolerance)
            or (not rules.floating_right and min(len(target.sequence) - hit.stop,
                                                len(hit.segment.sequence) - hit.ref_stop)
                > panel.preset.alignment_boundary_tolerance)):
        return False
    for partner in panel._read_groups(target.sequence, detailed=True).get((chain, other)):
        left, right = (hit, partner) if kind == "V" else (partner, hit)
        if _observed_vj_supported(panel, target, left, right):
            return True
    if merged is not None:
        # Score the consensus once. Overlapping ends do not provide two
        # independent observations of the same reference interval.
        for oriented in (merged, merged.reverse()):
            groups = panel._read_groups(oriented.sequence, detailed=True)
            for same in groups.get((chain, kind)):
                if same.segment != hit.segment or same.anchor is None:
                    continue
                if same.score >= floor:
                    return True
                for partner in groups.get((chain, other)):
                    left, right = (same, partner) if kind == "V" else (partner, same)
                    if _observed_vj_supported(panel, oriented, left, right):
                        return True
        return False
    if len(reads) == 2:
        for partner, upstream in _disjoint_mates(target, reads):
            groups = panel._read_groups(partner.sequence, detailed=True)
            augmented = _paired_hit(hit, groups, upstream)
            if augmented.score >= floor:
                return True
            if upstream == (kind == "J"):
                parameters = dict(panel.preset.external_parameters)
                if (augmented.score >= parameters[f"align.parameters.{kind.lower()}Parameters.minSumScore"]
                        and any(x.score >= parameters[f"align.parameters.{other.lower()}Parameters.minSumScore"]
                                and augmented.score + x.score >= floor for x in groups.get((chain, other)))):
                    return True
    return False


def _downstream_joining_conflict(panel, junction, reads):
    """A distinct terminal J on the downstream mate leaves the junction split."""
    from .immune_seeded_alignment import seeded_terminal_joining

    for source, mate in (reads, reads[::-1]):
        if source != junction.target or junction.calls["J"].stop == len(source.sequence):
            continue
        downstream = mate.reverse().sequence
        joining = seeded_terminal_joining(panel.by_chain[junction.chain, "J"], downstream, 0)
        if joining and all(segment != junction.calls["J"].segment and hit.q1 == len(downstream)
                           and segment.anchor is not None and hit.r0 <= segment.anchor < hit.r1 - 2
                           for segment, hit in joining):
            return True
    return False


def _resolve_rna_v_tie(candidates, pair, rule):
    """Use independent upstream evidence only for tied V assignments on one J."""
    if not candidates or len({(chain, target, right) for chain, target, _, right in candidates}) != 1:
        return None
    source, mate = pair
    target = candidates[0][1]
    upstream = mate.reverse() if target == source else mate
    scores = []
    for _, _, left, _ in candidates:
        hit = _align(upstream.sequence, left.segment, scoring=rule.scoring)
        if (hit is None or hit.score < rule.minimum_score or hit.stop - hit.start < rule.minimum_length
                or hit.ref_stop > left.ref_start):
            scores.append(0)
        else:
            scores.append(hit.score)
    top = max(scores)
    return candidates[scores.index(top)] if top and scores.count(top) == 1 else None


def _rna_v_supported(panel, junction, *, original=False):
    """Confirm the selected CDR3 start on the oriented, observed V path."""
    from .immune_seeded_alignment import _query_position

    target = junction.target
    prefix, suffix = target.trimmed_tips if original else ("", "")
    hits = panel.seeded_export_validator.variable_on_observed_target(
        target.sequence, prefix=prefix, suffix=suffix)
    return any(seg.chain == junction.chain and _query_position(hit, seg.anchor) == junction.target_offset
               for seg, hit in hits)


def _verify_rna_candidates(panel, candidates, merged):
    """Treat a consensus and its supporting mates as one observation per junction."""
    grouped = defaultdict(list)
    for read, item in candidates.items():
        if item is not None:
            grouped[item.key].append(read)
    for reads in grouped.values():
        # A single mate must not revive an unsupported V on the same merged
        # junction. Do not borrow evidence between distinct CDR3 sequences.
        if merged not in reads:
            for read in reads:
                if not _rna_v_supported(panel, candidates[read]):
                    candidates[read] = None
            continue
        ok = _rna_v_supported(panel, candidates[merged])
        if ok:
            for read in reads:
                if read == merged:
                    continue
                individual = candidates[read]
                # A left-clipped anchor without a full V flank needs seed
                # support on the original mate, before trimming its tip.
                if (individual.target.trimmed_tips[0] and individual.calls["V"].start == 0
                        and individual.target_offset < panel.read_rules["V"].minimum_length
                        and not _rna_v_supported(panel, individual, original=True)):
                    ok = False
                    break
        if not ok:
            for read in reads:
                candidates[read] = None


def _rna_short_observed_edge(panel, reads, partial):
    """Rescue short exact V or J edges supported by a disjoint upstream V."""
    from .immune_seeded_alignment import seeded_terminal_joining

    target = partial.target
    chain = partial.hit.segment.chain
    v_rule, j_rule = panel.read_rules["V"], panel.read_rules["J"]
    candidates = []
    partners = {mate for mate, upstream in _disjoint_mates(target, reads) if upstream}
    if len(partners) != 1:
        return None
    mate, = partners
    if not mate.sequence:
        return None
    for prior in panel._read_groups(mate.sequence, detailed=True).get((chain, "V")):
        if prior.start or prior.stop != len(mate.sequence) or prior.score < 2 * v_rule.minimum_score:
            continue
        if partial.hit.segment.kind == "J":
            joining = partial.hit
            variable = _align(target.sequence, prior.segment, scoring=v_rule.scoring)
            if (variable is None or variable.start or variable.anchor is None or variable.edits
                    or variable.score < v_rule.minimum_score or variable.stop >= v_rule.minimum_length
                    or prior.ref_stop >= variable.ref_start or variable.stop > joining.start):
                continue
            candidates.append((chain, target, variable, joining))
        else:
            variable = partial.hit
            if prior.segment != variable.segment or prior.ref_stop >= variable.ref_start or variable.start:
                continue
            start = max(0, variable.stop - panel.preset.vj_overlap_window)
            for gene, seed in seeded_terminal_joining(panel.by_chain[chain, "J"], target.sequence, start):
                if (seed.q1 != len(target.sequence) or seed.q1 - seed.q0 >= j_rule.minimum_length
                        or seed.path.strip("=") or gene.anchor is None
                        or not seed.r0 <= gene.anchor <= seed.r1 - 3):
                    continue
                joining = _align(target.sequence[start:], gene, scoring=j_rule.scoring, terminal=True)
                if (joining is None or joining.anchor is None or joining.score != seed.score
                        or (joining.start + start, joining.stop + start, joining.ref_start, joining.ref_stop)
                        != (seed.q0, seed.q1, seed.r0, seed.r1)):
                    continue
                candidates.append((chain, target, variable, replace(
                    joining, start=seed.q0, stop=seed.q1, anchor=joining.anchor + start,
                    positions=tuple((r, q + start) for r, q in joining.positions))))
    valid = (item for item in candidates if _NATIVE_JUNCTION_FLOOR <= item[3].anchor + 3 - item[2].anchor
             <= _NATIVE_JUNCTION_CEILING)
    junction, _ = panel._select_junction(valid, rna=True)
    if junction is None or (partial.hit.segment.kind == "V" and not _rna_v_supported(panel, junction)):
        return None
    junction.mate = mate
    return junction


def _rna_merged_supported(panel, reads, merged, junction):
    """Check short terminal J calls and conflicting V evidence on an observed insert."""
    if merged is None or junction.target is None:
        return True
    from .immune_seeded_alignment import _query_position, seeded_terminal_joining

    variable, joining = junction.calls["V"], junction.calls["J"]
    seq = junction.target.sequence
    if reads[0].sequence == merged.sequence == reads[1].reverse().sequence:
        # Reading the same insert twice confirms the bases, but does not
        # independently place a minimal terminal J alignment.
        if (joining.stop != len(seq)
                or joining.stop - joining.start > panel.read_rules["J"].minimum_length):
            return True
        start = max(0, variable.stop - panel.preset.vj_overlap_window)
        return any(g.anchor is not None and hit.q1 == len(seq)
                   and _query_position(hit, g.anchor) == joining.anchor
                   for g, hit in seeded_terminal_joining(panel.by_chain[junction.chain, "J"], seq, start))

    if len(seq) >= len(merged.sequence) or _exact_mate_overlap(*reads, merged):
        return True
    # A single-end call cannot bridge a conflicting inexact overlap when
    # the consensus contains the same junction but the leading V path
    # terminates upstream of the anchor in both seed orientations.
    for target in (merged, merged.reverse()):
        offset = len(target.sequence) - len(seq)
        anchor = offset + junction.target_offset
        if (not target.sequence.endswith(seq[junction.target_offset:])
                or variable.start or offset >= anchor):
            continue
        for reverse in (False, True):
            hits = panel.seeded_export_validator.variable_on_observed_target(
                target.sequence, reverse_merged=reverse)
            if (not hits or hits[0][0] != variable.segment or hits[0][1].q1 >= anchor
                    or any(g.chain == junction.chain and _query_position(h, g.anchor) == anchor
                           for g, h in hits if g.anchor is not None)):
                return True
        return False
    return True


def _confirmed_j_partial(panel, partial, reads):
    """Recheck a complete observed junction using the upstream mate as V evidence."""
    if partial.hit.segment.kind != "J" or partial.target is None:
        return None
    mate = next((read for read, upstream in _disjoint_mates(partial.target, reads) if upstream), None)
    if mate is None:
        return None
    hit = panel.junction(partial.target, rna=True)
    if (hit is None or hit.chain != partial.hit.segment.chain
            or not partial.read.sequence.endswith(hit.read.sequence)
            or _low_quality_positions(hit.read, panel.preset.bad_quality)):
        return None
    variable, joining = hit.calls["V"], hit.calls["J"]
    if not _observed_vj_supported(panel, partial.target, variable, joining):
        return None
    rule = panel.read_rules["V"]
    upstream = _align(mate.sequence, variable.segment, scoring=rule.scoring)
    floor = dict(panel.preset.external_parameters)["align.parameters.vParameters.minSumScore"]
    if (upstream is None or upstream.score < max(floor, rule.minimum_score)
            or upstream.stop - upstream.start < rule.minimum_length
            or upstream.ref_stop > variable.ref_start):
        return None
    return hit


def _independent_rna_mate_call(panel, pair):
    """Recheck V assignment with an independent, upstream mate on the same chain."""
    hits = [hit for mate in pair if (hit := panel.junction(mate, rna=True)) is not None]
    if len(hits) != 1:
        return None
    hit = hits[0]
    variable, joining = hit.calls["V"], hit.calls["J"]
    if ("C" not in hit.calls or variable.edits
            or _low_quality_positions(hit.read, panel.preset.bad_quality)
            or not _observed_vj_supported(panel, hit.target, variable, joining)):
        return None
    upstream = [mate for mate, before in _disjoint_mates(hit.target, pair) if before]
    if len(upstream) != 1:
        return None
    mate = upstream[0]
    proposals = panel.seeded_export_validator.variable_on_observed_target(mate.sequence)
    if not proposals:
        return None
    best = max(alignment.score for _, alignment in proposals)
    if {seg.chain for seg, alignment in proposals if alignment.score == best} != {hit.chain}:
        return None
    # An observed short V reaching the read boundary can be supported by
    # other family members. Internal V starts require independent, ordered
    # support for the same segment to guard against spurious local hits.
    if variable.start:
        rule = panel.read_rules["V"]
        support = _align(mate.sequence, variable.segment, scoring=rule.scoring)
        if (support is None or support.score < rule.minimum_score
                or support.stop - support.start < rule.minimum_length
                or support.ref_stop > variable.ref_start):
            return None
    hit.mate = mate
    return hit


def _paired_rna_anchor(panel, sequences, best):
    from .immune_seeded_alignment import _query_position

    if (best.mate is None or best.target is None or not best.calls["V"].edits
            or best.extended_bases != (0, 0) or best.terminal_joining_rescue):
        return best
    mates = [mate for mate, before in _disjoint_mates(best.target, sequences) if before]
    if len(mates) != 1:
        return best
    mate = mates[0]
    seeded = panel.seeded_export_validator.variable_on_observed_target(best.target.sequence)
    anchors = {_query_position(h, seg.anchor) for seg, h in seeded
               if seg.chain == best.chain and seg.anchor is not None}
    anchors.discard(None)
    if len(anchors) < 2 or best.target_offset not in anchors:
        return best
    rule = panel.read_rules["V"]
    joining = best.calls["J"]
    scored = []
    for variable in panel._groups_for(best.target.sequence, paired=True).get((best.chain, "V")):
        if (variable.anchor not in anchors or variable.start >= joining.start
                or variable.stop > joining.start + panel.preset.vj_overlap_window
                or not _NATIVE_JUNCTION_FLOOR <= joining.anchor + 3 - variable.anchor <= _NATIVE_JUNCTION_CEILING):
            continue
        upstream = _align(mate.sequence, variable.segment, scoring=rule.scoring)
        if (upstream is None or upstream.score < rule.minimum_score
                or upstream.stop - upstream.start < rule.minimum_length
                or upstream.ref_stop > variable.ref_start):
            continue
        # If switching anchors introduces more target edits, require full
        # upstream coverage before using it to outweigh the observed target.
        if (len(variable.edits) > len(best.calls["V"].edits)
                and (upstream.start or upstream.stop != len(mate.sequence))):
            continue
        option, _ = panel._select_junction(((best.chain, best.target, variable, joining),), True)
        if option is not None:
            scored.append((option.rank[0] + upstream.score, option))
    if not any(option.key == best.key for _, option in scored):
        return best
    score = max(total for total, _ in scored)
    winners = [option for total, option in scored if total == score]
    if len({option.key for option in winners}) != 1 or winners[0].key == best.key:
        return best
    selected = max(winners, key=lambda option: option.rank)
    selected.mate = best.mate
    return selected


@lru_cache(maxsize=1)
def _edge_panel(panel):
    # Keep the standard table intact. The edge pass uses the original score
    # floor to bound the shortest possible exact hit instead of a shared
    # length filter for both sides.
    rules = tuple(
        replace(rule, minimum_length=10) if kind in ("V", "J") else rule
        for kind, rule in zip("VDJC", panel.preset.read_hits, strict=True)
    )
    return GermlinePanel(panel.reference, replace(panel.preset, read_hits=rules))


def _high_partial_edge(panel, partial, sequences, merged):
    """Recover a missing edge only on the already observed, oriented target."""
    kind = partial.hit.segment.kind
    if partial.target is None or kind not in ("V", "J"):
        return None
    minimum = 300 if kind == "V" else 125
    if partial.hit.score < minimum:
        return None
    hit = _edge_panel(panel).junction(partial.target, rna=True)
    if (hit is None or hit.chain != partial.hit.segment.chain
            or hit.target != partial.target or _low_quality_positions(hit.read, panel.preset.bad_quality)):
        return None
    v, j = hit.calls["V"], hit.calls["J"]
    if kind == "V":
        if (not partial.read.sequence.startswith(hit.read.sequence)
                or j.stop != len(partial.target.sequence)
                or j.stop - j.start >= panel.read_rules["J"].minimum_length
                or not _observed_vj_supported(panel, partial.target, v, j)
                or not _rna_v_supported(panel, hit)):
            return None
    else:
        if (merged is not None or not partial.read.sequence.endswith(hit.read.sequence)
                or v.start or v.edits or v.stop - v.start >= panel.read_rules["V"].minimum_length):
            return None
        upstream = [mate for mate, before in _disjoint_mates(partial.target, sequences) if before]
        if len(upstream) != 1:
            return None
        hits = panel.seeded_export_validator.variable_on_observed_target(upstream[0].sequence)
        best = max((h.score for _, h in hits), default=None)
        if {s.chain for s, h in hits if h.score == best} != {hit.chain}:
            return None
    if merged is None:
        for mate, upstream in _disjoint_mates(partial.target, sequences):
            hit.mate = mate if upstream else mate.reverse()
    return hit


def _read_evidence(panel, sequences, *, defer_quality=False):
    """Return evidence for one bundle. Batch callers resolve quality at assembly."""
    preset = panel.preset
    merged = _merge_mates(*sequences, preset) if len(sequences) == 2 and preset.overlap_paired_reads else None
    verify_rna = len(sequences) == 2 and getattr(panel, "check_rna_seeds", False) is True
    if verify_rna and merged is None:
        candidates = {read: panel.junction(read, rna=True, mate=mate)
                      for read, mate in (sequences, sequences[::-1])}
    else:
        candidates = {bases: panel.junction(bases, rna=preset.align_constant)
                      for bases in dict.fromkeys((*sequences, merged)) if bases is not None}
    check_short = verify_rna and merged is None and not any(candidates.values())
    if verify_rna:
        _verify_rna_candidates(panel, candidates, merged)
    ordered = sorted((item for item in candidates.values() if item is not None),
                     key=lambda item: item.rank, reverse=True)
    if not ordered:
        extension_inputs = tuple(value for value in (*sequences, merged) if value is not None)
        if preset.overlap_paired_reads and merged is None and len(sequences) == 2 and preset.align_constant:
            short_joined = _short_joining_mate_overlap(panel, sequences)
            if short_joined is not None:
                return short_joined
        if preset.align_constant:
            terminal = _rna_terminal_joining(panel, extension_inputs)
            if terminal is not None:
                if verify_rna and not _rna_merged_supported(panel, sequences, merged, terminal):
                    return None
                return terminal
        paired_dna = len(sequences) == 2 and not preset.align_constant
        need_partial = preset.allow_partial_alignments and (preset.partial_rounds or paired_dna)
        partial = panel.partial(sequences) if need_partial else None
        if check_short and partial is not None:
            short = _rna_short_observed_edge(panel, sequences, partial)
            if short is not None:
                return short
        if paired_dna and partial is not None and partial.hit.segment.kind == "J":
            observed = _mate_supported_short_variable(panel, sequences, partial.hit.segment.chain)
            if observed is not None:
                return observed
        if (not preset.partial_rounds or (partial is not None and getattr(panel, "seeded_validator", None)
                                          and not _partial_supported(panel, partial, sequences, merged))):
            partial = None
        pending_extension = preset.extend_tcr and next(panel.tcr_candidates(extension_inputs), None) is not None
        if (verify_rna and merged is None and getattr(panel, "recover_rna_support", False) is True
                and (partial is not None or pending_extension)):
            rescued = _independent_rna_mate_call(panel, sequences)
            if rescued is not None:
                return rescued
        if pending_extension:
            return ExtensionCandidate(sequences, merged, partial)
        if (partial is not None and verify_rna and getattr(panel, "recover_rna_support", False) is True):
            rescued = _high_partial_edge(panel, partial, sequences, merged)
            if rescued is not None:
                return rescued
        if (partial is not None and verify_rna and merged is None
                and getattr(panel, "recover_rna_support", False) is True):
            fallback = _confirmed_j_partial(panel, partial, sequences)
            if fallback is not None:
                return replace(partial, fallback=fallback)
        return partial
    best = ordered[0]
    if any(item.rank == best.rank and item.key != best.key for item in ordered[1:]):
        return None
    best = max((item for item in ordered if item.key == best.key and item.rank == best.rank),
               key=lambda item: (min(item.read.quality), sum(item.read.quality)))
    paired = candidates.get(merged)
    if verify_rna and (paired is None or paired.key == best.key):
        if not _rna_merged_supported(panel, sequences, merged, best):
            return None
    validator = getattr(panel, "seeded_validator", None)
    # A local V/J overlap alone cannot turn a J-only partial into a clone.
    # For disjoint mates allow the other end to provide the upstream V.
    if validator is not None and len(sequences) == 2 and (
            merged is None or not _exact_mate_overlap(*sequences, merged)):
        if not any(validator.supports_variable(r.sequence, best.chain) for r in candidates):
            return None
        if merged is None and getattr(best, "target", None) and _downstream_joining_conflict(panel, best, sequences):
            return None
    if paired is not None and paired.key == best.key:
        verify_truncated = (validator is None and getattr(panel, "seeded_dna_export", False)
                            and _has_saturated_truncated_v(panel, paired))
        if (validator is not None or verify_truncated) and _exact_mate_overlap(*sequences, merged):
            if validator is None:
                validator = panel.seeded_export_validator
            if not validator.supports(merged.sequence, *best.key):
                return None
            paired.verified_truncated_v = verify_truncated
    # For the same sequence a clean consensus can only rescue a deferred
    # single read if its minimum quality is strictly higher. Carry both only
    # in that case. Neither a clone threshold nor a contig option ranks hits.
    quality_choice = (
        paired is not None and paired is not best and paired.key == best.key
        and min(best.read.quality) < min(paired.read.quality)
        and all(paired.calls[kind].segment.name == best.calls[kind].segment.name for kind in "VJ")
        and not any(item.key != best.key and item.rank >= paired.rank for item in ordered)
    )
    if (paired is not None and paired is not best
            and paired.key == best.key and paired.rank == best.rank and paired.calls == best.calls
            and paired.read == best.read and paired.target_offset == best.target_offset
            and paired.target.sequence == best.target.sequence and paired.target.quality != best.target.quality
            and all(consensus >= single for consensus, single in
                    zip(paired.target.quality, best.target.quality, strict=True))):
        best = paired
    if (not preset.align_constant and paired is not None and paired is not best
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
    if (verify_rna and paired is not None and (best is paired or quality_choice)
            and paired.target is not None and not any(paired.target.trimmed_tips)):
        if paired.target.sequence == merged.sequence:
            paired.rna_merged_reverse = False
        elif paired.target.sequence == merged.reverse().sequence:
            paired.rna_merged_reverse = True
    if ((best is paired or quality_choice) and paired.overlap_seed_context is None
            and paired.target is not None and any(paired.target.trimmed_tips)):
        if _exact_mate_overlap(*sequences, merged):
            prefix, suffix = paired.target.trimmed_tips
            paired.overlap_seed_context = prefix, suffix, paired.target.sequence != merged.sequence
    if len(sequences) == 2:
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
    if quality_choice:
        choice = _ConsensusChoice(best, paired)
        return choice if defer_quality else choice.resolve(preset.bad_quality, preset.max_bad_fraction)
    if (verify_rna and merged is None and getattr(panel, "recover_rna_support", False) is True):
        return _paired_rna_anchor(panel, sequences, best)
    return best


def _validated_records(sources, preset, *, single_fastq=None):
    # CommandAlign limits whole read bundles, before trimming and alignment.
    bundles = zip(*sources, strict=True)
    for records in islice(bundles, preset.read_limit):
        if len(records) == 2:
            if any(record.quality is None for record in records):
                raise ValueError("Paired MiXCR input must contain FASTQ qualities on both ends")
            if records[0].name.removesuffix("/1") != records[1].name.removesuffix("/2"):
                raise ValueError("Clonotype FASTQ mates have different names")
        elif single_fastq is not None:
            # FastxFile accepts either format. CommandAlign selects distinct
            # readers by input type, so FASTQ must never inherit FASTA quality.
            if single_fastq and records[0].quality is None:
                raise ValueError("Single-end MiXCR FASTQ input must contain FASTQ qualities")
            if not single_fastq and records[0].quality is not None:
                raise ValueError("Single-end MiXCR FASTA input contains a FASTQ record")
        yield records


def _validated_reads(sources, preset, stats=None, *, single_fastq=None):
    for records in _validated_records(sources, preset, single_fastq=single_fastq):
        reads = tuple(_record_read(record, preset) for record in records)
        if stats is not None:
            stats.record_reads(reads)
        yield reads


_read_worker_panel = None


def _initialize_read_worker(reference, preset, anchor_screen, seeded_dna_validation, seeded_dna_export,
                            recover_rna_support=False):
    global _read_worker_panel
    _read_worker_panel = GermlinePanel(reference, preset, anchor_screen=anchor_screen,
                                       seeded_dna_validation=seeded_dna_validation,
                                       seeded_dna_export=seeded_dna_export)
    _read_worker_panel.recover_rna_support = recover_rna_support


def _read_chunk(chunk):
    return tuple(_read_evidence(_read_worker_panel, sequences, defer_quality=True) for sequences in chunk)


def _ordered_read_chunks(chunks, pool, workers, *, task=_read_chunk):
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
            active[pool.submit(task, chunk)] = next_submit
            next_submit += 1
        if next_output in completed:
            yield from completed.pop(next_output).result()
            next_output += 1
        elif active:
            wait(active, return_when=FIRST_COMPLETED)
        else:
            return


def _read_pool(panel, workers):
    return ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                               initializer=_initialize_read_worker,
                               initargs=(panel.reference, panel.preset, panel.anchor_screen_enabled,
                                         panel.seeded_dna_validation, panel.seeded_dna_export,
                                         getattr(panel, "recover_rna_support", False) is True))


def _assemble_one(panel, input_id, entry):
    chain, cdr3, clone, _ = entry
    if not clone.genes.get("V") or not clone.genes.get("J"):
        return None
    try:
        return _assembled_variants(panel, chain, cdr3, clone)
    except Exception as error:
        raise RuntimeError(f"While processing clone #{input_id}") from error


def _assemble_chunk(chunk):
    return tuple(_assemble_one(_read_worker_panel, i, entry) for i, entry in chunk)


def _assemble_rows(inputs, panel, pool, workers):
    if not panel.preset.assemble_contigs:
        return (None for _ in inputs)
    if pool is None or len(inputs) < 4:
        return (_assemble_one(panel, i, row) for i, row in enumerate(inputs))
    chunks = (tuple(enumerate(inputs[i:i + 2], i)) for i in range(0, len(inputs), 2))
    return _ordered_read_chunks(chunks, pool, workers, task=_assemble_chunk)


def _export_chunk(chunk):
    return tuple(_export_clone(_read_worker_panel, chain, cdr3, clone, contig=variant)
                 for _, chain, cdr3, clone, _, variant in chunk)


def _export_rows(entries, pool, workers):
    if pool is None or len(entries) < 4:
        for entry in entries:
            yield entry, None
        return
    chunks = (entries[i:i + 2] for i in range(0, len(entries), 2))
    fields = _ordered_read_chunks(chunks, pool, workers, task=_export_chunk)
    yield from zip(entries, fields, strict=True)


def _prefetch_strands(chunk, preset):
    for reads in chunk:
        merged = _merge_mates(*reads, preset) if len(reads) == 2 and preset.overlap_paired_reads else None
        for read in (*reads, merged):
            if read is not None and read.sequence.isascii():
                yield read.sequence.encode("ascii")
                yield read.sequence.translate(COMPLEMENT)[::-1].encode("ascii")


def _prefetched_read_chunk(payload):
    from .immune_cuda import PrefetchedScores

    chunk, block = payload
    if block is None:
        return ((_read_chunk(chunk), 0, 0),)
    scorer = _read_worker_panel.batch_scores
    prepared = PrefetchedScores(scorer, block)
    scorer.cuda = prepared
    try:
        records = _read_chunk(chunk)
    finally:
        scorer.cuda = None
    return ((records, prepared.report["cuda_tile_runs"], prepared.report["cpu_tile_runs"]),)


def _hybrid_reads(chunks, panel, workers, pool, report):
    """Run CUDA in the parent only. Decode scores on the same workers as traceback."""
    from .immune_cuda import CudaScores, CudaUnavailable

    report.update(batches=0, cuda_tile_runs=0, cpu_tile_runs=0, cpu_batches=0)
    try:
        device = CudaScores(panel.batch_scores, report)
    except CudaUnavailable as exc:
        report["fallback"] = str(exc)
        yield from _ordered_read_chunks(chunks, pool, workers)
        return

    def jobs():
        enabled = True
        for index, chunk in enumerate(chunks):
            block = None
            # At 16 workers one CPU-only batch in three overlaps the GPU
            # queue with useful CPU work. Smaller pools can use all batches.
            if enabled and (workers < 16 or index % 3 != 2):
                try:
                    block = device.score_block(_prefetch_strands(chunk, panel.preset))
                except CudaUnavailable as exc:
                    # This chunk has not been submitted yet. Keep queued
                    # results and finish this and all later chunks on CPU.
                    report["fallback"] = str(exc)
                    enabled = False
            if block is None:
                report["cpu_batches"] += 1
            yield chunk, block

    try:
        for records, hits, misses in _ordered_read_chunks(jobs(), pool, workers, task=_prefetched_read_chunk):
            report["cuda_tile_runs"] += hits
            report["cpu_tile_runs"] += misses
            yield from records
    finally:
        device.close()


def _read_results(sequences, panel, workers, cuda_report=None, *, pool=None, dna=None):
    if dna is not None:
        yield from dna.results(sequences, workers, pool)
        return
    if pool is not None:
        chunks = iter(lambda: tuple(islice(sequences, 64)), ())
        if cuda_report is not None:
            yield from _hybrid_reads(chunks, panel, workers, pool, cuda_report)
        else:
            yield from _ordered_read_chunks(chunks, pool, workers)
        return
    if cuda_report is not None:
        from .immune_cuda import CudaScores, CudaUnavailable

        # A single owner batches both orientations. The host still applies
        # all candidate masks, traceback, partial assembly and export rules.
        cuda_report.update(batches=0, cuda_tile_runs=0, cpu_tile_runs=0)
        try:
            device = CudaScores(panel.batch_scores, cuda_report)
        except CudaUnavailable as exc:
            cuda_report["fallback"] = str(exc)
        else:
            panel.batch_scores.cuda = device
            sequences = iter(sequences)
            try:
                while chunk := tuple(islice(sequences, 64)):
                    try:
                        device.prepare(_prefetch_strands(chunk, panel.preset))
                    except CudaUnavailable as exc:
                        # Nothing from this chunk has been emitted yet. Resume
                        # on the CPU exactly once from its first read pair.
                        cuda_report["fallback"] = str(exc)
                        sequences = chain_iterators(chunk, sequences)
                        break
                    for read in chunk:
                        yield _read_evidence(panel, read, defer_quality=True)
                else:
                    return
            finally:
                panel.batch_scores.cuda = None
                device.close()
    if workers == 1:
        for read in sequences:
            yield _read_evidence(panel, read, defer_quality=True)
        return
    with _read_pool(panel, workers) as pool:
        chunks = iter(lambda: tuple(islice(sequences, 64)), ())
        yield from _ordered_read_chunks(chunks, pool, workers)


def _extension_inputs(panel, evidence, remaining_ids, stats):
    """Resolve an incomplete V/J pair only after all assemblePartial rounds."""
    preset = panel.preset
    if evidence.partial is not None and id(evidence.partial) not in remaining_ids:
        if stats is not None:
            stats.extension_consumed += 1
        return None
    if preset.partial_rounds and (preset.drop_partial or preset.overlapped_only):
        if stats is not None:
            stats.extension_discarded += 1
        return None
    if stats is not None:
        stats.extension_attempts += 1
    reads = evidence.reads
    return (*reads, evidence.merged) if evidence.merged is not None else reads


def _extend_remaining(panel, evidence, remaining_ids, stats):
    inputs = _extension_inputs(panel, evidence, remaining_ids, stats)
    if inputs is None:
        return None
    return _record_extension(_extend_inputs(panel, inputs, len(evidence.reads)), stats)


def _extend_inputs(panel, inputs, read_count):
    result = panel.extend_tcr(inputs, rna=panel.preset.align_constant)
    if result is not None and read_count == 2 and not panel.preset.align_constant:
        result = _recover_extended_mate(panel, inputs[:read_count], result)
    return result


def _record_extension(result, stats):
    if result is not None and stats is not None:
        v_length, j_length = result.extended_bases
        stats.extended_v += int(v_length > 0)
        stats.extended_j += int(j_length > 0)
        stats.extended_both += int(v_length > 0 and j_length > 0)
        stats.extended_v_bases += v_length
        stats.extended_j_bases += j_length
    return result


def _extend_chunk(chunk):
    return tuple((i, _extend_inputs(_read_worker_panel, inputs, count)) for i, inputs, count in chunk)


def _extend_rows(panel, observed, remaining_ids, stats, pool, workers):
    # Object identity is local to the parent. Resolve overlap policy before
    # sending only surviving read bundles, then put results in their old slots.
    def jobs():
        for i, evidence in enumerate(observed):
            if isinstance(evidence, ExtensionCandidate):
                inputs = _extension_inputs(panel, evidence, remaining_ids, stats)
                observed[i] = None
                if inputs is not None:
                    yield i, inputs, len(evidence.reads)

    pending = jobs()
    chunks = iter(lambda: tuple(islice(pending, 16)), ())
    for i, result in _ordered_read_chunks(chunks, pool, workers, task=_extend_chunk):
        observed[i] = _record_extension(result, stats)


def _reserve_confirmed(unused, observations):
    needed = Counter(key for key, _ in observations)
    if any(unused[key] < n for key, n in needed.items()):
        raise ValueError("Missing unassigned fragment for confirmed junction")
    unused.subtract(needed)


def _recover_unassigned(counts, candidates, unused, preset, stats):
    """Allocate confirmed fragments to surviving keys or new, independent keys.

    Discard candidates attributable to an existing parent. Reserve each
    accepted source so it cannot contribute again as an unpaired fragment.
    """
    pending = defaultdict(dict)
    for (chain, sequence), items in candidates.items():
        existing = counts.get(chain, {}).get(sequence)
        if existing is not None:
            # Reserve before pairing so no physical read contributes twice.
            _reserve_confirmed(unused, items)
            existing.mate_support += len(items)
            if stats is not None:
                stats.record("mate_confirmed_reads", len(items), 0)
            continue
        clone = Clone()
        for _, junction in items:
            clone.add(junction)
        if len(sequence) >= preset.min_clone_length and min(clone.quality) >= preset.min_clone_quality:
            pending[chain][sequence] = clone
    for chain, additions in pending.items():
        existing = counts.get(chain, {})
        if preset.cluster_clones:
            _cluster_corrections(additions, preset, merge_counts=False)
            index = _EditIndex(existing.keys() | additions.keys())
        for sequence, clone in additions.items():
            if preset.cluster_clones and any(
                    parent in existing and _can_cluster(parent, sequence, existing[parent], clone, preset)
                    for parent in index.neighbors(sequence)):
                continue
            _reserve_confirmed(unused, candidates[chain, sequence])
            counts.setdefault(chain, {})[sequence] = clone
            if stats is not None:
                stats.record("mate_confirmed_junctions", clone.count)


def _joined_core_supported(clone, parameters):
    """Require both segment scores for a clone supported only by stitched reads.

    Direct observations can also use mate evidence. For an assembled-only
    key, a quality-rescued read must not certify an otherwise weak anchor.
    """
    if not clone.partial_pairs or clone.partial_pairs != clone.count:
        return True
    for kind in ("V", "J"):
        minimum = parameters.get(f"align.parameters.{kind.lower()}Parameters.minSumScore")
        if minimum is None:
            continue
        scores = clone.core_vj_scores.get(kind, ())
        if not any(score >= minimum for _, score in scores):
            return False
    return True


def _terminal_support(counts, support, stats):
    """Attach confirmed terminal reads to surviving exact keys, never to a parent."""
    recovered = 0
    for (chain, sequence), number in support.items():
        clone = counts.get(chain, {}).get(sequence)
        if clone is not None:
            clone.terminal_support += number
            recovered += number
    if stats is not None and recovered:
        stats.record("confirmed_terminal_reads", recovered, 0)
        stats.suppressed_terminal -= recovered
    return recovered


def _observed_partial_support(counts, fragments):
    """Match disjoint V/J observations to an existing clone without changing consensus.

    At least one member of each pair must span the complete clone sequence.
    Both members must identify that sequence uniquely at the observed end.
    Never count two partial reads that would require filling a gap.
    """
    indexes = defaultdict(lambda: defaultdict(list))
    for chain, clones in counts.items():
        for sequence, clone in clones.items():
            if len(sequence) < _MIN_OVERLAP:
                continue
            # Singletons can make a fragment ambiguous even though they are
            # not themselves eligible for extra support.
            indexes[chain, "V"][sequence[:_MIN_OVERLAP]].append((sequence, clone))
            indexes[chain, "J"][sequence[-_MIN_OVERLAP:]].append((sequence, clone))
    supporting = defaultdict(Counter)
    for (chain, kind, bases), multiplicity in fragments.items():
        if len(bases) < _MIN_OVERLAP or kind not in ("V", "J"):
            continue
        word = bases[:_MIN_OVERLAP] if kind == "V" else bases[-_MIN_OVERLAP:]
        matches = str.startswith if kind == "V" else str.endswith
        found = []
        for sequence, clone in indexes[chain, kind].get(word, ()):
            complete = matches(bases, sequence)
            if complete or matches(sequence, bases):
                found.append((sequence, clone, complete))
                if len(found) > 1:
                    break
        if len(found) == 1:
            sequence, clone, complete = found[0]
            overlap = sequence if complete else bases
            if clone.count > 1 and "N" not in overlap and len(set(overlap)) >= 3:
                supporting[chain, sequence][kind, complete] += multiplicity
    total = 0
    for (chain, sequence), observations in supporting.items():
        # Full V can pair with short J, full J with short V, and then the
        # remaining full observations can pair. No observation is reused.
        v_full = observations["V", True]
        j_full = observations["J", True]
        pairs = min(v_full + observations["V", False],
                    j_full + observations["J", False], v_full + j_full)
        counts[chain][sequence].mapped_partials += 2 * pairs
        total += 2 * pairs
    return total


def _recover_paired_exome(reads, panel, preset):
    if (len(reads) != 2 or getattr(panel, "seeded_dna_validation", False) is not True
            or not preset.extend_tcr or not preset.partial_rounds or preset.align_constant
            or preset.drop_partial or preset.overlapped_only):
        return False
    from .immune_dna_evidence import supports_round
    return supports_round(panel, preset.minimum_n_overlap, preset.minimum_n_overlap_share,
                          preset.minimum_partial_overlap, preset.partial_seed_length,
                          preset.minimum_partial_identity, preset.max_partial_quality)


def _clones(reads: tuple[Path, ...], panel: GermlinePanel, preset: Preset, *, quality_threshold: int,
            max_bad_fraction: float, merge_cluster_counts: bool, read_workers: int = 1,
            stats: AssemblyCounts | None = None, cuda_report=None, read_pool=None):
    counts = defaultdict(dict)
    deferred = []
    partials = []
    observed = []
    terminal = defaultdict(list)
    dna = None
    if _recover_paired_exome(reads, panel, preset):
        from .immune_dna_recovery import Recovery
        dna = Recovery(panel)
    with ExitStack() as stack:
        sources = [stack.enter_context(FastxFile(str(path))) for path in reads]
        single_fastq = reads[0].name.lower().endswith(FASTQ_SUFFIXES) if len(reads) == 1 else None
        if dna is not None and read_workers > 1:
            bundles = dna.packed_pairs(sources, stats)
        else:
            bundles = _validated_reads(sources, preset, stats, single_fastq=single_fastq)
        for evidence in _read_results(bundles, panel, read_workers, cuda_report, pool=read_pool, dna=dna):
            if stats is not None:
                stats.input_bundles += 1
            if isinstance(evidence, (Junction, _ConsensusChoice)):
                if stats is not None:
                    stats.complete += 1
                if preset.partial_rounds and preset.overlapped_only:
                    if stats is not None:
                        stats.suppressed_non_overlap += 1
                    continue
                observed.append(evidence)
            elif isinstance(evidence, ExtensionCandidate):
                observed.append(evidence)
                if evidence.partial is not None:
                    partials.append(evidence.partial)
                if stats is not None:
                    stats.extension_candidates += 1
                    stats.extension_only += int(evidence.partial is None)
            elif isinstance(evidence, Partial):
                partials.append(evidence)
    bridges = dna.prepare(observed, partials, stats) if dna is not None else 0
    # Exhaust every overlap round before extending or classifying quality.
    # Each native merged Junction already spans both CDR3 anchors.
    unmerged = []
    observed.extend(_partial_overlaps(
        partials, panel, min_n_overlap=preset.minimum_n_overlap, min_n_share=preset.minimum_n_overlap_share,
        rounds=preset.partial_rounds, minimum_overlap=preset.minimum_partial_overlap,
        seed_length=preset.partial_seed_length, identity=preset.minimum_partial_identity,
        max_quality=preset.max_partial_quality, drop_partial=preset.drop_partial or preset.overlapped_only,
        stats=stats, unmerged=unmerged,
    ))
    if bridges and stats is not None:
        stats.overlaps_by_round[0] += bridges
        stats.v_partial += bridges
        stats.j_partial += bridges
        stats.partial_rounds_executed = max(1, stats.partial_rounds_executed)
    # Keep object identity rather than sequence equality: two reads with the
    # same bases can have different partners and only one may have been used.
    remaining_ids = {id(part) for part in unmerged}
    remap = (getattr(panel, "recover_rna_support", False) is True
             and getattr(panel, "check_rna_seeds", False) is True
             and preset.partial_rounds > 0) and not (
        preset.drop_partial or preset.overlapped_only)
    unused = Counter()
    pending = defaultdict(list)
    if remap:
        extensions = {i: item.partial for i, item in enumerate(observed)
                      if isinstance(item, ExtensionCandidate) and item.partial is not None}
        extending = {id(part) for part in extensions.values()}
        for part in unmerged:
            if id(part) not in extending:
                key = part.hit.segment.chain, part.hit.segment.kind, part.read.sequence
                unused[key] += 1
                if part.fallback is not None:
                    pending[part.fallback.key].append((key, part.fallback))
        del extending
    del unmerged, partials
    if read_pool is not None:
        _extend_rows(panel, observed, remaining_ids, stats, read_pool, read_workers)
    else:
        for index, evidence in enumerate(observed):
            if isinstance(evidence, ExtensionCandidate):
                observed[index] = _extend_remaining(panel, evidence, remaining_ids, stats)
    if remap:
        for i, part in extensions.items():
            if observed[i] is None and id(part) in remaining_ids:
                unused[part.hit.segment.chain, part.hit.segment.kind, part.read.sequence] += 1
        del extensions
    del remaining_ids
    for index, junction in enumerate(observed):
        observed[index] = None
        if junction is None:
            continue
        if isinstance(junction, _ConsensusChoice):
            junction = junction.resolve(quality_threshold, max_bad_fraction)
        if not preset.assemble_contigs:
            junction.target = None
        if junction.terminal_joining_rescue:
            terminal[junction.key].append(junction)
        else:
            _accept_or_defer(junction, counts, deferred, quality_threshold, max_bad_fraction, stats)
    del observed
    # Keep terminal evidence separate from the consensus and cluster rank.
    # A terminal-only key already goes through _accept_or_defer exactly once.
    confirmed = Counter()
    for (chain, sequence), junctions in terminal.items():
        if sequence not in counts.get(chain, {}):
            for junction in junctions:
                _accept_or_defer(junction, counts, deferred, quality_threshold, max_bad_fraction, stats)
        else:
            if stats is not None:
                stats.suppressed_terminal += len(junctions)
            if remap:
                existing = counts[chain][sequence]
                if existing.count > existing.partial_pairs:
                    confirmed[chain, sequence] = sum(
                        not _low_quality_positions(j.read, quality_threshold) for j in junctions
                    )
    _rescue_low_quality(deferred, counts, preset.mapping_variant_budget, stats,
                        sequence_mapping=getattr(panel, "sequence_mapping", False) is True)
    # A fallback must never restore a key discarded by clustering.
    previously_seen = {key for key in pending if key[1] in counts.get(key[0], {})}
    if stats is not None:
        # Expose the same zero baselines for empty inputs and disabled stages.
        for stage in ("before_clustering", "parents_before_merging", "after_clustering",
                      "merged_satellites" if merge_cluster_counts else "discarded_satellites"):
            stats.record_cluster_support(stage, ())
    for clones in counts.values():
        if stats is not None:
            stats.record_cluster_support("before_clustering", clones.values())
        if preset.cluster_clones:
            _cluster_corrections(clones, preset, merge_counts=merge_cluster_counts, stats=stats)
        if stats is not None:
            stats.record_cluster_support("after_clustering", clones.values())
    if remap:
        _terminal_support(counts, confirmed, stats)
        for chain, sequence in previously_seen:
            if sequence not in counts.get(chain, {}):
                del pending[chain, sequence]
        _recover_unassigned(counts, pending, unused, preset, stats)
        mapped = _observed_partial_support(counts, unused)
        if stats is not None and mapped:
            stats.record("remapped_observed_partials", mapped, 0)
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
    # For resolved RNA the junction carries V/J anchors, not a precomputed
    # list of D references. Search the full locus inside the observed gap.
    resolve_d = kind == "D" and getattr(clone, "resolved_rna", False) is True
    if resolve_d:
        if len(span) * rules.scoring[0] < rules.minimum_score:
            return []
        support = Counter(s.name for s in panel.by_chain.get((chain, kind), ()))
    for name in support:
        segment = panel.segments[chain, kind, name]
        hit = (_align(span, segment, scoring=rules.scoring, reference_first=True) if resolve_d
               else _align(span, segment, scoring=rules.scoring))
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
    if (len(candidates) > rule.max_hits > 1 and _release_exome_alignment(panel.preset)
            and rule == _PRESETS["exome-seq"].contig_d_hits):
        if getattr(panel, "seeded_dna_validation", False) is True:
            from .immune_dna_annotation import capped_d_hits
            resolved = capped_d_hits(panel, chain, sequence, start, stop)
            if resolved is not None:
                return resolved
        # Only accept an overflow if a single exact target interval accounts
        # for the entire export cap. Never truncate an unresolved tied group.
        best_score = max(hit.score for hit in candidates)
        tied = [hit for hit in candidates if hit.score == best_score]
        if primary.score != best_score or any(hit.edits for hit in tied):
            return current
        intervals = defaultdict(list)
        for hit in tied:
            intervals[hit.start, hit.stop].append(hit)
        leaders = max(intervals.values(), key=len)
        if (len(leaders) == rule.max_hits and sum(len(group) >= len(leaders)
                                                  for group in intervals.values()) == 1):
            return sorted(leaders, key=lambda hit: hit.segment.name)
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
    if getattr(clone, "resolved_rna", False) is True:
        from .immune_replay.runtime_counts import guide_coverage

        coverage = guide_coverage(clone)

    def preferred(kind):
        counts = Counter()
        if getattr(clone, "resolved_rna", False) is True and kind in ("V", "J"):
            from .immune_replay.runtime_hit_scores import vj_scores

            candidates = vj_scores(clone, kind, panel.clone_rules[kind], panel=panel)
            if candidates:
                name = max(candidates, key=lambda pair: coverage.get((kind, pair[0]), 0).bit_count())[0]
                return panel.segments.get((chain, kind, name))
        for (name, _), count in clone.genes.get(kind, {}).items():
            counts[name] += count
        # CommandAssembleContigs.assembleContigs1 selects V/J by positions
        # covered at least once, not by the depth of repeated short hits.
        if counts and kind in ("V", "J") and all((kind, name) in clone.guide_coverage for name in counts):
            name = max(counts, key=lambda name: clone.guide_coverage[kind, name].bit_count())
        else:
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
    j_length = len(right)
    if c is not None:
        right += c.sequence

    settings = panel.preset.contig_parameters
    if not panel.preset.align_constant:
        settings = replace(settings, project_detached_v_edge=True, dna_clone_quality=panel.preset.beta_quality,
                           preserve_zero_bases=getattr(panel, "seeded_dna_validation", False) is True)
    if panel.preset.beta_quality and clone.count > 1:
        settings = replace(settings, beta_quality=True)
    fragments = clone.fragments
    junction_quality = clone.quality
    if getattr(clone, "resolved_rna", False) is True and not settings.subcloning_regions:
        settings = replace(settings, rna_j_length=j_length)
        if clone.core_votes:
            from .immune_replay.runtime_quality import apply_core

            junction_quality = apply_core(clone.quality, 0, len(cdr3), clone)
        if clone.satellite_fragments:
            fragments = fragments + clone.satellite_fragments
        if clone.mapped_fragments:
            from .immune_replay.runtime_targets import assigned

            fragments = assigned(fragments, clone.mapped_fragments, v, j)

    @lru_cache(maxsize=128)
    def align(bases, guide, *, anchored):
        # Align the original observations under the read rules. The public
        # clone alignments have their own scoring pass after consensus.
        scoring = (5, -8, -16, -3)
        segment = Segment("", chain, "", guide, None)
        if settings.resolved_rna:
            if anchored:
                from .immune_replay import runtime_targets

                return runtime_targets.anchored(bases, segment)
            scoring = panel.read_rules["V" if guide == left else "J"].scoring
        return _align(bases, segment, scoring=scoring, anchored=anchored)

    return assemble_contigs(cdr3, junction_quality, fragments, clone.count, (left, right), points, align, settings)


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
    clone_rules = panel.preset.contig_hits[3]
    germline = panel.by_chain.get((chain, "C"), ())
    totals, support = Counter(), Counter()
    full_mate_support = set()
    # Compare alternatives over the same observed bases on each end.
    spans = {}
    for (suffix, mate), count in clone.constant_reads.items():
        mates = tuple(dict.fromkeys((mate, mate.translate(COMPLEMENT)[::-1]))) if mate else ()
        scored = []
        for segment in germline:
            primary = _constant_read_alignment(suffix, segment, rules.scoring, False) if suffix else None
            # A read can begin inside a longer C reference. An exact suffix
            # spanning the entire observed target can corroborate an existing
            # leader, but must not establish or replace it by itself.
            internal = (primary is not None and primary.ref_start > 0 and not primary.edits
                        and primary.start == 0 and primary.stop == len(suffix)
                        and primary.score == len(suffix) * rules.scoring[0]
                        and getattr(panel, "check_rna_seeds", False) is True and clone.count == 1
                        and len(original) == 1 and original[0][1] == primary.score
                        and original[0][0] != segment.name and clone_rules == _PRESETS["rna-seq"].contig_hits[3])
            primary_score = (primary.score if primary is not None and (primary.ref_start == 0 or internal)
                             and primary.stop - primary.start >= rules.minimum_length
                             and primary.score >= rules.minimum_score else 0)
            partner_hits = [hit for bases in mates
                            if (hit := _constant_read_alignment(bases, segment, rules.scoring, True)) is not None
                            and (hit.start == 0 or hit.stop == len(bases))
                            and hit.score >= rules.minimum_score and hit.stop - hit.start >= rules.minimum_length]
            partner_score = max((hit.score for hit in partner_hits), default=0)
            if internal and partner_score:
                primary_score = 0
            if primary_score + partner_score >= rules.minimum_score:
                full_mate = any(hit.score == partner_score and hit.start == 0 and hit.stop == len(mate)
                                for hit in partner_hits)
                scored.append((segment.name, primary_score + partner_score, full_mate))
                if clone.count == 1:
                    spans[segment.name] = (
                        (primary.start, primary.stop) if primary_score else None,
                        frozenset((hit.start, hit.stop) for hit in partner_hits if hit.score == partner_score),
                    )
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
    # Constant-region candidates are scored from observed reads. A single
    # chosen contig hit can still have read-supported alternatives.
    if (getattr(panel, "check_rna_seeds", False) is True and clone.count == 1
            and clone_rules == _PRESETS["rna-seq"].contig_hits[3]
            and len(original) == 1 and len(selected) > 1 and selected[0] == original[0]
            and all(support[name] == clone.count and spans[name] == spans[names[0]] for name in names)):
        return selected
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


def _rna_disjoint_score(panel, clone, contig, upstream, v_hits, lo, hi):
    """Sum read scores only for two unchanged targets on one ordered V path."""
    if (getattr(panel, "check_rna_seeds", False) is not True or contig is None
            or clone.count != 1 or contig.count != 1 or clone.beta_reads != 1
            or len(v_hits) != 1 or len(upstream) != 1 or len(contig.upstream) != 1):
        return None
    block, (other,), _ = upstream[0]
    primary = v_hits[0]
    fragment = (contig.sequence, contig.quality, lo, hi)
    if (clone.fragments != Counter({(fragment, (block.sequence, block.quality)): 1})
            or other is None or other.segment != primary.segment or other.start != 0
            or other.stop != len(block.sequence) or other.ref_stop > primary.ref_start
            or primary.start != 0 or primary.anchor != lo or "N" in block.sequence):
        return None
    observed = _align(contig.sequence[:hi], primary.segment, scoring=panel.read_rules["V"].scoring)
    if (observed is None or observed.positions != primary.positions
            or clone.core_vj_scores.get("V") != Counter({(primary.segment.name, observed.score): 1})):
        return None
    seeds = dict(panel.seeded_export_validator.variable_on_observed_target(block.sequence))
    seed = seeds.get(primary.segment)
    if (seed is None or seed.score != other.score or (seed.r0, seed.r1) != (other.ref_start, other.ref_stop)
            or (seed.q0, seed.q1) != (0, len(block.sequence))):
        return None
    from .immune_seeded_alignment import _absolute_steps

    if (*((r, q) for r, q, _ in _absolute_steps(seed)), (seed.r1, seed.q1)) != other.positions:
        return None
    return observed.score + other.score


def _detached_dna_variable_hits(panel, chain, cdr3, contig, clone, lo, hi, primary, upstream, reported, *, rna=False):
    """Keep alternate V evidence confirmed on both original mate targets."""
    if (not rna and not panel.seeded_dna_export) or len(upstream) != 1 or sum(clone.fragments.values()) != clone.count:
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
        score = read_score + mate_score
        if mate_score < mate_primary.score * rules.relative_score:
            continue
        if rna:
            # The joint score cannot rescue a weak upstream alternate.
            # Require both clone support and the upstream trace.
            if score < reported * panel.clone_rules["V"].relative_score:
                continue
            if target_seed is not None:
                mate_seed = mate_seeds.get(segment)
                if mate_seed is None or mate_seed.score != mate_score:
                    continue
                path = (*((r, q) for r, q, _ in _absolute_steps(mate_seed)), (mate_seed.r1, mate_seed.q1))
                if path != mate_alternate.positions:
                    continue
        if score <= reported:
            alternatives.append((core, score))
    alternatives.sort(key=lambda item: (-item[1], item[0].segment.name))
    return alternatives[:panel.clone_rules["V"].max_hits - 1]


def _rna_disjoint_ties(panel, chain, cdr3, clone, contig, lo, hi, hits, upstream):
    """Resolve read-local V ties using an independently placed upstream mate."""
    if (getattr(panel, "check_rna_seeds", False) is not True or contig is None
            or len(hits) < 2 or len(upstream) != 1 or clone.partial_pairs
            or panel.clone_rules["V"] != _PRESETS["rna-seq"].clone_hits[0]
            or panel.preset.contig_hits[0] != _PRESETS["rna-seq"].contig_hits[0]):
        return None
    block, projections, points = upstream[0]
    single = ((block, projections[:1], points),)
    lead = hits[0]
    joint = _rna_disjoint_score(panel, clone, contig, single, hits[:1], lo, hi)
    if joint is None:
        return None
    # The target tie is local. A contig may only supersede it when the
    # primary placement is strongest on each end under either seed order.
    original = joint - projections[0].score
    tied = {h.segment for h in hits}
    mate_candidates = set()
    for reverse in (False, True):
        def seeded(sequence):
            return {g: a for g, a in panel.seeded_export_validator.variable_on_observed_target(
                sequence, reverse_merged=reverse) if g.chain == chain}
        target, mate = seeded(contig.sequence), seeded(block.sequence)
        if (not target or not mate or lead.segment not in mate
                or max(a.score for a in target.values()) != original
                or not tied <= {g for g, a in target.items() if a.score == original}
                or mate[lead.segment].score != projections[0].score
                or mate[lead.segment].score != max(a.score for a in mate.values())):
            return None
        mate_candidates.update(mate)
    alternatives = _detached_dna_variable_hits(
        panel, chain, cdr3, contig, clone, lo, hi, lead, single, joint, rna=True,
    )
    # Never discard an old alias still supported by the other end if its
    # complete replacement path cannot be verified.
    if not alternatives or not (tied & mate_candidates) <= {lead.segment, *(h.segment for h, _ in alternatives)}:
        return None
    return joint, alternatives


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
    if len(candidates) <= read_rule.max_hits:
        return v_hits
    # Scalar and Numba screens can report eligibility without an exact score.
    # Resolve those candidates before applying the tie cutoff, using the same
    # cached alignments as the ordinary read ranking.
    alignments = []
    for segment, value, batched in candidates:
        if value is not None and value < score:
            continue
        if value is not None and value > score:
            return v_hits
        hit = groups._candidate_hit(segment, value, batched, read_rule.scoring)
        if value is None and (hit is None or hit.score < score):
            continue
        if (hit is None or hit.score != score or hit.edits or hit.anchor != lo
                or hit.start != primary.start or hit.stop != primary.stop):
            return v_hits
        alignments.append(hit)
    if len(alignments) <= read_rule.max_hits:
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


def _tied_rna_v_cores(panel, chain, sequence, lo, hi, primary, hits, joining_start):
    """Keep the contig placement for the leader and CDR3 projections for verified ties."""
    if (joining_start is None or primary.stop > joining_start or primary.start != 0 or not primary.ref_start
            or primary.anchor != lo or not lo or "N" in sequence
            or panel.clone_rules["V"] != _PRESETS["rna-seq"].clone_hits[0]
            or panel.preset.contig_hits[0] != _PRESETS["rna-seq"].contig_hits[0]
            or not _release_alignment(panel.preset, "rna-seq")):
        return None
    lead = hits[0]
    if primary.positions != lead.positions or len(hits) > panel.clone_rules["V"].max_hits:
        return None
    from .immune_seeded_alignment import _absolute_steps

    # Equal scores need not imply equal reference bases. Require every
    # top-scoring read hit to have the same physical span and a complete
    # seed traceback in both orientations, before changing any output.
    if any(hit.score != lead.score or hit.start or hit.stop != lead.stop for hit in hits):
        return None
    for reverse in (False, True):
        seeded = panel.seeded_export_validator.variable_on_observed_target(sequence, reverse_merged=reverse)
        best = {gene: seed for gene, seed in seeded if gene.chain == chain and seed.score >= lead.score}
        if set(best) != {hit.segment for hit in hits}:
            return None
        for hit in hits:
            seed = best[hit.segment]
            path = (*((r, q) for r, q, _ in _absolute_steps(seed)), (seed.r1, seed.q1))
            if seed.score != hit.score or path != hit.positions:
                return None
    cores = [_anchored_variable_core(sequence[lo:hi], lo, hit, panel.read_rules["V"].scoring,
                                    allow_edits=True) for hit in hits[1:]]
    return cores if all(cores) else None


def _equivalent_singleton_v_hits(panel, chain, clone, sequence, qualities, lo, hi, v_hits, read_scores,
                                 *, joining_start=None):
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
    cores = _tied_rna_v_cores(panel, chain, sequence, lo, hi, primary, anchored, joining_start)
    if cores:
        read_scores.update({("V", hit.segment.name): anchored[0].score for hit in cores})
        return [primary, *cores]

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


def _complete_singleton_rna_v_hits(panel, chain, cdr3, clone, contig, candidates, v_hits, read_scores):
    """Verify additional RNA V projections against the unchanged singleton target."""
    rule = panel.clone_rules["V"]
    released = _PRESETS["rna-seq"]
    # Exact leaders can also have independent, lower-scoring V alternatives.
    if (not candidates or len(candidates) < 2 or len(v_hits) >= rule.max_hits
            or clone.count != 1 or contig.count != 1 or contig.upstream
            or clone.beta_reads != 1 or clone.overlap_seed_contexts
            or rule != released.clone_hits[0] or panel.preset.contig_hits[0] != released.contig_hits[0]
            or not _release_alignment(panel.preset, "rna-seq")):
        return v_hits
    sequence, lo = contig.sequence, contig.cdr3_start
    hi = lo + len(cdr3)
    if not lo or "N" in sequence or clone.fragments.get(((sequence, contig.quality, lo, hi), None)) != 1:
        return v_hits
    lead = candidates[0]
    primary = v_hits[0]
    if not primary.edits:
        # A missing edit list alone does not prove the observed V is exact.
        if (not getattr(panel, "check_rna_seeds", False)
                or sequence[primary.start:primary.stop] != primary.segment.sequence[primary.ref_start:primary.ref_stop]):
            return v_hits
    promoted = primary.segment != lead.segment
    if (lead.start or primary.start or primary.anchor != lo or lead.anchor != lo
            or candidates[1].score >= lead.score or lead.score != read_scores.get(("V", lead.segment.name))
            or (promoted and (len(v_hits) < 2 or v_hits[1].segment != lead.segment))):
        return v_hits

    from .immune_seeded_alignment import _absolute_steps

    # Resolve the read cap in seed order, before sorting retained ties for export.
    # A local score-only shortlist may already have discarded the cutoff tie.
    read_rule = panel.read_rules["V"]
    def shortlist(reverse):
        seeded = panel.seeded_export_validator.variable_on_observed_target(sequence, reverse_merged=reverse)
        return [(gene, hit) for gene, hit in seeded
                if gene.chain == chain and hit.score >= lead.score * rule.relative_score][:rule.max_hits]

    ranked = shortlist(False)
    if (len(ranked) <= len(v_hits) or ranked[0][0] != lead.segment or ranked[0][1].score != lead.score
            or ranked[1][1].score == lead.score):
        return v_hits
    retained = {hit.segment: hit for hit in v_hits}
    if not retained.keys() <= {gene for gene, _ in ranked}:
        return v_hits
    observed = {hit.segment: hit for hit in candidates}

    def same_projection(core, alternatives):
        return any(replace(core, segment=other.segment) == other for other in alternatives)

    additions = []
    verified = []
    for gene, seed in ranked:
        if seed.q0 != 0 or not read_rule.minimum_length <= seed.q1 <= primary.stop:
            return v_hits
        read = observed.get(gene) or _align(sequence[:hi], gene, scoring=read_rule.scoring)
        path = (*((r, q) for r, q, _ in _absolute_steps(seed)), (seed.r1, seed.q1))
        if read is None or read.score != seed.score or read.positions != path or read.anchor != lo:
            return v_hits
        if gene == primary.segment:
            if read.positions != primary.positions:
                return v_hits
            continue
        core = _anchored_variable_core(cdr3, lo, read, read_rule.scoring, allow_edits=True)
        if core is None:
            return v_hits
        if read.score >= lead.score * read_rule.relative_score:
            verified.append(core)
        elif not same_projection(core, verified):
            # A weaker candidate needs an identical core from a read-qualified
            # alternate. Keep the previous list if the full set cannot be verified.
            return v_hits
        if gene in retained:
            if retained[gene] != core or read_scores.get(("V", gene.name)) != read.score:
                return v_hits
            continue
        additions.append((core, read.score))
    # The target no longer records the original orientation. Unless a prior
    # alternate already supplies the same projection, require the same capped
    # seed paths under either orientation of the original read.
    corroborated = all(same_projection(core, v_hits[1:]) for core, _ in additions)
    if not corroborated and ranked != shortlist(True):
        return v_hits
    read_scores.update({("V", hit.segment.name): score for hit, score in additions})
    others = [*v_hits[1:], *(hit for hit, _ in additions)]
    others.sort(key=lambda hit: (-read_scores["V", hit.segment.name], hit.segment.name))
    return [primary, *others]


def _rna_overlap_v_score(panel, clone, contig, primary, lo, hi, original_score):
    """Verify an exact short overlap by projecting both raw V paths onto one contig."""
    if len(clone.fragments) != 1 or clone.partial_pairs:
        return None
    ((fragment, mate), count), = clone.fragments.items()
    if fragment is None or mate is None or count != 1:
        return None
    sequence = contig.sequence
    right, _, begin, end = fragment
    left = mate[0]
    offset = len(sequence) - len(right)
    overlap = len(left) - offset
    if (not 0 < overlap < panel.preset.minimum_mate_overlap
            or not 0 < offset < lo or len(left) > lo
            or (begin + offset, end + offset) != (lo, hi)
            or not sequence.startswith(left) or not sequence.endswith(right)):
        return None
    rule = panel.read_rules["V"]
    segment = primary.segment
    full = _align(sequence[:hi], segment, scoring=rule.scoring)
    prefix = _align(left, segment, scoring=rule.scoring)
    suffix = _align(right[:end], segment, scoring=rule.scoring)
    if (full is None or prefix is None or suffix is None or full.positions != primary.positions
            or prefix.start or prefix.stop != len(left) or prefix.score < rule.minimum_score
            or suffix.start or suffix.anchor != begin or suffix.score != original_score
            or full.positions[:len(prefix.positions)] != prefix.positions
            or tuple((r, q - offset) for r, q in full.positions if q >= offset) != suffix.positions):
        return None
    # Score the combined path once. A sum of the two raw scores counts the
    # shared bases twice, even for a one-base overlap.
    return full.score


def _rna_overlap_v_export(panel, chain, cdr3, clone, contig, hits, reported):
    """Verify a reconstructed short overlap without expanding ordinary merged-read candidates."""
    if (getattr(panel, "check_rna_seeds", False) is not True or contig is None
            or clone.count != 1 or contig.count != 1
            or clone.beta_reads != 1 or contig.upstream or clone.overlap_seed_contexts
            or not hits or len(hits) != len(reported)):
        return None
    rule = panel.clone_rules["V"]
    released = _PRESETS["rna-seq"]
    if (rule != released.clone_hits[0] or panel.preset.contig_hits[0] != released.contig_hits[0]
            or len(hits) >= rule.max_hits):
        return None
    sequence, lo = contig.sequence, contig.cdr3_start
    hi = lo + len(cdr3)
    primary = hits[0]
    if (not lo or primary.start or primary.anchor != lo or "N" in sequence
            or clone.core_vj_scores.get("V") != Counter({reported[0]: 1})):
        return None
    # Only the post-assembly overlap branch is enabled. Keep the original
    # merge marker to exclude the separate direction-based export path.
    if clone.rna_merged_reverse is not None or len(hits) != 1:
        return None
    best = _rna_overlap_v_score(panel, clone, contig, primary, lo, hi, reported[0][1])
    if best is None:
        return None

    from .immune_seeded_alignment import _absolute_steps

    # At a cutoff tie, take the original seed order before sorting for export.
    # The clone threshold applies to the full observed score, not the CDR3 core.
    def shortlist(reverse):
        seeds = panel.seeded_export_validator.variable_on_observed_target(sequence, reverse_merged=reverse)
        accepted = [(g, a) for g, a in seeds if g.chain == chain and a.score >= best * rule.relative_score]
        return sorted(accepted[:rule.max_hits], key=lambda item: (-item[1].score, item[0].name))

    ranked = shortlist(False)
    if not ranked or ranked[0][1].score != best or ranked[0][0] != primary.segment:
        return None
    # For post-assembly overlaps the original seed direction is unknown.
    if ranked != shortlist(True):
        return None
    observed = panel.read_rules["V"]
    projections = [primary]
    for gene, seed in ranked:
        if seed.q0 or not observed.minimum_length <= seed.q1 <= primary.stop:
            return None
        local = _align(sequence[:hi], gene, scoring=observed.scoring)
        path = (*((r, q) for r, q, _ in _absolute_steps(seed)), (seed.r1, seed.q1))
        if local is None or local.anchor != lo or local.score != seed.score or local.positions != path:
            return None
        if gene == primary.segment:
            if primary.positions != path:
                return None
            continue
        core = _anchored_variable_core(cdr3, lo, local, observed.scoring, allow_edits=True)
        if core is None:
            return None
        projections.append(core)
    if any(hit not in projections for hit in hits):
        return None
    return projections, [(g.name, a.score) for g, a in ranked]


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
                              supported_stop=None, extended_overlap=False):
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
    # A joined and subsequently extended read was already realigned as a
    # single target. Its V candidates must pass both read and clone cutoffs.
    relative = max(rule.relative_score, read_rule.relative_score) if extended_overlap else rule.relative_score
    secondary = [(segment, hit) for segment, hit in candidates
                 if segment != primary.segment and hit.score >= expected * relative]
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


def _merged_rna_vj_boundary(panel, chain, cdr3, clone, contig, primary, joining, scores):
    """Recover an observed V/J split hidden by an affine J extension."""
    if (getattr(panel, "check_rna_seeds", False) is not True or clone.rna_merged_reverse is None
            or clone.count != 1 or contig.count != 1 or clone.beta_reads != 1
            or contig.upstream or clone.overlap_seed_contexts or clone.partial_pairs
            or panel.clone_rules["V"] != _PRESETS["rna-seq"].clone_hits[0]
            or panel.preset.contig_hits != _PRESETS["rna-seq"].contig_hits):
        return None
    sequence, lo = contig.sequence, contig.cdr3_start
    hi = lo + len(cdr3)
    if (not lo or primary.start or primary.anchor != lo or joining.anchor != hi - 3
            or primary.stop <= joining.start + panel.preset.vj_overlap_window
            or "N" in sequence or clone.fragments.get(((sequence, contig.quality, lo, hi), None)) != 1):
        return None

    # The affine alignment can include a mismatching J prefix outside the
    # observed read path. Require both the CDR3 suffix and the original J hit
    # to identify the same split. Leave ambiguous or gapped seams alone.
    boundary = _joining_cdr3_core_start(sequence, lo, hi, joining, panel.read_rules["J"].scoring)
    if not lo <= joining.start < boundary < primary.stop <= joining.anchor:
        return None
    groups = panel._read_groups(sequence, detailed=True)
    observed_j = groups.get((chain, "J"))
    if len(observed_j) != 1:
        return None
    right = observed_j[0]
    if (right.segment != joining.segment or right.start != boundary or right.anchor != joining.anchor
            or right.score != scores.get(("J", right.segment.name))
            or right.positions != joining.positions[boundary - joining.start:]):
        return None

    candidates = groups.get((chain, "V"))
    raw = scores.get(("V", primary.segment.name))
    winner = _contig_variable_hit(candidates, lo, boundary, primary, raw)
    if (winner is None or candidates[0].positions != primary.positions or winner.stop <= primary.stop
            or winner.stop > joining.anchor or winner.score >= raw):
        return None
    extended = _align(sequence[:hi], winner.segment, scoring=panel.preset.contig_hits[0].scoring)
    if extended is None or extended.positions != winner.positions:
        return None
    overlap = extended.stop - boundary
    cut = extended.ref_stop - overlap
    if (extended.positions[-overlap - 1:] != tuple((cut + i, boundary + i) for i in range(overlap + 1))
            or sequence[boundary:extended.stop] != extended.segment.sequence[cut:extended.ref_stop]):
        return None

    # Use the actual merged orientation to resolve the read shortlist. Only
    # promote a coverage winner if every retained path has independent support.
    from .immune_seeded_alignment import _absolute_steps

    rule = panel.clone_rules["V"]
    seeded = panel.seeded_export_validator.variable_on_observed_target(
        sequence, reverse_merged=clone.rna_merged_reverse,
    )
    ranked = [(g, s) for g, s in seeded if g.chain == chain and s.score >= raw * rule.relative_score][:rule.max_hits]
    if (not ranked or ranked[0][0] != primary.segment or ranked[0][1].score != raw
            or winner.segment not in {g for g, _ in ranked}):
        return None
    scoring = panel.read_rules["V"].scoring
    others = []
    for gene, seed in ranked:
        read = _align(sequence[:hi], gene, scoring=scoring)
        path = (*((r, q) for r, q, _ in _absolute_steps(seed)), (seed.r1, seed.q1))
        if (read is None or read.score != seed.score or read.positions != path or read.start
                or read.anchor != lo or read.stop > winner.stop):
            return None
        if gene == winner.segment:
            if read.positions != winner.positions:
                return None
            continue
        projected = _anchored_variable_core(cdr3, lo, read, scoring, allow_edits=True)
        if projected is None:
            return None
        others.append((projected, read.score))
    others.sort(key=lambda item: (-item[1], item[0].segment.name))
    left = replace(extended, ref_stop=cut, stop=boundary, positions=extended.positions[:-overlap])
    # As in the ordinary coverage-promotion path, keep the original read
    # scores for alternatives and place the winner just above the old leader.
    reported = [(winner.segment.name, raw + 1)]
    reported.extend((hit.segment.name, score) for hit, score in others)
    return [left, *(hit for hit, _ in others)], right, extended, reported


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
    factory = panel.preset.contig_hits if contig is not None else panel.preset.clone_hits
    v_hits = _ranked_hits(panel, chain, "V", clone, sequence, stop=hi, rules=factory[0])
    j_hits = _ranked_hits(panel, chain, "J", clone, sequence, start=lo, rules=factory[2])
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
                extended = _align(sequence[:hi], covered.segment, scoring=factory[0].scoring)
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
                        additional = factory[0].max_hits - len(v_hits)
                        if demoted is not primary and additional > 0:
                            verified = _verified_contig_v_hits(candidates, covered, cdr3, lo, boundary, rule.scoring)
                            for hit, score in islice(verified, additional):
                                v_hits.append(hit)
                                read_scores["V", hit.segment.name] = score
            if (contig is not None and panel.preset.align_constant and v_hits[0].stop <= j_start
                    and len(j_hits) == 1 and j_hits[0].anchor == hi - 3):
                v_hits = _complete_singleton_rna_v_hits(
                    panel, chain, cdr3, clone, contig, candidates, v_hits, read_scores,
                )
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
    v_hits = _equivalent_singleton_v_hits(
        panel, chain, clone, sequence, qualities, lo, hi, v_hits, read_scores,
        joining_start=j_hits[0].start if contig is not None and not contig.upstream and len(j_hits) == 1 else None,
    )
    has_variable_aliases = len(v_hits) > v_count_before_aliases
    v_hits = _shared_target_variable_hits(panel, chain, cdr3, clone, contig, lo, hi, v_hits, read_scores)
    if contig is not None and not contig.upstream and panel.preset.align_constant and len(v_hits) == 1:
        primary = v_hits[0]
        key = "V", primary.segment.name
        if key in read_scores:
            read_scores[key] = _fixed_variable_read_score(panel, sequence, hi, primary, read_scores[key])
    upstream = _upstream_v_targets(panel, contig, v_hits)
    paired_rna_score = _rna_disjoint_score(panel, clone, contig, upstream, v_hits, lo, hi)
    if paired_rna_score is not None:
        read_scores["V", v_hits[0].segment.name] = paired_rna_score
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
            extended_overlap=bool(verified_dna_target and clone.partial_pairs == clone.count
                                  and clone.imputed_joining_scores.total() == clone.count),
        )
        if verified_dna_target and getattr(panel, "seeded_dna_validation", False) is True:
            from .immune_dna_annotation import paired_v_alternatives
            v_hits = paired_v_alternatives(panel, chain, sequence, lo, hi, clone, v_hits, read_scores)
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
                           rules=factory[1])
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
    c_hits = _ranked_hits(panel, chain, "C", clone, sequence, start=j_hits[0].stop if j_hits else hi,
                          rules=factory[3])
    alignments = {"V": v_hits, "D": d_hits, "J": j_hits, "C": c_hits}
    reported_hits = {
        kind: [(hit.segment.name, read_scores.get((kind, hit.segment.name), float(hit.score))) for hit in hits]
        for kind, hits in alignments.items()
    }
    if getattr(clone, "resolved_rna", False) is True and contig is not None:
        # Only the original targets support C calls. An empty candidate set
        # is conclusive, even if a local scan of the consensus finds a match.
        reported_hits["C"] = clone.constant_scores(panel.preset.contig_hits[3])
    elif (contig is not None and contig.count == clone.count and panel.preset.align_constant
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
    if has_variable_aliases and upstream and "V" not in unprojected:
        resolved = _rna_disjoint_ties(panel, chain, cdr3, clone, contig, lo, hi, v_hits, upstream)
        if resolved is not None:
            score, extra = resolved
            alignments["V"] = [v_hits[0], *(h for h, _ in extra)]
            reported_hits["V"] = [(v_hits[0].segment.name, score), *((h.segment.name, n) for h, n in extra)]
            upstream = tuple((block, [projections[0], *([None] * len(extra))], points)
                             for block, projections, points in upstream)
    if (contig is not None and (not panel.preset.align_constant or paired_rna_score is not None)
            and upstream and len(v_hits) == 1
            and (reported := read_scores.get(("V", v_hits[0].segment.name))) is not None):
        new_v = _detached_dna_variable_hits(
            panel, chain, cdr3, contig, clone, lo, hi, v_hits[0], upstream, reported, rna=paired_rna_score is not None,
        )
        if new_v:
            alignments["V"].extend(hit for hit, _ in new_v)
            reported_hits["V"].extend((hit.segment.name, score) for hit, score in new_v)
            upstream = tuple((block, [*projections, *([None] * len(new_v))], points)
                             for block, projections, points in upstream)
    if (getattr(panel, "check_rna_seeds", False) is True and contig is not None
            and clone.count == contig.count == 1 and not contig.upstream
            and clone.fragments.get(((sequence, qualities, lo, hi), None)) == 1
            and lo and len(alignments["V"]) > 1 and not clone.overlap_seed_contexts):
        for i, hit in enumerate(alignments["V"][1:], 1):
            if hit.start == 0 and hit.anchor == lo:
                core = _anchored_variable_core(cdr3, lo, hit, panel.read_rules["V"].scoring, allow_edits=True)
                if core is not None:
                    alignments["V"][i] = core
    completed = _rna_overlap_v_export(panel, chain, cdr3, clone, contig, alignments["V"], reported_hits["V"])
    if completed is not None:
        alignments["V"], reported_hits["V"] = completed
    if (contig is not None and not unprojected and not upstream and not d_hits
            and len(alignments["V"]) == len(alignments["J"]) == 1):
        split = _merged_rna_vj_boundary(
            panel, chain, cdr3, clone, contig, alignments["V"][0], alignments["J"][0], read_scores,
        )
        if split is not None:
            variables, right, extended, reported_hits["V"] = split
            # Report the score before clipping and project coordinates only.
            unprojected.update(V=extended, J=alignments["J"][0])
            alignments.update(V=variables, J=[right])
    if getattr(clone, "resolved_rna", False) is True:
        from .immune_replay import runtime_hit_scores

        alignments, reported_hits, upstream, unprojected = runtime_hit_scores.resolve(
            panel, chain, cdr3, clone, sequence, lo, hi, alignments, reported_hits,
            contig=contig, upstream=upstream, unprojected=unprojected,
        )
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
        if leader is not None and (hit.ref_start < leader or
                                   (getattr(clone, "resolved_rna", False) is True and hit.ref_start == leader)):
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
    if getattr(clone, "resolved_rna", False) is True and clone.core_votes:
        from .immune_replay import runtime_quality

        qualities = runtime_quality.apply_core(qualities, lo, hi, clone)
    elif contig is not None and panel.preset.beta_quality and clone.beta_reads > 1:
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
    downstream = ()
    if contig is not None and contig.downstream:
        from .immune_replay.runtime_targets import downstream_targets

        downstream = downstream_targets(panel, contig, alignments["J"])
        targets += tuple((block.sequence, block.quality, projected) for block, _, projected in downstream)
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
            alignment_text.append(";".join("," * (len(targets) - 1) for _ in reported_hits["C"]))
            continue
        formatted = []
        for index, hit in enumerate(hits):
            leading = [""] * len(upstream)
            if contig is not None and kind in ("V", "J"):
                core, extension = factory["VDJC".index(kind)].scoring, panel.read_rules[kind].scoring
                # Boundary projection does not replace the pre-projection alignment score.
                scored = unprojected.get(kind, hit) if index == 0 else hit
                score_stop = hi
                if kind == "J" and index == 0 and getattr(clone, "resolved_rna", False) is True:
                    score_stop = runtime_hit_scores.scoring_end(clone, cdr3, hi)
                primary = _hit_text(hit, score=_contig_hit_score(scored, sequence, lo, score_stop, core, extension))
                if kind == "V":
                    leading = [_hit_text(projected[index]) if projected[index] is not None else ""
                               for _, projected, _ in upstream]
            else:
                primary = _hit_text(hit)
            trailing = [_hit_text(h) if h is not None and kind == "J" and index == 0 else ""
                        for _, h, _ in downstream]
            formatted.append(",".join((*leading, primary, *trailing)))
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


def _export_chain_matches(panel, chain, fields):
    # CommandExportClones.test checks the best V, J and C hits independently.
    selected = panel.preset.export_chains
    return any(name and not selected.isdisjoint(panel.segments[chain, kind, name].chains)
               for kind, name in zip("VDJC", fields[2:6], strict=True) if kind != "D")


def _release_read_fraction(value):
    if not 0 < value < 0.001:
        return str(value)
    significand, exponent = format(Decimal(str(value)), "E").split("E")
    if "." not in significand:
        significand += ".0"
    return f"{significand}E{int(exponent)}"


def _analysis_report(panel, merge_cluster_counts, stats):
    """Record actual native settings separately from external release checks."""
    preset = panel.preset
    steps = ["align", *(["assemblePartial"] * preset.partial_rounds)]
    if preset.extend_tcr:
        steps.append("extend")
    steps.append("assemble")
    if preset.assemble_contigs:
        steps.append("assembleContigs")
    # CommandAnalyze schedules a non-empty QC block on the last binary
    # artifact, before export. Never derive a result from exported clones.
    producer = steps[-1]
    checks = {"status": "disabled", "scheduled_by_release": False, "executed": False}
    if preset.quality_checks:
        checks = {
            "status": "unavailable", "after": producer, "scheduled_by_release": True, "executed": False,
            "reason": "MiXCR 4.7.0 QC supports() and check() are external to the public CLI source",
            "configured_checks": [asdict(check) for check in preset.quality_checks],
        }
        steps.append("qc")
    steps.append("exportClones")
    native = ["align"]
    native.extend(["assemblePartial"] * stats.partial_rounds_executed)
    if preset.extend_tcr:
        native.append("extend")
    native.append("assemble")
    if preset.assemble_contigs:
        native.append("assembleContigs")
    native.append("exportClones")
    clustering = {"enabled": preset.cluster_clones}
    if preset.cluster_clones:
        clustering.update(
            configured_filter=preset.configured_cluster_filter,
            native_method=("binomial_tail" if preset.cluster_mutation_probability is None
                           else "relative_concentration_with_indel_check"),
            specific_mutation_probability=preset.cluster_mutation_probability,
            correction_power=preset.cluster_correction_power, background_indel_rate=preset.cluster_indel_rate,
            background_substitution_rate=preset.cluster_substitution_rate,
            search_depth=preset.cluster_depth, allowed_n_region_mutations=preset.cluster_n_mutations,
            add_reads_count=merge_cluster_counts,
        )
        if preset.configured_cluster_filter == "advanced":
            clustering["release_implementation"] = "unavailable"
            clustering["native_approximation"] = True
            clustering["specific_mutation_probability_source"] = (
                "native fallback, absent in release advanced" if preset.cluster_mutation_probability is not None
                else "not used"
            )
        if preset.poisson_clustering:
            clustering.update(native_method="poisson_strict_tail", specific_mutation_probability=None,
                              specific_mutation_probability_source="not used", empirical_phred_floor=40)
    return {
        "preset": preset.name, "release_plan": steps, "native_steps": native, "library_name": preset.library_name,
        "anchor_screen": panel.anchor_screen_enabled, "seeded_dna_export": panel.seeded_dna_export,
        "seeded_dna_validation": panel.seeded_dna_validation,
        "export": {
            "input_step": producer, "group_by_chain": preset.group_by_chain, "split_chains": preset.split_chains,
            "header": preset.export_header, "sort_by": "CDR3" if preset.sort_by_sequence else "count",
            "chains": sorted(preset.export_chains), "filter_out_of_frames": preset.filter_out_of_frame,
            "filter_stops": preset.filter_stops,
        },
        "preclone_source": "untagged_alignments", "species": "hsa",
        "split_by_sample": preset.split_by_sample, "sample_groups": 1,
        "reference": panel.reference_report, "read_limit": preset.read_limit,
        "native_read_hit_rules": {kind: asdict(rule) for kind, rule in panel.read_rules.items()
                                  if kind != "C" or preset.align_constant},
        "native_candidate_limits": {
            "junction_length": [_NATIVE_JUNCTION_FLOOR, _NATIVE_JUNCTION_CEILING],
            "short_j_quality": _NATIVE_SHORT_J_QUALITY, "extended_mate_quality": _NATIVE_EXTENDED_MATE_QUALITY,
            "stable_target_quality": _NATIVE_STABLE_TARGET_QUALITY, "stable_target_window": _NATIVE_STABLE_TARGET_WINDOW,
        },
        "native_clone_hit_rules": {kind: asdict(rule) for kind, rule in panel.clone_rules.items()
                                   if kind != "C" or preset.align_constant},
        "native_contig_hit_rules": {kind: asdict(rule) for kind, rule in zip("VDJC", preset.contig_hits, strict=True)
                                    if kind != "C" or preset.align_constant} if preset.assemble_contigs else None,
        # The three native switches below are set per clone by
        # _assembled_variants. Their dataclass defaults are not preset values.
        "contig_parameters": {
            key: value for key, value in asdict(preset.contig_parameters).items()
            if key not in {"beta_quality", "project_detached_v_edge", "dna_clone_quality", "rna_j_length",
                           "preserve_zero_bases"}
        } if preset.assemble_contigs else None,
        "external_parameters_not_reproduced": dict(
            preset.external_parameters or _external_parameters(
                {}, {}, {}, align_constant=preset.align_constant, partial_rounds=preset.partial_rounds,
                contig_factory={} if preset.assemble_contigs else None)),
        "trimming": {"quality_threshold": preset.trim_quality, "window": preset.trim_window},
        "mate_merging": {
            "enabled": preset.overlap_paired_reads, "quality_algorithm": preset.mate_quality_merging,
            "minimum_overlap": preset.minimum_mate_overlap, "minimum_identity": preset.minimum_mate_identity,
            "minimum_match_quality": preset.minimum_mate_match_quality, "maximum_quality": preset.max_mate_quality,
        },
        "partial_merging": {
            "rounds": preset.partial_rounds, "quality_algorithm": preset.partial_quality_merging,
            "allow_partial_alignments": preset.allow_partial_alignments, "drop_partial": preset.drop_partial,
            "overlapped_only": preset.overlapped_only,
            "minimum_overlap": preset.minimum_partial_overlap, "minimum_identity": preset.minimum_partial_identity,
            "minimum_n_overlap": preset.minimum_n_overlap, "minimum_n_share": preset.minimum_n_overlap_share,
            "seed_length": preset.partial_seed_length, "maximum_quality": preset.max_partial_quality,
        },
        "extension": {
            "enabled": preset.extend_tcr, "chains": "TCR", "quality": preset.extension_quality,
            "minimum_v_score": preset.minimum_extend_v_score, "minimum_j_score": preset.minimum_extend_j_score,
        },
        "bad_quality_threshold": preset.bad_quality, "max_bad_points_fraction": preset.max_bad_fraction,
        "minimum_clone_quality": preset.min_clone_quality, "minimum_clone_length": preset.min_clone_length,
        "mapping_variant_budget": preset.mapping_variant_budget, "beta_quality": preset.beta_quality,
        "clustering": clustering, "release_qc": checks,
    }


def write_immune_clonotypes(reads: tuple[Path, ...], reference: Path, output: Path, stem: str, *,
                           rna: bool, preset_name: str | None = None, preset_spec: Path | None = None,
                           quality_threshold: int | None = None, max_bad_fraction: float | None = None,
                           merge_cluster_counts: bool | None = None, read_workers: int = 1,
                           anchor_screen: bool | None = False, seeded_dna_validation: bool = False,
                           assembly_counts: dict | None = None, analysis_report: dict | None = None,
                           force_overwrite: bool = False, cuda: bool = False,
                           cuda_report: dict | None = None, recover_rna_support: bool = False,
                           poisson_clustering: bool = False, count_join_sources: bool = False,
                           sequence_mapping: bool = False) -> list[Path]:
    if len(reads) not in {1, 2}:
        raise ValueError("Immune clonotype assembly requires one or two FASTQs")
    if type(read_workers) is not int or read_workers < 1:
        raise ValueError("Immune clonotype read workers must be positive")
    if not isinstance(force_overwrite, bool):
        raise ValueError("Expected a boolean for MiXCR force_overwrite")
    if not isinstance(cuda, bool):
        raise ValueError("Set options.mixcr_cuda to true or false")
    for path in reads:
        if not path.exists():
            raise FileNotFoundError(f"MiXCR input file does not exist: {path}")
        # CommandAlign permits FASTA only for a single file. Apply the
        # repository's supported FASTQ suffixes before even a zero-read run.
        if len(reads) == 2 and not path.name.lower().endswith(FASTQ_SUFFIXES):
            raise ValueError(f"Paired MiXCR inputs must both be FASTQ files: {path}")
        if len(reads) == 1 and not path.name.lower().endswith(FASTQ_SUFFIXES + _FASTA_SUFFIXES):
            raise ValueError(f"Single-end MiXCR input must be a FASTQ or FASTA file: {path}")
    prefix = f"{stem}." if stem else ""
    template = output / f"{prefix}clones.tsv"
    # MiXCRCommandWithOutputs checks the declared output before run1.
    # The task graph explicitly allows rebuilding its own discovered files.
    if not force_overwrite and template.exists():
        raise FileExistsError(f"MiXCR output already exists: {template}")
    name = preset_name or ("rna-seq" if rna else "exome-seq")
    preset = load_clonotype_preset(name, preset_spec)
    standard_dna = not rna and _release_exome_alignment(preset)
    if anchor_screen is None:
        anchor_screen = standard_dna
    if quality_threshold is None:
        quality_threshold = preset.bad_quality
    if max_bad_fraction is None:
        max_bad_fraction = preset.max_bad_fraction
    if merge_cluster_counts is None:
        merge_cluster_counts = preset.add_cluster_reads
    if not isinstance(merge_cluster_counts, bool):
        raise ValueError("Set mixcr_add_cluster_reads to true or false")
    if quality_threshold < 0 or not 0 <= max_bad_fraction <= 1:
        raise ValueError("Invalid immune clonotype quality thresholds")
    if (quality_threshold, max_bad_fraction) != (preset.bad_quality, preset.max_bad_fraction):
        preset = replace(preset, bad_quality=quality_threshold, max_bad_fraction=max_bad_fraction)
    if not isinstance(poisson_clustering, bool):
        raise ValueError("poisson_clustering must be boolean")
    if poisson_clustering:
        if preset.configured_cluster_filter != "advanced":
            raise ValueError("Poisson clustering requires the advanced filter")
        preset = replace(preset, poisson_clustering=True, cluster_mutation_probability=None)
    panel = GermlinePanel(reference, preset, anchor_screen=anchor_screen,
                          seeded_dna_validation=seeded_dna_validation and standard_dna,
                          seeded_dna_export=standard_dna)
    if not isinstance(recover_rna_support, bool):
        raise ValueError("recover_rna_support must be boolean")
    # Experimental accounting is opt-in until independently validated.
    panel.recover_rna_support = rna and recover_rna_support
    if not isinstance(count_join_sources, bool):
        raise ValueError("count_join_sources must be boolean")
    panel.count_join_sources = count_join_sources
    if not isinstance(sequence_mapping, bool):
        raise ValueError("sequence_mapping must be boolean")
    panel.sequence_mapping = sequence_mapping
    output.mkdir(exist_ok=True, parents=True)
    stats = AssemblyCounts() if assembly_counts is not None or analysis_report is not None else None
    if rna and len(reads) == 2 and getattr(panel, "check_rna_seeds", False) is True:
        from .immune_replay import runtime
        if runtime.supports(panel, preset, merge_cluster_counts):
            if cuda and cuda_report is not None:
                cuda_report["fallback"] = "paired_rna_cpu"
            return runtime.write(reads, panel, read_workers, stats, assembly_counts, analysis_report,
                                 output, prefix, template, force_overwrite)
    accelerator = None
    if cuda:
        if rna and not anchor_screen and _release_alignment(preset, "rna-seq"):
            accelerator = cuda_report if cuda_report is not None else {}
        elif cuda_report is not None:
            cuda_report["fallback"] = "unsupported_alignment"
    # Keep the existing spawn workers for expensive RNA clone annotations.
    # Ordered IDs, chain grouping, fractions, stats and I/O stay in the parent.
    with ExitStack() as stack:
        pool = None
        if (rna and read_workers > 1 and not anchor_screen and preset.assemble_contigs
                and preset.export_chains == _CHAINS and _release_alignment(preset, "rna-seq")):
            pool = stack.enter_context(_read_pool(panel, read_workers))
        return _assemble_and_export(
            reads, panel, preset, quality_threshold, max_bad_fraction, merge_cluster_counts,
            read_workers, stats, accelerator, pool, assembly_counts, analysis_report, output, prefix,
            template, force_overwrite,
        )


def _assemble_and_export(reads, panel, preset, quality_threshold, max_bad_fraction, merge_cluster_counts,
                         read_workers, stats, accelerator, pool, assembly_counts, analysis_report,
                         output, prefix, template, force_overwrite):
    # Paired exome extension previously discarded the input pool and aligned
    # the remaining bundles serially. Keep it through extension only. Export
    # still uses the original panel and ordering in the parent.
    with ExitStack() as stack:
        read_pool = pool
        if pool is None and read_workers > 1 and _recover_paired_exome(reads, panel, preset):
            read_pool = stack.enter_context(_read_pool(panel, read_workers))
        counts = _clones(reads, panel, preset, quality_threshold=quality_threshold, max_bad_fraction=max_bad_fraction,
                         merge_cluster_counts=merge_cluster_counts, read_workers=read_workers, stats=stats,
                         cuda_report=accelerator, read_pool=read_pool)
    panel.hits.cache_clear()
    panel.read_groups.cache_clear()
    inputs = []
    verify_joined = (getattr(panel, "recover_rna_support", False) is True
                     and getattr(panel, "check_rna_seeds", False) is True)
    parameters = dict(preset.external_parameters) if verify_joined else {}
    for chain in sorted(counts):
        for cdr3, clone in counts[chain].items():
            if len(cdr3) < preset.min_clone_length:
                if stats is not None:
                    stats.record("short_cdr3", clone.count)
                continue
            if min(clone.quality) < preset.min_clone_quality:
                if stats is not None:
                    stats.record("low_clone_quality", clone.count)
                continue
            if verify_joined and not _joined_core_supported(clone, parameters):
                if stats is not None:
                    stats.record("weak_joined_anchors", clone.source_count)
                continue
            inputs.append((chain, cdr3, clone, clone.source_count))

    def ordering(row):
        nucleotide_key = row[1].translate(_CLONE_NUCLEOTIDE_ORDER)
        if preset.sort_by_sequence:
            # Only CDR3 is assembled in this untagged workflow. A chain/CDR3
            # pair has one input clone, irrespective of alternate gene calls.
            return nucleotide_key, row[0]
        return row[3], nucleotide_key

    inputs.sort(key=ordering, reverse=not preset.sort_by_sequence)
    if stats is not None:
        # CommandAssemble finishes its count before any contig cancellations
        # or splits. Keep the completed step visible even for an empty set.
        assembled_reads = sum(row[3] for row in inputs)
        stats.record("assembled", assembled_reads, len(inputs))
        extra_bundles = sum(row[2].partial_pairs + row[2].additional_bundles for row in inputs)
        if extra_bundles:
            stats.clone_flow["assembled"]["additional_partial_bundles"] = extra_bundles
        if preset.assemble_contigs:
            stats.record("contig_inputs", assembled_reads, len(inputs))
    retained = []
    assembled = _assemble_rows(inputs, panel, pool, read_workers)
    for input_id, (entry, variants) in enumerate(zip(inputs, assembled, strict=True)):
        chain, cdr3, clone, count = entry
        if not preset.assemble_contigs:
            retained.append((chain, cdr3, clone, count, None, input_id))
            continue
        # CommandAssembleContigs.assembleContigs0 cancels a clone only after
        # it entered the contig stage. Keep the original input IDs and counts.
        # Native calls cannot reproduce FullSeqAssembler.checkGeneCompatibility.
        if variants is None:
            if stats is not None:
                stats.record("missing_v_or_j", count)
            continue
        if stats is not None and not variants:
            stats.record("no_contig_output", count)
        for variant in variants:
            # CommandAssembleContigs assigns IDs in ordered emission order,
            # then sorts the clone set again without renumbering split clones.
            # A split contig has no fragment-to-variant provenance. Do not
            # assign a second bundle to a branch without that evidence.
            weight = count if len(variants) == 1 and variant.count == clone.count else variant.count
            retained.append((chain, cdr3, clone, weight, variant, len(retained)))
    if preset.assemble_contigs:
        retained.sort(key=ordering, reverse=not preset.sort_by_sequence)
    return _export_retained(retained, panel, preset, merge_cluster_counts, read_workers, stats, pool,
                            assembly_counts, analysis_report, output, prefix, template, force_overwrite)


def _export_retained(retained, panel, preset, merge_cluster_counts, read_workers, stats, pool,
                     assembly_counts, analysis_report, output, prefix, template, force_overwrite, *, verify_keys=False):
    grouped = defaultdict(list)
    if stats is not None:
        stats.record("before_export", sum(row[3] for row in retained), len(retained))
        stats.record("exported", 0, 0)
    if analysis_report is not None:
        # Record the QC boundary on the initial clone set, before filtering,
        # grouping, file splitting or writing any clone-level output.
        analysis_report.update(_analysis_report(panel, merge_cluster_counts, stats))
    # CommandExportClones checks the initial set's used genes when it opens
    # the assembled input. An export-only restriction cannot gate alignment.
    if preset.export_chains.isdisjoint(locus for gene in panel.segments.values() for locus in gene.chains):
        raise ValueError("None of the requested export chains occur in the alignment reference")
    precomputed = {}
    for chain, cdr3, clone, count, variant, number in retained:
        if preset.filter_out_of_frame and len(cdr3) % 3:
            if stats is not None:
                stats.record("out_of_frame", count)
            continue
        if preset.filter_stops and "*" in _feature_amino_acids(cdr3):
            if stats is not None:
                stats.record("stop_codon", count)
            continue
        if preset.export_chains != _CHAINS:
            fields = _export_clone(panel, chain, cdr3, clone, assemble_contigs=preset.assemble_contigs, contig=variant)
            if not _export_chain_matches(panel, chain, fields):
                if stats is not None:
                    stats.record("chain_filtered", count)
                continue
            precomputed[number] = fields
        grouped[chain if preset.split_chains else ""].append((number, chain, cdr3, clone, count, variant))
    if not retained:
        grouped[""] = []
    reports = []
    release_export = preset.explicit_export_fields
    # CommandExportClonesTest expects a single column even when a field
    # duplicates part of a composite option. Keep the first position and
    # use the same selection for rows, empty-file headers and the receipt.
    export_fields = tuple(dict.fromkeys(preset.export_fields))
    export_columns = tuple((_FIELDS.index(column), release_export and column.endswith("HitsWithScore"))
                           for column in export_fields)
    header = (
        tuple(_RELEASE_EXPORT_NAMES.get(column, column) for column in export_fields)
        if release_export else export_fields
    )
    if analysis_report is not None:
        analysis_report["export"].update(
            columns=list(header), output_files=len(grouped),
            initial_set_empty=not retained, all_filtered=bool(retained) and not grouped,
        )
    paths = {group: (output / f"{prefix}clones_{group}.tsv" if group else template) for group in grouped}
    if not force_overwrite:
        for path in paths.values():
            if path.exists():
                raise FileExistsError(f"MiXCR output already exists: {path}")
    for group in sorted(grouped):
        path = paths[group]
        reports.append(path)
        entries = grouped[group]
        # CommandExportClones splits files before computing within-group fractions.
        totals = Counter()
        for _, chain, _, _, count, _ in entries:
            totals[chain if preset.group_by_chain else ""] += count
        if stats is not None:
            initial_reads = stats.clone_flow.get("before_export", {}).get("reads", 0)
            file_reads = sum(totals.values())
            stats.exported_groups[group or "all"] = {
                "clones": len(entries), "reads": file_reads,
                "fraction_denominators": {chain or "all": total for chain, total in totals.items()},
            }
            # CommandExportClones compares each file with the original set.
            # Splitting by chain also contributes to this delta.
            if len(entries) < len(retained):
                stats.exported_groups[group or "all"]["difference_from_input_set"] = {
                    "clones": len(retained) - len(entries), "reads": initial_reads - file_reads,
                    "clone_percent": 100 * (len(retained) - len(entries)) / len(retained),
                    "read_percent": 100 * (initial_reads - file_reads) / initial_reads if initial_reads else None,
                }
        if preset.group_by_chain:
            order = {name: i for i, name in enumerate(totals)}
            entries.sort(key=lambda row: order[row[1]])
        with path.open("w" if force_overwrite else "x", newline="", encoding="utf-8") as stream:
            # A double quote is a real Phred+33 character (Q1). The paired
            # RNA release writes flat TSV fields, without CSV quote escaping.
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n",
                                quotechar=None if verify_keys else '"',
                                quoting=csv.QUOTE_NONE if verify_keys else csv.QUOTE_MINIMAL)
            if preset.export_header:
                writer.writerow(header)
            for entry, fields in _export_rows(entries, pool, read_workers):
                number, chain, cdr3, clone, count, variant = entry
                if fields is None:
                    fields = precomputed.pop(number, None)
                if fields is None:
                    fields = _export_clone(panel, chain, cdr3, clone, assemble_contigs=preset.assemble_contigs, contig=variant)
                if verify_keys and fields[_FIELDS.index("nSeqCDR3") - 3] != cdr3:
                    raise ValueError("Contig annotation changed a resolved CDR3")
                total = totals[chain if preset.group_by_chain else ""]
                fraction = _release_read_fraction(count / total) if release_export else count / total
                row = number, float(count) if release_export else count, fraction, *fields
                writer.writerow(_INTEGRAL_HIT_SCORE.sub("", row[index]) if integral_score else row[index]
                                for index, integral_score in export_columns)
                if stats is not None:
                    stats.record("exported", count)
    if assembly_counts is not None:
        assembly_counts.update(stats.report())
    return reports
