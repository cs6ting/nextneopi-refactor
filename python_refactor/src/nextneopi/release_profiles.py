"""One workflow with single-thread or multi-thread top-level scheduling."""
from dataclasses import replace
from hashlib import sha256
import json
import os
import warnings

PROFILES = ("single-thread", "multi-thread")
_OLD_NAMES = {"accuracy": "single-thread", "accelerated": "multi-thread"}
# Digest of the normalized 67-task dependency graph. Excludes case names, files and paths.
GRAPH_SHA256 = "f4e0ef79324b43859c9e8a0f2b3a4490dfe8c8da9bf4a7e52c13686a036920c7"
ROLES = ("normal_DNA", "tumor_DNA", "tumor_RNA")
COMMON = {
    "bwa_batch_bases": 160000000, "bwa_seed_engine": "rust", "dna_shard_workers": 8,
    "fusion_engine": "python", "fusion_intra_op_threads": 96, "fusion_report_layout": "neofuse",
    "hla_hd_engine": "python", "link_single_gzip_reads": True, "mixcr_cuda": False,
    "mixcr_dna_preset": "exome-seq", "mixcr_engine": "python", "mixcr_rna_preset": "rna-seq",
    "mixcr_seeded_dna_validation": True, "nvscore_threads": 16, "padding": 250,
    "prediction_workers": 3, "rna_expression_engine": "python", "star_alignment_engine": "python",
    "trim_dna": True, "trim_rna": True, "variant_shard_workers": 12,
    "fastp_engine": "python", "arriba_parallel_scan": True,
}
# Local executable locations are deliberately not embedded in the release.
LOCAL_OPTIONS = {"gatk3_jar", "iedb"}
STAGED = {"arriba_chimeric_bam", "arriba_genomic_sv", "rna_expression_bam", "fusion_binding_scores",
          "mixcr_dna_preset_spec", "mixcr_rna_preset_spec"}
ENV_DEFAULTS = {"NEXTNEOPI_DNA_TRIM_STREAM": "off", "NEXTNEOPI_UBAM_ENGINE": "native",
                "NEXTNEOPI_REALIGN_MERGE": "native", "NEXTNEOPI_REALIGN_BUFFER": "native",
                "NEXTNEOPI_REALIGN_SCORES": "native"}


def profile_name(value):
    """Keep old command lines readable, but never persist a legacy mode name."""
    if value in _OLD_NAMES:
        name = _OLD_NAMES[value]
        warnings.warn(f"--profile {value} is deprecated. Using --profile {name}.", FutureWarning, stacklevel=2)
        return name
    return value


def profile_settings(profile):
    profile = profile_name(profile)
    if profile not in PROFILES:
        raise ValueError(f"Unknown release profile: {profile}")
    parallel = profile == "multi-thread"
    # Both modes select the same implementation for the same inputs.
    steps = {f"{role}.mixcr": {"mixcr_read_workers": 86 if role == "tumor_RNA" else 90}
             for role in ROLES}
    steps.update({f"{role}.trim": {"threads": 8, "trim_bgzf": "auto", "trim_bgzf_threads": 8}
                  for role in ROLES})
    steps.update(hla_extract={"threads": 4}, hla_rna={"threads": 8, "hla_alignment_workers": 7 if parallel else 6},
                 strelka={"variant_shard_workers": 20 if parallel else 12})
    return {"profile": profile, "workers": 4 if parallel else 1, "scheduler": "critical",
            "graph_sha256": GRAPH_SHA256, "common": dict(COMMON), "tasks": steps}


def configure(rt, batch, args):
    settings = profile_settings(args.profile)
    if (args.until != "report" or batch.assay != "wes" or batch.container != "fastq"
            or batch.capture_kit != "sureSelectV6" or batch.rna_protocol != "standard" or len(batch.cases) != 1
            or sorted(lane.role for lane in batch.cases[0].lanes) != sorted(ROLES)
            or any(lane.layout != "paired" for lane in batch.cases[0].lanes)):
        raise ValueError("Release profiles require one paired normal DNA, tumor DNA and tumor RNA WES case "
                         "(sureSelectV6, standard FASTQ, --until report)")
    if (rt.threads, rt.memory, rt.scatter) != (16, 64, 40):
        raise ValueError("Release resources must match the tested configuration: threads=16, memory=64, scatter=40")
    if args.idle_backfill or args.cpu_budget is not None:
        raise ValueError("Release profiles control CPU reservations and backfill")
    if args.workers not in (None, settings["workers"]) or args.scheduler not in (None, "critical"):
        raise ValueError("Do not override workers or scheduler for a release profile")
    for var, expected in ENV_DEFAULTS.items():
        if os.environ.get(var, expected) != expected:
            raise ValueError(f"Conflicting experiment in {var}")
    if staged := STAGED.intersection(rt.paths):
        raise ValueError(f"Release cannot use staged results or preset substitutions: {sorted(staged)}")
    pair_devices = {"germline_pairhmm_device": "germline", "mutect_pairhmm_device": "mutect2"}
    invalid = set(rt.options).difference(COMMON, LOCAL_OPTIONS, {"mixcr_read_workers", "nvscore_device"}, pair_devices)
    device = rt.options.get("nvscore_device", "cpu")
    if device not in ("cpu", "cuda-fp32"):
        invalid.add("nvscore_device")
    elif device == "cuda-fp32":
        # Only Germline ran with these settings. Keep the default CPU path intact.
        settings["tasks"]["germline"] = {"nvscore_device": device, "nvscore_reuse_model": True}
    for key, step in pair_devices.items():
        backend = rt.options.get(key, "cpu")
        if backend not in ("cpu", "cuda-fp32"):
            invalid.add(key)
        elif backend == "cuda-fp32":
            settings["tasks"].setdefault(step, {})[key] = backend
    for key, expected in COMMON.items():
        value = rt.options.get(key, expected)
        if value != expected or type(value) is not type(expected):
            invalid.add(key)
    # Legacy all-case configurations used 16 readers for every role.
    if rt.options.get("mixcr_read_workers", 16) != 16:
        invalid.add("mixcr_read_workers")
    if invalid:
        raise ValueError(f"Conflicting release options: {sorted(invalid)}")
    options = {key: rt.options[key] for key in LOCAL_OPTIONS if key in rt.options}
    options.update(COMMON)
    return replace(rt, options=options), settings


def for_task(rt, overrides):
    values = dict(overrides)
    threads = values.pop("threads", rt.threads)
    return replace(rt, threads=threads, options={**rt.options, **values})


def verify_graph(tasks, settings):
    from .native_runtime import Runtime

    graph = {name.split("/")[-1]: [p.split("/")[-1] for p in task.parents]
             for name, task in tasks.items()}
    digest = sha256(json.dumps(graph, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if len(tasks) != 67 or digest != GRAPH_SHA256:
        raise ValueError(f"Release graph differs from the 67-task plan ({len(tasks)} tasks, {digest})")
    for name, task in tasks.items():
        step = name.split("/")[-1]
        if step not in settings["tasks"]:
            continue
        bound = task.run.args[0]
        if not isinstance(bound, Runtime) or bound != for_task(bound, settings["tasks"][step]):
            raise ValueError(f"Missing release settings for {step}")
