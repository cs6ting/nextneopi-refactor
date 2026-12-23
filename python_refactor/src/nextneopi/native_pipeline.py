"""Run a paired-tumor workflow from reads through candidate reports in Python."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from hashlib import sha256
import json
from multiprocessing import get_context
import os
from os import environ
from pathlib import Path
from shutil import copyfile, rmtree
from tempfile import TemporaryDirectory
from time import perf_counter

from . import dna_workflow as dna, native_evidence as evidence, native_variants as variants
from . import native_optional as optional
from .alignment_coverage import coverage_products, write_coverage
from .alignment_flagstat import write_flagstat
from .alignment_summary import write_alignment_summary
from .ascat_signals import CHROMOSOMES as ASCAT_CHROMOSOMES
from .bqsr_estimate import stage_known_sites
from .dna_steps import write_bed_intervals
from .fastq_quality import fastqc_stem, write_fastqc
from .fastp_outputs import fastp_output_settings
from .fusion_breakpoints import ARRIBA_FALLBACK_MATE_DISTANCE, ARRIBA_INTERESTING_CONTIGS, write_fusion_breakpoints
from .fusion_reports import write_fusion_reports
from .gene_expression import write_gene_expression
from .genome_intervals import prepare_intervals, split_intervals
from .hybrid_capture import write_hybrid_metrics
from .native_runtime import Runtime, load_runtime
from .optitype_reference import optitype_inputs, packed_panel_files
from .paired_read_trimming import fastp_trim_settings, write_trimmed_pairs, write_trimmed_single
from .prediction_workflow import SPLICE_SUMMARY, SUMMARY
from .quality_summary import write_quality_summary
from . import release_profiles
from .scientific_steps import summarize
from .source_provenance import require_source, source_digest, source_manifest
from .task_graph import (ArtifactTask, CriticalSchedule, HostSample, IdleBackfill, TaskDemand,
                         execute_artifacts, file_stamp, write_status)
from .upstream_inputs import CaseInputs, InputBatch, merge_reads, parse_batch


RUN_STATUS = "native-execution.json"
PAIRED_WES_DEFAULTS = {
    "nvscore_engine": "python",
}


def listed_files(receipt: Path, key: str) -> tuple[Path, ...]:
    return tuple(Path(path) for path in json.loads(receipt.read_text())[key])


def _star_sidecars(rt: Runtime, reads: tuple[Path, ...], work: Path, mode: str,
                   staged: Path | None) -> tuple[Path, ...]:
    """Match the mode-specific products of star_execution and the external STAR preset."""
    if staged is not None:
        return ()
    engine = rt.options.get("star_alignment_engine", "python")
    if engine == "star":
        suffixes = ("SJ.out.tab", "Log.progress.out", "Log.final.out", "Log.out")
    elif engine == "python":
        suffixes = ("SJ.out.tab",)
        if len(reads) == 2 and (mode == "expression" or int(rt.options.get("star_chim_max_segments", 2)) == 2):
            suffixes += ("Log.progress.out", "Log.final.out")
    else:
        return ()  # The execution function reports unsupported engines.
    return tuple(work / f"{mode}.{suffix}" for suffix in suffixes)


def interval_products(rt: Runtime, wes: bool, output: Path) -> tuple[Path, ...]:
    if not wes:
        return (output / "wgs_ScatterIntervalsByNs.interval_list",)
    stem = rt.path("targets").stem
    products = (output / f"{stem}_merged_padded.interval_list", output / f"{stem}.interval_list")
    return (*products, output / (rt.path("baits").stem + ".interval_list")) if "baits" in rt.paths else products


def prepare_reference(rt: Runtime, wes: bool, output: Path) -> None:
    from pysam import tabix_compress, tabix_index

    from .bwa_seeds import packed_index_prefix

    original = rt.path("fasta")
    fasta = output / original.name
    refs = [(fasta, original), (Path(str(fasta) + ".fai"), Path(str(original) + ".fai")),
            (fasta.with_suffix(".dict"), original.with_suffix(".dict"))]
    index = rt.path("bwa_index")
    selected = packed_index_prefix(index)
    prefix = ".64" if selected != index else ""
    for part in (".amb", ".ann", ".bwt", ".pac", ".sa"):
        suffix = prefix + part
        refs.append((Path(str(fasta) + suffix), Path(str(index) + suffix)))
    alt_target, alt_source = Path(f"{fasta}{prefix}.alt"), Path(f"{selected}.alt")
    if alt_source.is_file():
        refs.append((alt_target, alt_source))
    elif alt_target.is_symlink():
        alt_target.unlink()
    for target, source in refs:
        if not source.is_file():
            raise ValueError(f"Missing reference file {source}")
        target.unlink(missing_ok=True)
        target.symlink_to(source)
    dictionary = original.with_suffix(".dict")
    padded, *unprocessed = interval_products(rt, wes, output)
    bed = output / "regions.bed"
    if wes:
        for path, key in zip(unprocessed, ("targets", "baits")):
            write_bed_intervals(rt.path(key), dictionary, path)
    prepare_intervals(original, padded, unprocessed[0] if wes else None, int(rt.options.get("padding", 100)) if wes else 0)
    with padded.open() as stream, bed.open("w") as target:
        for line in stream:
            if not line.startswith("@"):
                chrom, start, end, *_ = line.split("\t")
                target.write(f"{chrom}\t{int(start) - 1}\t{end}\n")
    compressed = output / "regions.bed.gz"
    tabix_compress(str(bed), str(compressed), force=True)
    tabix_index(str(compressed), preset="bed", force=True)
    split = output / "split"
    if split.is_dir():
        rmtree(split)
    split_intervals(original, padded, rt.scatter, split)
    known_sites = stage_known_sites(tuple(rt.path(name) for name in ("dbsnp", "known_indels", "mills")),
                                    output / "bqsr-known-sites")
    reference_files = [target for target, _ in refs]
    reference_files.extend(path for site in known_sites for path in variants.indexed(site))
    write_status(output / "reference.json", {"regions": str(padded), "shards": [str(path) for path in variants.intervals(output)],
                                           "files": [str(path) for path in reference_files],
                                           "bqsr_known_sites": [str(path) for path in known_sites]})


def normalize_reads(rt: Runtime, lanes: tuple, container: str, declared: tuple[Path, ...], work: Path) -> None:
    work.mkdir(parents=True, exist_ok=True)
    if container == "bam":
        with TemporaryDirectory(prefix="bam-fastq-", dir=work) as temporary:
            unpacked = []
            for index, lane in enumerate(lanes):
                extracted = tuple(Path(temporary) / f"lane{index}_R{i + 1}.fastq.gz" for i in range(len(declared)))
                evidence.fastq_from_bam(rt, lane.first, extracted, Path(temporary) / f"lane{index}")
                unpacked.append(extracted)
            for sources, path in zip(zip(*unpacked, strict=True), declared, strict=True):
                merge_reads(list(sources), path)
        return
    for index, path in enumerate(declared):
        sources = [lane.first if not index else lane.second for lane in lanes]
        if rt.options.get("link_single_gzip_reads", False) and len(sources) == 1 and sources[0].suffix == ".gz":
            path.parent.mkdir(parents=True, exist_ok=True)
            path.symlink_to(sources[0])
        else:
            merge_reads(sources, path)


def fastqc(rt: Runtime, paths: tuple[Path, ...], output: Path, work: Path, *, engine: str | None = None) -> None:
    if engine is None:
        engine = rt.options.get("fastqc_engine", "python")
    if engine == "python":
        jobs = []
        for reads in paths:
            stem = fastqc_stem(reads) + "_fastqc"
            jobs.append((reads, output / "zips" / f"{stem}.zip", output / f"{stem}.html"))
        write = partial(write_fastqc, contaminant_file=rt.paths.get("fastqc_contaminants"))
        processes = min(rt.threads, len(jobs))
        if processes > 1:
            with ProcessPoolExecutor(max_workers=processes, mp_context=get_context("spawn")) as pool:
                futures = [pool.submit(write, *job) for job in jobs]
                for future in futures:
                    future.result()
        else:
            for job in jobs:
                write(*job)
        return
    if engine != "fastqc":
        raise ValueError(f"Unknown FASTQ QC engine: {engine}")
    rt.run("fastqc", "fastqc", "--quiet", "--threads", rt.threads, "--outdir", work, *paths, cwd=work)
    for path in paths:
        stem = fastqc_stem(path)
        for extension in ("zip", "html"):
            filename = f"{stem}_fastqc.{extension}"
            copyfile(work / filename, (output / "zips" if extension == "zip" else output) / filename)


def _use_bgzf_trim(reads: tuple[Path, ...]) -> bool:
    """Match the native reader's BGZF header, independent of suffix and scheduler."""
    from gzip import open as gzip_open
    from .paired_read_trimming import TWO_COLOR_READS

    for path in reads:
        with path.open("rb") as stream:
            header = stream.read(18)
        if (len(header) != 18 or header[:4] != b"\x1f\x8b\x08\x04"
                or header[10:16] != b"\x06\x00BC\x02\x00"):
            return False
    # Two-colour data need the general trim path's automatic poly-G handling.
    with gzip_open(reads[0], "rb") as stream:
        return not stream.read(5)[1:].startswith(tuple(prefix.encode() for prefix in TWO_COLOR_READS))


def trim(rt: Runtime, reads: tuple[Path, ...], trimmed: tuple[Path, ...], report: Path, work: Path,
         *, output_plan=None, dna_stream=False) -> None:
    flags = rt.options.get("fastp_flags", [])
    engine = rt.options.get("fastp_engine", "python")
    if engine == "python":
        routing, trim_flags = output_plan if output_plan is not None else fastp_output_settings(
            flags, paired=len(reads) == 2, work=work, downstream=trimmed)
        if set(routing.fixed) & {path.resolve() for path in (*reads, report)}:
            raise ValueError("fastp output paths must not refer to input reads or its report")
        settings = fastp_trim_settings(trim_flags, paired=len(reads) == 2)
        if settings is None:
            raise ValueError(f"Unsupported native fastp flags for {reads[0].name}: {flags!r}")
        if len(reads) == len(trimmed) == 2:
            bgzf = rt.options.get("trim_bgzf", False)
            if bgzf == "auto":
                bgzf = not (flags or trim_flags or routing.active) and _use_bgzf_trim(reads)
            if bgzf:
                if flags or trim_flags or routing.active:
                    raise ValueError("BGZF trimming requires default paired settings")
                from .trim_bgzf import write_bgzf

                write_bgzf(*reads, trimmed, report=report, threads=rt.options.get("trim_bgzf_threads", 8))
                return
            mode = environ.get("NEXTNEOPI_DNA_TRIM_STREAM", "off").strip().lower()
            if (dna_stream and mode in ("auto", "cpu", "gpu") and not flags and not trim_flags and not routing.active
                    and rt.threads > 1 and all(p.suffix == ".gz" for p in trimmed)):
                from .trim_stream import write_stream

                _, status = write_stream(*reads, trimmed, report=report, threads=rt.threads, mode=mode)
                print("DNA stream trim", status, flush=True)
                return
            write_trimmed_pairs(*reads, trimmed, report=report, threads=rt.threads, settings=settings, command_flags=flags,
                                routing=routing, keep_paired=True)
        elif len(reads) == len(trimmed) == 1:
            write_trimmed_single(reads[0], trimmed[0], report=report, settings=settings, command_flags=flags,
                                 routing=routing)
        else:
            raise ValueError("FASTQ trimming needs one or two matching input and output paths")
        return
    if engine != "fastp":
        raise ValueError(f"Unknown FASTQ trimming engine: {engine}")
    threads = rt.options.get("fastp_threads", rt.threads)
    if type(threads) is not int or threads < 1:
        raise ValueError("options.fastp_threads must be a positive integer")
    if not isinstance(flags, list) or any(not isinstance(flag, str) for flag in flags):
        raise ValueError("options.fastp_flags must be an argument list")
    if any(flag.startswith("-w") or flag.partition("=")[0] in ("--thread", "--threads") for flag in flags):
        raise ValueError("Set options.fastp_threads instead of passing a thread option in options.fastp_flags")
    options = [item for index, (input_file, output) in enumerate(zip(reads, trimmed, strict=True), 1)
               for item in (f"--in{index}", input_file, f"--out{index}", output)]
    rt.run("fastp", "fastp", "--thread", threads, *options, "--json", report, *flags, cwd=work)


def alignment_qc(rt: Runtime, stem: str, marked: Path, final: Path, regions: Path, wes: bool, output: Path) -> None:
    cmd = partial(rt.run, "dna", "gatk", "--java-options", f"-Xmx{min(8, rt.memory)}G")
    _, *original = interval_products(rt, wes, regions)
    alignment_metrics = output / f"{stem}.AS.metrics.txt"
    summary_engine = rt.options.get("alignment_summary_engine", "python")
    if summary_engine == "python":
        write_alignment_summary(marked, rt.path("fasta"), alignment_metrics, threads=rt.threads)
    elif summary_engine == "picard":
        cmd("CollectAlignmentSummaryMetrics", "-I", marked, "-R", rt.path("fasta"), "-O", alignment_metrics, cwd=output)
    else:
        raise ValueError(f"Unknown alignment summary engine: {summary_engine}")
    write_flagstat(marked, output / f"{stem}.flagstat.txt", rt.threads)
    if len(original) == 2:
        target, bait = original
        per_target, metrics = (output / f"{stem}.{suffix}" for suffix in ("perTarget.coverage.txt", "HS.metrics.txt"))
        capture_engine = rt.options.get("hybrid_capture_engine", "python")
        if capture_engine == "python":
            write_hybrid_metrics(marked, rt.path("fasta"), bait, target, metrics, per_target, threads=rt.threads)
        elif capture_engine == "picard":
            cmd("CollectHsMetrics", "-I", marked, "-R", rt.path("fasta"), "--BAIT_INTERVALS", bait,
                "--TARGET_INTERVALS", target, "--PER_TARGET_COVERAGE", per_target, "-O", metrics, cwd=output)
        else:
            raise ValueError(f"Unknown hybrid-capture metrics engine: {capture_engine}")
    write_coverage(final, output / stem, rt.path("targets") if wes else None, rt.threads)


def sample_dna(rt: Runtime, stem: str, reads: tuple[Path, ...], regions: Path, work: Path, output: Path,
               receipt: Path) -> None:
    first, *second = reads
    files = dna.Reference(regions / rt.path("fasta").name, tuple(variants.intervals(regions)),
                          listed_files(regions / "reference.json", "bqsr_known_sites"))
    tasks = {}
    bwa_tmp = rt.paths.get("bwa_temp_dir")
    ubam_tmp = rt.paths.get("ubam_temp_dir")
    markdup_tmp = rt.paths.get("markdup_temp_dir")
    bqsr_tmp = rt.paths.get("bqsr_temp_dir")
    merge_engine = rt.options.get("merge_engine", dna.DEFAULT_MERGE_ENGINE)
    tools = dna.Tools(rt.threads, rt.memory, False, use_upstream_limits=True,
                      merge_engine=merge_engine,
                      merge_workers=rt.options.get(
                          "merge_workers", min(12, rt.threads) if merge_engine == dna.DEFAULT_MERGE_ENGINE else 1),
                      alignment_engine=rt.options.get("alignment_engine", dna.DEFAULT_ALIGNMENT_ENGINE),
                      bwa_batch_bases=rt.options.get("bwa_batch_bases"),
                      bwa_batch_cpu_sets=rt.options.get("bwa_batch_cpu_sets", ()),
                      bwa_seed_engine=rt.options.get("bwa_seed_engine", "auto"),
                      bwa_temp_dir=str(bwa_tmp) if bwa_tmp is not None else None,
                      ubam_temp_dir=str(ubam_tmp) if ubam_tmp is not None else None,
                      markdup_temp_dir=str(markdup_tmp) if markdup_tmp is not None else None,
                      coordinate_order_engine=rt.options.get("coordinate_order_engine", dna.DEFAULT_COORDINATE_ORDER_ENGINE),
                      bqsr_temp_dir=str(bqsr_tmp) if bqsr_tmp is not None else None,
                      bqsr_gather_engine=rt.options.get("bqsr_gather_engine", "python"))
    dna.build_sample_tasks(stem, first, second[0] if second else None, files, work, output,
                           tools, tasks, runner=rt.dna_command)
    result = execute_artifacts(tasks, work / "execution.json", workers=rt.options.get("dna_shard_workers", 1),
                               refresh_inputs=True, identity={
        "inputs": {str(p): file_stamp(p) for p in (*reads, *files.files())},
        "recipe": dna.source_hashes(("native_pipeline.py", "native_runtime.py", "dna_workflow.py", "dna_steps.py",
                                     "unaligned_bam.py", "alignment_tags.py", "duplicate_marking.py", "sambamba_order.py", *dna.MARK_SOURCES, "alignment_order.py", "alignment_merge.py",
                                     "bqsr.py", "bqsr_estimate.py", "coordinate_order.py",
                                     "bqsr_gather.py", "task_graph.py", *dna.BWA_SOURCES)),
        "threads": rt.threads, "memory": rt.memory, "prefix": rt.prefixes.get("dna", []),
        "merge_engine": tools.merge_engine, "alignment_engine": tools.alignment_engine,
        "merge_workers": tools.merge_workers,
        "bwa_batch_bases": tools.bwa_batch_bases, "bwa_temp_dir": tools.bwa_temp_dir,
        "bwa_batch_cpu_sets": tools.bwa_batch_cpu_sets,
        "bwa_seed_engine": tools.bwa_seed_engine,
        "ubam_temp_dir": tools.ubam_temp_dir,
        "markdup_temp_dir": tools.markdup_temp_dir,
        "coordinate_order_engine": tools.coordinate_order_engine,
        "bqsr_temp_dir": tools.bqsr_temp_dir,
        "bqsr_gather_engine": tools.bqsr_gather_engine,
    })
    write_status(receipt, {"state": result["state"], "tasks": {name: status["state"] for name, status in result["tasks"].items()}})


def tables_for(rt: Runtime, case: str, purity: Path, ccf: Path, vcf: Path, tumor: Path, normal: Path,
               canonical: Path, output: Path, report: Path) -> None:
    base = ["--normal_bam", normal, "--tumor_bam", tumor, "--vcf", vcf, "--min_coverage", 5,
            "--min_BQ", 20, "--cpus", rt.threads]
    if json.loads(purity.read_text())["source"] != "upstream fallback":
        base.extend(["--ccf", ccf, "--ccf_clonal_thresh", rt.options.get("ccf_threshold", 0.95),
                     "--p_clonal_thresh", rt.options.get("clonal_probability", 0.9)])
    burden, coding = (output / "07_MutationalBurden" / f"{case}_mutational_burden{suffix}.txt" for suffix in ("", "_coding"))
    csin = output / "14_CSiN" / f"{case}_CSiN.tsv"
    # The library that reads BAM and computes pileup columns can be pinned here
    # independently from the sort/merge runtime used by the DNA pipeline.
    burden_runtime = "tmb" if "tmb" in rt.prefixes else "dna"
    rt.python(burden_runtime, "mutational_burden", *base, "--output_file", burden, cwd=burden.parent)
    rt.python(burden_runtime, "mutational_burden", *base, "--bed", rt.path("exons"), "--variant_type", "coding",
              "--output_file", coding, cwd=coding.parent)
    candidates = []
    for mhc, flag in (("I", "--MHCI_tsv"), ("II", "--MHCII_tsv")):
        path = canonical / f"MHC_Class_{mhc}" / f"{case}_MHC_Class_{mhc}_all_epitopes.tsv"
        if path.is_file():
            candidates.extend([flag, path])
    rt.python("dna", "scientific_steps", "csin", *candidates, "--rank", 0.375, 0.5, 0.625, 0.75, 1.25, 1.75, 2,
              "--ic50", 500, "--gene_exp", 1,
              "--output", csin, cwd=csin.parent)
    summarize(case, burden, coding, csin, report)


def case_tasks(rt: Runtime, batch: InputBatch, sample: CaseInputs, output: Path, regions: Path,
               tasks: dict[str, ArtifactTask], *, dna_only: bool, variants_only: bool = False,
               validate_resources: bool = False, release_settings=None) -> None:
    case = sample.name
    work = output / "work" / case
    release = output / "results"
    analysis, neo = (release / branch / case for branch in ("analyses", "neoantigens"))
    reads, ends, marked, final = {}, {}, {}, {}
    fastqc_output = analysis / "QC/fastqc"
    wes = batch.assay == "wes"
    dna_lanes = tuple(lane for lane in sample.lanes if lane.role in dna.DNA_ROLES)
    paired_wes = wes and all(lane.layout == "paired" for lane in dna_lanes)
    defaults = {"alignment_engine": dna.DEFAULT_ALIGNMENT_ENGINE, "haplotype_engine": "python",
                "strelka_engine": "python", "vep_engine": "python", "vep_tab_engine": "python"}
    if paired_wes:
        defaults.update(PAIRED_WES_DEFAULTS)
    rt = replace(rt, options={**defaults, **rt.options})
    fastqc_engine = rt.options.get("fastqc_engine", "python")
    source_names = Counter(fastqc_stem(path) for lane in sample.lanes
                           for path in (lane.first, lane.second) if path is not None)

    def add(name, parents, outputs, function, *arguments, discover=None, resolved_inputs=(), **kwargs):
        if release_settings and name in release_settings["tasks"]:
            if not arguments or arguments[0] is not rt:
                raise ValueError(f"Missing runtime for {name}")
            local_rt = release_profiles.for_task(rt, release_settings["tasks"][name])
            arguments = (local_rt, *arguments[1:])
        deps = tuple(parent if parent == "reference" else f"{case}/{parent}" for parent in parents)
        tasks[f"{case}/{name}"] = ArtifactTask(deps, tuple(outputs), partial(function, *arguments, **kwargs),
                                               discover, resolved_inputs=tuple(resolved_inputs))

    for role in dna.DNA_ROLES + ("tumor_RNA",):
        lanes = tuple(lane for lane in sample.lanes if lane.role == role)
        if not lanes or (dna_only and role == "tumor_RNA"):
            continue
        stem = f"{case}_{role}"
        paired = lanes[0].layout == "paired"
        raw = tuple(work / "reads" / f"{stem}_R{i + 1}.fastq.gz" for i in range(2 if paired else 1))
        reads[role] = raw
        add(f"{role}.reads", (), raw, normalize_reads, rt, lanes, batch.container, raw, work / f"{role}-reads")
        qc_reads = raw
        qc_parents = (f"{role}.reads",)
        if fastqc_engine != "python" and batch.container == "fastq" and len(lanes) == 1 and all(
            source_names[fastqc_stem(p)] == 1 for p in (lanes[0].first, lanes[0].second) if p is not None
        ):
            qc_reads = tuple(p for p in (lanes[0].first, lanes[0].second) if p is not None)
            qc_parents = ()
        qc_files = tuple((fastqc_output / "zips" if ext == "zip" else fastqc_output) /
                         (fastqc_stem(p) + f"_fastqc.{ext}") for p in qc_reads for ext in ("zip", "html"))
        add(f"{role}.fastqc", qc_parents, qc_files, fastqc, rt, qc_reads, fastqc_output, work / f"{role}-fastqc",
            engine=fastqc_engine)
        read_task = f"{role}.reads"
        if rt.options.get("trim_rna" if role == "tumor_RNA" else "trim_dna", False):
            trimmed = tuple(work / "trimmed" / f"{stem}_trimmed_R{i + 1}.fastq.gz" for i in range(len(raw)))
            receipt = analysis / "QC/fastp" / f"{stem}_fastp.json"
            trim_work = work / f"{role}-fastp"
            plan, auxiliary, discover = None, (), None
            if rt.options.get("fastp_engine", "python") == "python":
                plan = fastp_output_settings(rt.options.get("fastp_flags", []), paired=paired, work=trim_work,
                                             downstream=trimmed)
                routing = plan[0]
                auxiliary = routing.fixed
                if auxiliary:
                    inputs = {path.resolve() for record in batch.cases for lane in record.lanes
                              for path in (lane.first, lane.second, lane.hla) if path is not None}
                    inputs.update(path.resolve() for path in rt.paths.values())
                    if set(auxiliary) & inputs:
                        raise ValueError(f"{stem}: a fastp output coincides with an input or reference file")
                if routing.splitting:
                    discover = partial(listed_files, receipt, "nextneopi_split_files")
            add(f"{role}.trim", (read_task,), (*trimmed, receipt, *auxiliary), trim, rt, raw, trimmed, receipt, trim_work,
                output_plan=plan, dna_stream=role in dna.DNA_ROLES, discover=discover)
            read_task = f"{role}.trim"
            reads[role] = trimmed
            trimmed_qc = tuple((fastqc_output / "zips" if ext == "zip" else fastqc_output) /
                               (fastqc_stem(p) + f"_fastqc.{ext}") for p in trimmed for ext in ("zip", "html"))
            add(f"{role}.trimmed.fastqc", (read_task,), trimmed_qc, fastqc, rt, trimmed, fastqc_output,
                work / f"{role}-fastqc-trimmed", engine=fastqc_engine)
        if role == "tumor_RNA":
            continue
        marked[role] = analysis / "02_alignments" / f"{stem}_aligned_sort_mkdp.bam"
        final[role] = analysis / "03_baserecalibration" / f"{stem}_recalibrated.bam"
        receipt = analysis / f"{stem}{dna.SAMPLE_STATUS_SUFFIX}"
        payload = (receipt, marked[role], marked[role].with_suffix(".bai"), final[role], Path(str(final[role]) + ".bai"),
                   analysis / "01_preprocessing" / f"{stem}_unaligned.bam",
                   analysis / "02_alignments" / f"{stem}_aligned.bam",
                   analysis / "02_alignments" / f"{stem}_aligned_uBAM_merged.bam",
                   analysis / "03_baserecalibration" / f"{stem}_bqsr.table")
        ends[role] = f"{role}.dna"
        add(ends[role], ("reference", read_task), payload, sample_dna, rt, stem, reads[role], regions, work / stem,
            analysis, receipt)
        if not dna_only:
            qc = analysis / "QC/alignments"
            targeted = batch.assay == "wes"
            qc_products = (qc / f"{stem}.AS.metrics.txt", qc / f"{stem}.flagstat.txt",
                           *coverage_products(qc / stem, targeted))
            add(f"{role}.alignment_qc", (ends[role],), qc_products, alignment_qc,
                rt, stem, marked[role], final[role], regions, targeted, qc)
    if dna_only:
        return

    tumor, normal = (final[role] for role in dna.DNA_ROLES)
    dna_parents = tuple(ends.values())
    rna = "tumor_RNA" in reads
    tag3 = batch.rna_protocol == "tag3"
    realigned = dict(final)
    have_gatk3 = "gatk3" in rt.paths or "gatk3_jar" in rt.options
    realigned_parents = tuple(f"{role}.realign" for role in dna.DNA_ROLES)
    for role, step in zip(dna.DNA_ROLES, realigned_parents, strict=True):
        bam = analysis / "03_baserecalibration" / f"{case}_{role}_recalibrated_realign.bam"
        realigned[role] = bam
        add(step, (ends[role],), (bam, Path(str(bam) + ".bai")), variants.realign, rt, final[role], regions,
            bam, work / f"{role}-realign")
    realigned_tumor, realigned_normal = (realigned[role] for role in dna.DNA_ROLES)
    vcf = analysis / "04_variations"
    mutect = vcf / "mutect2" / f"{case}_mutect2_final.vcf.gz"
    strelka = vcf / "strelka" / f"{case}_strelka_somatic_final.vcf.gz"
    varscan = vcf / "varscan" / f"{case}_varscan.Somatic.hc.filtered.vcf.gz"
    consensus = vcf / "high_confidence" / f"{case}_Somatic.hc.vcf.gz"
    manta_paired_samples = tuple(len(reads[role]) == 2 for role in ("normal_DNA", "tumor_DNA"))
    indel_engine = rt.options.get("manta_small_indels_engine", "manta")
    if indel_engine not in {"python", "manta"}:
        raise ValueError(f"Unknown Manta small-indel engine: {indel_engine}")
    candidate_engine = rt.options.get("manta_candidate_engine", "manta")
    if candidate_engine not in {"python", "manta"}:
        raise ValueError(f"Unknown Manta candidate engine: {candidate_engine}")
    partial_manta = "python" in (indel_engine, candidate_engine)
    manta_engine = rt.options.get("manta_engine", "manta" if partial_manta else "python")
    if manta_engine not in {"python", "manta"}:
        raise ValueError(f"Unknown Manta engine: {manta_engine}")
    if rt.options.get("manta_engine") == "manta" and not all(manta_paired_samples):
        raise ValueError("Manta 1.6.0 requires paired fragment statistics. Use the native split-read mode for single-end DNA.")
    if manta_engine == "python":
        manta = work / "manta-python"
        files = manta / "results/variants"
        products = tuple(path for name in ("candidateSV", "candidateSmallIndels", "diploidSV", "somaticSV")
                         for path in variants.indexed(files / f"{name}.vcf.gz"))
        add("manta", dna_parents, products, variants.manta_native, rt, tumor, normal, regions, manta,
            wes=wes, paired_samples=manta_paired_samples)
    elif all(manta_paired_samples) and (rna or not partial_manta):
        manta = work / "manta"
        files = manta / "results/variants"
        add("manta", dna_parents, (*variants.indexed(files / "candidateSmallIndels.vcf.gz"),
                                  *variants.indexed(files / "somaticSV.vcf.gz")), variants.manta, rt, tumor, normal,
            regions, wes, manta)
    else:
        manta = None
    indel_work = manta
    indel_parent = ("manta",) if manta else ()
    if manta_engine != "python" and candidate_engine == "python":
        indel_work = work / "manta-candidates"
        files = indel_work / "results/variants"
        products = (*variants.indexed(files / "candidateSV.vcf.gz"),
                    *variants.indexed(files / "candidateSmallIndels.vcf.gz"))
        add("manta_candidates", dna_parents, products, variants.manta_candidates, rt, tumor, normal, regions, indel_work,
            wes=wes, paired_samples=manta_paired_samples)
        indel_parent = ("manta_candidates",)
    elif manta_engine != "python" and indel_engine == "python":
        indel_work = work / "manta-small-indels"
        indel_vcf = indel_work / "results/variants/candidateSmallIndels.vcf.gz"
        add("manta_small_indels", dna_parents, variants.indexed(indel_vcf), variants.manta_small_indels,
            rt, tumor, normal, regions, indel_vcf, wes=wes, paired_samples=manta_paired_samples)
        indel_parent = ("manta_small_indels",)
    add("mutect2", dna_parents, variants.indexed(mutect), variants.mutect, rt, case, tumor, normal, regions,
        mutect, work / "mutect2", wgs=not wes)
    add("varscan", realigned_parents, variants.indexed(varscan), variants.varscan, rt, case,
        realigned_tumor, realigned_normal, regions, varscan, work / "varscan")
    add("strelka", (*dna_parents, *indel_parent), variants.indexed(strelka), variants.strelka, rt, case, tumor, normal,
        regions, wes, indel_work, strelka, work / "strelka")
    m1 = None
    if "mutect1" in rt.paths or rt.options.get("mutect1") or "mutect1_engine" in rt.options:
        m1 = vcf / "mutect1" / f"{case}_mutect1_final.vcf.gz"
        add("mutect1", realigned_parents, variants.indexed(m1), variants.mutect1, rt, case, realigned_tumor,
            realigned_normal, regions, m1, work / "mutect1")
    add("consensus", ("mutect2", "varscan", "strelka", *(("mutect1",) if m1 else ())),
        variants.indexed(consensus), variants.consensus, rt, case, mutect, varscan, strelka, m1, consensus, work / "consensus")

    annotation = analysis / "05_vep/vcf/high_confidence"
    all_vep, picked = (annotation / f"{case}_hc_vep{suffix}.vcf.gz" for suffix in ("", "_pick"))
    protein_fasta = None
    if rt.options.get("vep_engine") == "python" and ("vep_pick_cache" in rt.paths or variants.vep_release(rt) is not None):
        proteins = analysis / "06_proteinseq"
        protein_fasta = proteins / f"{case}_hc_reference.fa", proteins / f"{case}_hc_mutated.fa"
    add("vep", ("consensus",), (*variants.indexed(all_vep), *(protein_fasta or ())), variants.annotate,
        rt, case, consensus, all_vep, work / "vep-all", pick=False, protein_fasta=protein_fasta)
    add("vep_pick", ("consensus",), variants.indexed(picked), variants.annotate, rt, case, consensus, picked, work / "vep-pick", pick=True)
    if rt.options.get("vep_tab_engine") == "python":
        hc_source = ("vep", "hc", all_vep) if rt.options.get("vep_engine") == "python" else ("consensus", "hc", consensus)
        table_sources = (("mutect2", "mutect2", mutect), ("varscan", "varscan", varscan),
                         ("strelka", "strelka", strelka), hc_source)
        for parent, label, calls in table_sources:
            subdirectory = "high_confidence" if label == "hc" else label
            table = analysis / "05_vep" / "tables" / subdirectory / f"{case}_{label}_vep.txt"
            add(f"vep_tab_{label}", (parent,), (table,), variants.annotate_tab,
                rt, calls, table, work / f"vep-tab-{label}", annotated=parent == "vep")
    inherited = vcf / "haplotypecaller" / f"{case}_germline_filtered.vcf.gz"
    add("germline", (ends["normal_DNA"],), variants.indexed(inherited), variants.germline, rt, normal, regions,
        inherited, work / "germline")
    phased = None
    if have_gatk3 or rt.options.get("read_phasing_engine", "python") == "python":
        phased = vcf / "high_confidence_readbacked_phased" / f"{case}_vep_phased.vcf.gz"
        add("phasing", ("germline", "consensus", realigned_parents[0]), variants.indexed(phased),
            variants.phase, rt, case, consensus, inherited, realigned_tumor, regions, phased, work / "phasing")

    if validate_resources:
        required = []
        if rt.options.get("strelka_engine") == "python":
            required.extend(("strelka_snv_evs", "strelka_indel_evs"))
        if rt.options.get("nvscore_engine") == "python":
            required.append("nvscore_weights")
        if rt.options.get("vep_tab_engine") == "python":
            required.extend(name for name in ("vep_tab_metadata", "vep_tab_regulatory")
                            if name in rt.paths)
        if rt.options.get("vep_engine") == "python" or rt.options.get("vep_tab_engine") == "python":
            required.append("vep_fasta")
            if "vep_gtf" in rt.paths:
                required.append("vep_gtf")
            elif "vep_pick_cache" in rt.paths or variants.vep_release(rt) is None:
                required.append("gtf")
            if "vep_pick_cache" in rt.paths:
                required.append("vep_pick_cache")
        missing = [f"paths.{name}" for name in required if name not in rt.paths or not rt.paths[name].is_file()]
        if missing:
            raise ValueError(f"{case}: provide readable reference or model files for {', '.join(missing)}")
    if variants_only:
        return
    sequenza_engine = rt.options.get("sequenza_fit_engine", "python")
    if validate_resources and sequenza_engine == "sequenza" and "sequenza_script" not in rt.paths:
        raise ValueError(f"{case}: supply paths.sequenza_script for the original Sequenza fit")

    typed = analysis / "10_HLA_typing/Optitype"
    dna_call, rna_call = (typed / f"{case}_optitype{suffix}_result.tsv" for suffix in ("", "_RNA"))
    optitype_coverage = "optitype_features" in rt.paths
    custom_only = sample.hla is not None and rt.options.get("hla_source") == "provided"
    hla_parents = []
    rna_input = "tumor_RNA.trim" if rt.options.get("trim_rna") else "tumor_RNA.reads"
    dna_hd, rna_hd = None, None
    if not custom_only:
        evidence.validate_optitype_engines(rt.options)
        if validate_resources:
            optitype_inputs(rt.paths, rna=False)
            if rna and not tag3:
                optitype_inputs(rt.paths, rna=True)
        mhc = tuple(work / "mhc" / f"{case}_mhc_R{i + 1}.fastq.gz" for i in range(len(reads["tumor_DNA"])))
        add("hla_extract", (ends["tumor_DNA"],), mhc, evidence.mhc_reads, rt, marked["tumor_DNA"], mhc, work / "mhc")
        hla_parents.append("hla_dna")
        add("hla_dna", ("hla_extract",), (dna_call,), evidence.optitype, rt, mhc, dna_call, rna=False,
            discover=partial(evidence.optitype_coverage_files, dna_call) if optitype_coverage else None)
        if rna and not tag3:
            hla_parents.append("hla_rna")
            add("hla_rna", (rna_input,), (rna_call,), evidence.optitype, rt, reads["tumor_RNA"], rna_call,
                rna=True,
                discover=partial(evidence.optitype_coverage_files, rna_call) if optitype_coverage else None)
        hla_hd_engine = evidence.hla_hd_engine(rt)
        if hla_hd_engine not in {"hla_hd", "python"}:
            raise ValueError(f"Unknown HLA-HD engine: {hla_hd_engine}")
        if hla_hd_engine == "python" and not {"hla_hd_dictionary", "hla_hd_panel", "hla_hd"} & rt.paths.keys():
            raise ValueError("Python HLA typing requires paths.hla_hd_dictionary, paths.hla_hd or paths.hla_hd_panel")
        if hla_hd_engine == "python" or "hla_hd" in rt.paths:
            dna_hd = analysis / "10_HLA_typing/HLA-HD" / f"{case}_tumor_DNA_final.result.txt"
            add("hla_hd_dna", ("hla_extract",), (dna_hd,), evidence.hla_hd, rt, f"{case}_tumor_DNA", mhc,
                dna_hd, work / "hla-hd-dna")
            hla_parents.append("hla_hd_dna")
            if rna and not tag3 and rt.options.get("hla_hd_rna"):
                rna_hd = dna_hd.with_name(f"{case}_tumor_RNA_final.result.txt")
                add("hla_hd_rna", (rna_input,), (rna_hd,), evidence.hla_hd, rt, f"{case}_tumor_RNA", reads["tumor_RNA"],
                    rna_hd, work / "hla-hd-rna")
                hla_parents.append("hla_hd_rna")
    hla = neo / "Final_HLAcalls" / f"{case}_hlas.txt"
    add("hla", hla_parents, (hla,), evidence.resolve_hla, rt, dna_call if "hla_dna" in hla_parents else None,
        rna_call if "hla_rna" in hla_parents else None, sample.hla, hla, dna_hd, rna_hd)

    cnv = analysis / "08_CNVs"
    ascat_dir = cnv / "ASCAT3"
    ascat = tuple(ascat_dir / f"{case}_tumor.{ext}.txt" for ext in ("cnvs", "purityploidy"))
    ascat_signals = tuple(ascat_dir / f"{case}_{role}_{field}.txt" for role in ("tumor", "normal")
                          for field in ("BAF_rawBAF", "BAF", "LogR"))
    ascat_counts = tuple(ascat_dir / f"{case}_{role}_alleleFrequencies_chr{chrom}.txt" for role in ("tumor", "normal")
                         for chrom in ASCAT_CHROMOSOMES)
    corrected = ascat_dir / f"{case}_tumor_LogR_corrected.txt"
    correction_metrics = ascat_dir / "ASCAT_correction.tsv"
    segmented = tuple(ascat_dir / f"{case}_tumor.{track}.PCFed.txt" for track in ("LogR", "BAF"))
    fit_files = tuple(ascat_dir / f"{case}_tumor.{suffix}" for suffix in ("segments.txt", "segments_raw.txt", "copy-number-fit.json"))
    fit_plots = tuple(ascat_dir / f"{case}_tumor.{kind}.png" for kind in ("ASCATprofile", "rawprofile", "sunrise"))
    signal_plots = tuple(ascat_dir / f"ASCAT_results_{stage}_{case}_tumor.{sample}.png"
                         for stage, sample in (("Before_correction", "tumour"), ("Before_correction", "germline"),
                                               ("After_correction", "tumour"), ("After_correction", "germline"),
                                               ("Segmented", "ASPCF")))
    sequenza = tuple(cnv / "Sequenza" / f"{case}_{ext}.txt" for ext in ("segments", "confints_CP"))
    add("ascat_inputs", realigned_parents, (*ascat_counts, *ascat_signals, ascat_dir / "signal-preparation.json"),
        evidence.prepare_ascat, rt, case, sample.sex, realigned_tumor, realigned_normal, ascat_dir)
    add("ascat_corrected", ("ascat_inputs",), (corrected, correction_metrics), evidence.correct_ascat, rt,
        ascat_dir / f"{case}_tumor_LogR.txt", corrected, correction_metrics)
    add("ascat_segmented", ("ascat_corrected",), (*segmented, ascat_dir / f"{case}_tumor.segmentation.json"),
        evidence.segment_ascat, rt, case, sample.sex, corrected, ascat_dir)
    add("ascat", ("ascat_segmented",), (*ascat, *fit_files, *fit_plots, *signal_plots, ascat_dir / "ASCAT_results_QC_metrics.txt"),
        evidence.ascat, case, sample.sex, corrected, correction_metrics, ascat_dir)
    add("sequenza", realigned_parents, sequenza, evidence.sequenza, rt, case, sample.sex, realigned_tumor, realigned_normal,
        sequenza[0].parent, work / "sequenza")
    purity = cnv / "purity.json"
    add("purity", ("ascat", "sequenza"), (purity,), evidence.purity, rt, ascat[1], sequenza[1], purity)
    if rt.options.get("cnvkit"):
        dest = cnv / "CNVkit"
        source = marked["tumor_DNA"]
        products = (dest / f"{source.stem}.call.cns",)
        if rt.options.get("cnvkit_engine", "python") == "python":
            auxiliary = (".cnr", ".cns", "_scatter.png", "_diagram.pdf", "_breaks.tsv", "_gainloss.tsv")
            products += (dest / "reference.cnn", dest / "access.bed",
                         *(dest / f"{source.stem}{suffix}" for suffix in auxiliary))
        add("cnvkit", ("purity",), products, evidence.cnvkit, rt, source,
            marked["normal_DNA"], purity, sample.sex, wes, dest)
    if rt.options.get("control_freec"):
        dest = cnv / "controlFREEC"
        products = tuple(dest / f"{case}.pileup.gz_{suffix}" for suffix in (
            "CNVs", "ratio.txt", "BAF.txt",
        ))
        if rt.options.get("control_freec_engine", "python") == "python":
            products += (dest / f"{case}.pileup.gz_info.txt", dest / f"{case}.pileup.gz_subclones.txt")
            if rt.options.get("control_freec_reports", True):
                products += (dest / f"{case}.bed", dest / f"{case}.circos", dest / f"{case}.pileup.gz_ratio.png",
                             dest / f"{case}.pileup.gz_CNVs.p.value.txt")
        add("control_freec", realigned_parents, products, optional.control_freec,
            rt, case, sample.sex, realigned_tumor, realigned_normal, dest, regions,
            len(reads["tumor_DNA"]) == 2, wes)
    ccf = analysis / "09_CCF" / f"{case}_CCFest.tsv"
    add("ccf", ("purity", "vep"), (ccf,), evidence.clonality, rt, case, all_vep, purity, ascat, sequenza, ccf, work / "ccf")

    sources, vcf_for_prediction = ["vep_pick", "hla", "purity"], picked
    if phased:
        sources.append("phasing")
    canonical, splice = analysis / "12_pVACseq", None
    junction = None
    fusion_publications, fusion_tasks = [], []
    if rna:
        fusion_engine = rt.options.get("fusion_engine", "python")
        if fusion_engine not in {"python", "neofuse"}:
            raise ValueError(f"Unknown RNA fusion engine: {fusion_engine}")
        native_fusions = fusion_engine == "python"
        rna_run = work / ("native-fusion" if native_fusions else "neofuse")
        neofuse_tpm = rna_run / case / "TPM" / f"{case}.tpm.txt"
        rna_bam = rna_run / case / "STAR" / f"{case}.Aligned.sortedByCoord.out.bam"
        fusion_reports = tuple(rna_run / case / "NeoFuse" / f"MHC_{mhc}" / f"{case}_MHC{mhc}_{kind}.tsv"
                               for mhc in ("I", "II") for kind in ("filtered", "unfiltered"))
        chimeric_bam = rna_bam
        alignment_task = "rna_expression_alignment" if native_fusions else "neofuse"
        if native_fusions:
            chimeric_bam = rna_run / case / "STAR" / f"{case}.chimeric.bam"
            staged_bam = rt.paths.get("arriba_chimeric_bam")
            staged_expression = rt.paths.get("rna_expression_bam")
            rna_reads = reads["tumor_RNA"]
            expression_index = Path(f"{rna_bam}.bai")
            chim_files = _star_sidecars(rt, rna_reads, rna_bam.parent, "chimeric", staged_bam)
            expr_files = _star_sidecars(rt, rna_reads, rna_bam.parent, "expression", staged_expression)

            # task_graph unlinks primary outputs before calling either producer.
            # Check both tasks together, resolving directory aliases but not a cached
            # BAM link whose target is legitimately the staged input.
            written = [*chim_files, *expr_files]
            if rt.options.get("star_alignment_engine") == "star":
                if staged_bam is None or staged_expression is None:
                    written.append(rna_bam.parent / "tools.log")
                if staged_bam is None:
                    written.append(rna_bam.parent / "chimeric.Aligned.out.bam")
                if staged_expression is None:
                    written.append(rna_bam.parent / "expression.Aligned.sortedByCoord.out.bam")
            targets = {path.parent.resolve() / path.name for path in
                       (chimeric_bam, rna_bam, expression_index, *written)}
            inputs = {path for record in batch.cases for lane in record.lanes
                      for path in (lane.first, lane.second, lane.hla) if path is not None}
            inputs.update(rt.paths.values())
            inputs.update(Path(f"{path}.bai") for path in (staged_bam, staged_expression) if path is not None)
            for source in inputs:
                if source.parent.resolve() / source.name in targets or source.resolve() in targets:
                    raise ValueError(f"Input must be separate from the native STAR outputs: {source}")
            target_names = {path.name for path in targets}
            if any(path.parent.resolve() / path.name in targets for task in tasks.values()
                   for path in task.outputs if path.name in target_names):
                raise ValueError("A native STAR product coincides with another workflow output")
            # Discovered files are opened for writing in place, not unlinked.
            for path in written:
                if path.is_symlink() or (path.is_file() and path.stat().st_nlink > 1):
                    raise ValueError(f"Refusing to overwrite a linked STAR product: {path}")
            add("rna_chimeric", () if staged_bam is not None else (rna_input,), (chimeric_bam,),
                evidence.chimeric_rna_bam, rt, rna_reads, chimeric_bam, chimeric_bam.parent,
                discover=partial(tuple, chim_files) if chim_files else None)
            add(alignment_task, () if staged_expression is not None else (rna_input,), (rna_bam, expression_index),
                evidence.expression_rna_bam, rt, rna_reads, rna_bam, rna_bam.parent,
                discover=partial(tuple, expr_files) if expr_files else None)
        else:
            fuse_parents = ("hla", rna_input, *(("manta",) if manta else ()))
            add("neofuse", fuse_parents, (neofuse_tpm, rna_bam, Path(str(rna_bam) + ".bai"), *fusion_reports),
                evidence.neofuse, rt, case, reads["tumor_RNA"], hla, manta, rna_run)
        if native_fusions or rt.options.get("arriba_native_evidence"):
            fusion_dir = analysis / "11_Fusions" / "native_breakpoints"
            products = tuple(fusion_dir / f"{case}.{name}" for name in (
                "breakpoints.tsv", "discarded.tsv", "fusion_proteins.fa",
            ))
            genomic_sv = rt.paths.get("arriba_genomic_sv")
            if native_fusions:
                fusion_inputs = ["rna_chimeric"]
            else:
                staged_bam = rt.paths.get("arriba_chimeric_bam")
                chimeric_bam = staged_bam or rna_bam
                fusion_inputs = [] if staged_bam is not None else [alignment_task]
            if genomic_sv is None and manta is not None:
                genomic_sv = manta / "results/variants/somaticSV.vcf.gz"
                fusion_inputs.append("manta")
            add("arriba_native_evidence", fusion_inputs, products,
                write_fusion_breakpoints, chimeric_bam, rt.path("gtf"), rt.path("fasta"), *products,
                blacklist=rt.paths.get("arriba_blacklist"), known_fusions=rt.paths.get("arriba_known_fusions"),
                gene_set_order=rt.paths.get("arriba_gene_set_order"),
                genomic_sv=genomic_sv,
                min_support=int(rt.options.get("arriba_min_support", 2)),
                min_anchor=int(rt.options.get("arriba_min_anchor", 23)),
                max_expected=float(rt.options.get("arriba_max_expected", 0.3)),
                min_spliced_events=int(rt.options.get("arriba_min_spliced_events", 4)),
                interesting_contigs=rt.options.get("arriba_interesting_contigs", ARRIBA_INTERESTING_CONTIGS),
                mate_distance=int(rt.options.get("arriba_mate_distance", ARRIBA_FALLBACK_MATE_DISTANCE)),
                viral_contigs=rt.options.get("arriba_viral_contigs", ("AC_*", "NC_*")),
                top_viral_contigs=int(rt.options.get("arriba_top_viral_contigs", 5)),
                viral_covered_fraction=float(rt.options.get("arriba_viral_covered_fraction", 0.05)),
                disabled_filters=rt.options.get("arriba_disabled_filters"),
                genomic_distance=int(rt.options.get("arriba_genomic_distance", 100_000)),
                exonic_fraction=float(rt.options.get("arriba_exonic_fraction", 0.33)),
                mismatch_pvalue=float(rt.options.get("arriba_mismatch_pvalue", 0.01)),
                external_duplicate_marking=bool(rt.options.get("arriba_external_duplicate_marking", False)),
                max_homolog_identity=float(rt.options.get("arriba_max_homolog_identity", 0.30)),
                max_mismapper_fraction=float(rt.options.get("arriba_max_mismapper_fraction", 0.8)),
                parallel_scan=rt.threads >= 2 and bool(rt.options.get("arriba_parallel_scan", True)),
                annotation_cache=rt.paths.get("arriba_annotation_cache"),
                gtf_features=rt.options.get("arriba_gtf_features"),
                tags=rt.paths.get("arriba_tags"), protein_domains=rt.paths.get("arriba_protein_domains"),
                fill_sequence_gaps=bool(rt.options.get("arriba_fill_sequence_gaps", False)),
                strandedness=rt.options.get("arriba_strandedness", "auto"),
                require_genomic_support=bool(rt.options.get("arriba_require_genomic_support", genomic_sv is not None)))
        rna_output = analysis / "04_expression"
        expression_engine = rt.options.get("rna_expression_engine", "python" if native_fusions else "neofuse")
        if expression_engine == "python":
            tpm = work / "rna-expression" / neofuse_tpm.name
            add("rna_expression", (alignment_task,), (tpm,), write_gene_expression, rna_bam, rt.path("gtf"), tpm,
                paired=len(reads["tumor_RNA"]) == 2, threads=rt.threads, coordinate_parallel=True)
            expression_task = "rna_expression"
        elif expression_engine == "neofuse" and not native_fusions:
            tpm, expression_task = neofuse_tpm, "neofuse"
        else:
            raise ValueError(f"Incompatible RNA expression engine {expression_engine!r} for fusion engine {fusion_engine}")
        fusion_report_task = "neofuse"
        if native_fusions:
            fusion_report_layout = rt.options.get("fusion_report_layout", "native")
            if fusion_report_layout not in ("native", "neofuse"):
                raise ValueError(f"Unknown fusion report layout: {fusion_report_layout!r}")
            fusion_report_task = "fusion_reports"
            add(fusion_report_task, ("arriba_native_evidence", "hla", expression_task), fusion_reports,
                write_fusion_reports, products[0], products[2], hla, tpm, fusion_reports,
                scores=rt.paths.get("fusion_binding_scores"), max_rank=float(rt.options.get("fusion_rank", 2)),
                scorer_image=rt.paths.get("fusion_scorer_image"),
                intra_op_threads=rt.options.get("fusion_intra_op_threads", 1),
                require_scores=True, neofuse_layout=fusion_report_layout == "neofuse")
        vcf_for_prediction = rna_output / f"{case}_vep_somatic_gx.vcf.gz"
        add("rna_evidence", ("vep_pick", expression_task), (*variants.indexed(vcf_for_prediction),
            rna_output / "rna-evidence.json", rna_output / "expression-evidence.json"),
            evidence.rna_evidence, rt, case, picked, tpm, rna_bam, rna_output)
        released_tpm = rna_output / tpm.name
        add("expression_table", (expression_task,), (released_tpm,), copyfile, tpm, released_tpm)
        for src in fusion_reports:
            mhc = src.parent.name.removeprefix("MHC_")
            suffix = src.stem.rsplit("_", 1)[-1]
            dst = analysis / "11_Fusions/NeoFuse" / f"Class_{mhc}" / f"{case}_NeoFuse_MHC_Class_{mhc}_{suffix}.tsv"
            name = f"fusion_{mhc}_{suffix}"
            add(name, (fusion_report_task,), (dst,), copyfile, src, dst)
            fusion_publications.append(dst)
            fusion_tasks.append(name)
        sources.append("rna_evidence")
        if not tag3:
            junction = analysis / "11_regtools" / f"{case}_regtools.tsv"
            add("regtools", (alignment_task, "phasing" if phased else "vep_pick"), (junction,),
                evidence.splice_junctions, rt, rna_bam, phased or picked, junction, work / "regtools")
            splice = analysis / "12_pVACsplice"
            add("pvacsplice", ("regtools", "rna_evidence", "purity", "hla"), (splice / SPLICE_SUMMARY,),
                evidence.predict, rt, case, vcf_for_prediction, hla, purity, splice, junctions=junction,
                discover=partial(evidence.prediction_tables, case, splice, splice=True))
    add("pvacseq", sources, (canonical / SUMMARY,), evidence.predict, rt, case, vcf_for_prediction, hla, purity,
        canonical, phased=phased, tag3=tag3, discover=partial(evidence.prediction_tables, case, canonical))
    protein = neo / "protein-evidence.json"
    add("protein_matches", ("ccf", "pvacseq", *(("pvacsplice",) if splice else ()), *fusion_tasks), (protein,),
        evidence.protein_matches, rt, case, canonical, splice, tuple(fusion_publications), ccf, purity, neo,
        work / "protein", discover=partial(evidence.matched_files, protein))
    if {"mixmhc", "mixmhc_parameters"} & rt.paths.keys():
        if dna_hd is None or "mixmhc_alleles" not in rt.paths:
            raise ValueError("MixMHC2pred needs HLA-HD and paths.mixmhc_alleles")
        for label, source in (("canonical", None), ("splicing", junction)):
            if label == "splicing" and source is None:
                continue
            receipt = analysis / "13_mixMHC2pred" / f"{label}.json"
            parents = ["hla_hd_dna", "rna_evidence" if rna else "vep_pick"]
            if source is not None:
                parents.append("regtools")
            elif phased is not None:
                parents.append("phasing")
            add(f"mixmhc_{label}", parents, (receipt,), optional.mix_mhc,
                rt, case, dna_hd, vcf_for_prediction, phased, source, receipt, work / f"mixmhc-{label}",
                discover=partial(listed_files, receipt, "files"))
    if "igs" in rt.paths:
        score = analysis / "14_IGS" / "scoring.json"
        add("immunogenicity", ("pvacseq",), (score,), evidence.immune_score, rt, case, canonical, score,
            work / "immunogenicity", discover=partial(listed_files, score, "files"))
    if ({"mixcr_engine", "mixcr_dna_preset", "mixcr_rna_preset"} & rt.options.keys()
            or {"mixcr_germline_segments", "mixcr", "mixcr_dna_preset_spec", "mixcr_rna_preset_spec"}
            & rt.paths.keys()):
        engine = rt.options.get("mixcr_engine", "python")
        if engine not in ("python", "licensed_reference"):
            raise ValueError("Set options.mixcr_engine to python or licensed_reference")
        for role, inputs in reads.items():
            receipt = analysis / "15_BCR_TCR" / f"{role}-mixcr.json"
            read_task = f"{role}.trim" if rt.options.get("trim_rna" if role == "tumor_RNA" else "trim_dna") else f"{role}.reads"
            if engine == "licensed_reference":
                resources = evidence.licensed_mixcr_resources(rt, role, validate_resources)
                add(f"{role}.mixcr", (read_task,), (receipt,), evidence.licensed_mixcr,
                    rt, role, inputs, case, receipt, *resources,
                    discover=partial(evidence.licensed_mixcr_outputs, receipt, case, role), resolved_inputs=resources)
                continue
            reference = evidence.mixcr_reference(rt, role)
            if reference is None or (validate_resources and not reference.is_file()):
                raise ValueError(f"Cannot resolve MiXCR library for {role}. Set paths.mixcr_germline_segments "
                                 "to a local RepSeq.io library, MiXCR JAR, or germline TSV")
            add(f"{role}.mixcr", (read_task,), (receipt,), evidence.mixcr, rt, role, inputs, case, receipt, reference,
                discover=partial(listed_files, receipt, "files"), resolved_inputs=(reference,))
    report = neo / f"{case}_sample_info.tsv"
    tmb_files = tuple(analysis / "07_MutationalBurden" / f"{case}_mutational_burden{suffix}.txt" for suffix in ("", "_coding"))
    add("sample_report", ("ccf", "pvacseq", "vep"), (report, *tmb_files, analysis / "14_CSiN" / f"{case}_CSiN.tsv"),
        tables_for, rt, case, purity, ccf, all_vep, tumor, normal, canonical, analysis, report)


def build_tasks(rt: Runtime, batch: InputBatch, output: Path, *, dna_only: bool, variants_only: bool = False,
                validate_resources: bool = False, release_settings=None) -> dict[str, ArtifactTask]:
    if not (dna_only or variants_only):
        rna_cases = [case.name for case in batch.cases if any(lane.role == "tumor_RNA" for lane in case.lanes)]
        staged = {"arriba_chimeric_bam", "rna_expression_bam", "arriba_genomic_sv"}
        if rt.options.get("fusion_engine", "python") != "python":
            staged = staged - {"rna_expression_bam"} if rt.options.get("arriba_native_evidence") else set()
        shared = sorted(staged.intersection(rt.paths))
        if len(rna_cases) > 1 and shared:
            raise ValueError(f"Cannot share case-specific {', '.join(shared)} across RNA cases: {', '.join(rna_cases)}")
        if rna_cases and {"rna_expression_bam", "arriba_chimeric_bam"}.issubset(shared):
            expression, chimeric = rt.paths["rna_expression_bam"], rt.paths["arriba_chimeric_bam"]
            # The two STAR profiles use different filters and sorting. Binding
            # both links to one input also breaks task ownership on resume.
            if (expression.resolve() == chimeric.resolve()
                    or expression.is_file() and chimeric.is_file() and expression.samefile(chimeric)):
                raise ValueError("rna_expression_bam and arriba_chimeric_bam must be distinct STAR outputs")
    resources = output / "results/supplemental/00_prepare_Intervals"
    tasks = {"reference": ArtifactTask((), (resources / "reference.json", *interval_products(rt, batch.assay == "wes", resources),
                                            resources / "regions.bed.gz", resources / "regions.bed.gz.tbi"),
                                       partial(prepare_reference, rt, batch.assay == "wes", resources),
                                       lambda: (*listed_files(resources / "reference.json", "shards"),
                                                *listed_files(resources / "reference.json", "files")))}
    for sample in batch.cases:
        case_tasks(rt, batch, sample, output, resources, tasks, dna_only=dna_only,
                   variants_only=variants_only, validate_resources=validate_resources, release_settings=release_settings)
    if not dna_only:
        qc = output / "results/pipeline_info/QC"
        reports = tuple(output / "results/analyses" / sample.name / "QC" for sample in batch.cases)
        deps = tuple(name for name in tasks if name.endswith((".fastqc", ".alignment_qc", ".trim")))
        engine = rt.options.get("multiqc_engine", "python")
        if engine == "python":
            products = (qc / "multiqc_report.html", qc / "multiqc_data/multiqc_general_stats.txt",
                        qc / "multiqc_data/multiqc_data.json")
            tasks["multiqc"] = ArtifactTask(deps, products, partial(write_quality_summary, reports, qc))
        elif engine == "multiqc":
            tasks["multiqc"] = ArtifactTask(deps, (qc / "multiqc_report.html",), partial(
                rt.run, "multiqc", "multiqc", "--force", "--outdir", qc, *reports, cwd=qc,
            ))
        else:
            raise ValueError(f"Unknown quality summary engine: {engine}")
    return tasks


def _available_cpus() -> frozenset[int]:
    try:
        return frozenset(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        return frozenset(range(os.cpu_count() or 1))


def _cpu_ticks(cpus: frozenset[int]) -> tuple[int, int, int] | None:
    """Linux per-CPU ticks for the scheduler's affinity mask. Fail closed."""
    try:
        if _available_cpus() != cpus:
            return None
        rows = {}
        for line in Path("/proc/stat").read_text().splitlines():
            label, *values = line.split()
            if label.startswith("cpu") and label[3:].isdigit() and int(label[3:]) in cpus:
                # Guest time is already included in user/nice.
                ticks = list(map(int, values[:8]))
                rows[int(label[3:])] = (sum(ticks), ticks[3], ticks[4])
        if rows.keys() == cpus:
            return tuple(map(sum, zip(*rows.values())))
    except (OSError, ValueError, IndexError):
        pass
    return None


def _host_sample(cpus: frozenset[int]) -> HostSample | None:
    """Require Linux memory availability, swap counters and memory PSI for extra work."""
    ticks = _cpu_ticks(cpus)
    if ticks is None:
        return None
    try:
        memory = {key: int(value) for key, value, unit in (
            line.split() for line in Path("/proc/meminfo").read_text().splitlines()
            if line.startswith(("MemAvailable:", "MemTotal:"))) if unit == "kB"}
        swap = {key: int(value) for key, value in (
            line.split() for line in Path("/proc/vmstat").read_text().splitlines()
            if line.startswith(("pswpin ", "pswpout ")))}
        # PSI 'some' includes full stalls. Compare cumulative times across
        # the same interval as CPU and swap instead of an unrelated average.
        pressure = Path("/proc/pressure/memory").read_text().splitlines()
        some = next(line for line in pressure if line.startswith("some "))
        stall = int(dict(part.split("=") for part in some.split()[1:])["total"])
        if min([stall, *swap.values(), *memory.values()]) < 0:
            return None
        return HostSample(ticks, memory["MemAvailable:"], memory["MemTotal:"], swap["pswpin"], swap["pswpout"], stall)
    except (OSError, ValueError, KeyError, StopIteration):
        return None


def _task_demand(name: str, rt: Runtime, container: str) -> TaskDemand:
    """Top-level reservations only. Weights are relative costs, not measured seconds."""
    step = name.rsplit("/", 1)[-1]
    threads, options = rt.threads, rt.options
    shards = int(options.get("variant_shard_workers", 1))
    if step.endswith(".mixcr"):
        return TaskDemand(int(options.get("mixcr_read_workers", threads)), background=True)
    if step.endswith(".reads"):
        return TaskDemand(threads if container == "bam" else 1)
    if step.endswith(".fastqc") and options.get("fastqc_engine", "python") == "python":
        return TaskDemand(min(threads, 2))
    if step.endswith(".trim") and options.get("fastp_engine") == "fastp":
        return TaskDemand(options.get("fastp_threads", threads))
    if step.endswith(".dna"):
        # Alignment can overlap uBAM creation. Merge and BQSR run in later phases.
        workers = int(options.get("dna_shard_workers", 1))
        align = threads + (min(threads, 2) if workers > 1 else 0)
        return TaskDemand(max(align, workers, int(options.get("merge_workers", 1))), weight=8)
    if step.endswith(".realign"):
        native = all(options.get(key, "python") == "python"
                     for key in ("realignment_engine", "realignment_targets_engine"))
        return TaskDemand(max(threads, shards) if native else threads * shards, weight=5)
    if step in {"rna_expression_alignment", "rna_chimeric"}:
        return TaskDemand(max(threads, int(options.get("star_alignment_workers", threads))), weight=5)
    if step == "germline":
        native = options.get("haplotype_engine", "python") == "python"
        per_shard = int(options.get("haplotype_region_workers", 1)) if native else threads
        scoring = int(options.get("nvscore_threads", 16)) * int(options.get("nvscore_shard_workers", 2))
        return TaskDemand(max(shards * per_shard, scoring), weight=4, exclusive_group="models")
    if step == "mutect2":
        native = options.get("mutect_engine", "python") == "python"
        return TaskDemand(shards if native else threads * shards, weight=4)
    if step in {"pvacseq", "pvacsplice"}:
        return TaskDemand(threads * int(options.get("prediction_workers", 1)), exclusive_group="models")
    if step == "fusion_reports":
        return TaskDemand(int(options.get("fusion_intra_op_threads", 1)), exclusive_group="models")
    if step in {"expression_table", "hla", "multiqc", "purity"} or step.startswith(("fusion_I_", "fusion_II_")):
        return TaskDemand(1)
    if step == "manta" and options.get("manta_engine", "python") == "python":
        return TaskDemand(shards)
    if step in {"manta", "strelka", "varscan", "phasing"}:
        return TaskDemand(max(threads, shards))
    return TaskDemand(threads)


def _schedule(args, rt: Runtime, batch: InputBatch, tasks, release_settings=None) -> CriticalSchedule | None:
    budget = getattr(args, "cpu_budget", None)
    idle = getattr(args, "idle_backfill", False)
    if getattr(args, "scheduler", None) in (None, "fifo"):
        if budget is not None or idle:
            raise ValueError("--cpu-budget and --idle-backfill require --scheduler critical")
        return None
    if args.workers is not None and args.workers < 1:
        raise ValueError("workers must be positive")
    cpus = _available_cpus()
    available = len(cpus)
    # Default to 80 of 96 CPUs, leaving headroom for I/O and native helper pools.
    budget = max(1, available * 5 // 6) if budget is None else min(available, budget)
    probe = IdleBackfill(available, partial(_host_sample, cpus), memory_gib=rt.memory) if idle else None
    demands = {}
    for name, task in tasks.items():
        step = name.rsplit("/", 1)[-1]
        local = task.run.args[0] if release_settings and step in release_settings["tasks"] else rt
        demand = _task_demand(name, local, batch.container)
        if release_settings and (step.endswith(".mixcr") or step == "arriba_native_evidence"):
            # The large read loops must never share the workflow interpreter.
            demand = replace(demand, exclusive_group="fusion-immune")
        demands[name] = demand
    return CriticalSchedule(budget, demands, probe)


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--assay", choices=("wgs", "wes"), default="wes")
    parser.add_argument("--capture-kit")
    parser.add_argument("--rna-protocol", choices=("standard", "tag3"), default="standard")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--profile", type=release_profiles.profile_name, choices=release_profiles.PROFILES,
                        help="Top-level scheduling threads (1 or up to 4). Modules may use additional workers.")
    parser.add_argument("--workers", type=int, help="Strict upper bound on simultaneous top-level tasks (default 1)")
    parser.add_argument("--scheduler", choices=("fifo", "critical"),
                        help="Use FIFO or prioritize weighted downstream paths within a CPU budget")
    parser.add_argument("--cpu-budget", type=int,
                        help="Critical scheduler CPU estimate (default 5/6 of available CPUs, capped by affinity). "
                             "An oversized task runs alone. This does not change internal thread counts.")
    parser.add_argument("--idle-backfill", action="store_true",
                        help="Recheck Linux CPU idle, MemAvailable, swap and memory PSI every 15s while blocked. "
                             "Permit up to 3 extra foreground tasks, one per window, each <= 1/6 of available CPUs. "
                             "Estimated CPU reservations may exceed capacity, --workers still applies.")
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--expected-source-sha256", help="Require the source digest approved for this run")
    parser.add_argument("--until", choices=("dna", "variants", "report"), default="report",
                        help="Stop after DNA preparation, variant annotation and phasing, or the full report")


_DNA_SCRATCH = {"bwa_temp_dir", "ubam_temp_dir", "markdup_temp_dir", "bqsr_temp_dir"}


def _scratch_identity(paths: dict[str, Path], *, resume: bool) -> dict:
    # Temporary files change directory size and timestamps. Bind each configured
    # role to the same physical directory without relaxing any input stamps.
    result = {}
    for role in sorted(_DNA_SCRATCH.intersection(paths)):
        path = paths[role]
        if not resume:
            path.mkdir(parents=True, exist_ok=True)
        if not path.is_dir():
            raise ValueError(f"Missing or invalid scratch directory for {role}: {path}")
        result[role] = [str(path), str(path.resolve(strict=True)), *file_stamp(path)[:2]]
    return result


def launch(args: argparse.Namespace) -> dict:
    started = perf_counter()
    from .bwa_seeds import packed_index_prefix

    implementation = source_manifest(Path(__file__).parent)
    implementation_digest = source_digest(implementation)
    for expected in (environ.get("NEXTNEOPI_EXPECTED_SOURCE_SHA256"),
                     getattr(args, "expected_source_sha256", None)):
        if expected is not None:
            require_source(expected, implementation_digest)

    config, output = args.config.resolve(), args.output.resolve()
    config_text, manifest_text = config.read_text(), args.manifest.read_text()
    batch = parse_batch(args.manifest, args.assay, args.rna_protocol, args.capture_kit)
    rt = load_runtime(config, args.assay, args.capture_kit)
    settings = None
    if getattr(args, "profile", None):
        rt, settings = release_profiles.configure(rt, batch, args)
        args = argparse.Namespace(**{**vars(args), "workers": settings["workers"], "scheduler": settings["scheduler"]})
    elif args.workers is None:
        args = argparse.Namespace(**{**vars(args), "workers": 1})
    tasks = build_tasks(rt, batch, output, dna_only=args.until == "dna", variants_only=args.until == "variants",
                        validate_resources=not args.plan_only, release_settings=settings)
    if (config.read_text(), args.manifest.read_text()) != (config_text, manifest_text):
        raise ValueError("Config or manifest changed while preparing the workflow")
    provenance = {"source_sha256": implementation_digest, "config_sha256": sha256(config_text.encode()).hexdigest(),
                  "manifest_sha256": sha256(manifest_text.encode()).hexdigest()}
    if settings:
        release_profiles.verify_graph(tasks, settings)
        provenance["release"] = settings
    schedule = _schedule(args, rt, batch, tasks, settings)
    if args.plan_only:
        plan = {"state": "PLANNED", "engine": "python", **provenance, "tasks": {
            name: {"parents": list(step.parents), "outputs": [str(p) for p in step.outputs]} for name, step in tasks.items()
        }}
        if schedule:
            plan.update(workers=args.workers, scheduler=schedule.describe({k: v.parents for k, v in tasks.items()}))
        return plan
    if not 1 <= args.workers:
        raise ValueError("workers must be positive")
    if args.until == "report" and "supported_hla" not in rt.paths:
        raise ValueError("Supply paths.supported_hla for the full run")
    status = output / "results/pipeline_info" / RUN_STATUS
    scratch = _scratch_identity(rt.paths, resume=status.is_file())
    # Filter by role, not by path. A resource also used as scratch still
    # receives its complete scientific input fingerprint.
    drafts = [p for role, p in rt.paths.items() if role not in _DNA_SCRATCH and p.exists()]
    if args.until == "report" and (deepimmuno_assets := rt.paths.get("deepimmuno_assets")) is not None:
        from .deepimmuno import asset_files

        drafts.extend(asset_files(deepimmuno_assets))
    if args.until == "report" and (mhcflurry_assets := rt.paths.get("mhcflurry_assets")) is not None:
        from .mhcflurry_native import asset_files as flurry_assets

        drafts.extend(flurry_assets(mhcflurry_assets))
    if args.until == "report" and (mhcnuggets_assets := rt.paths.get("mhcnuggets_assets")) is not None:
        from .mhcnuggets_native import asset_files as nuggets_assets

        drafts.extend(nuggets_assets(mhcnuggets_assets))
    if args.until == "report" and (bigmhc_assets := rt.paths.get("bigmhc_assets")) is not None:
        from .bigmhc_native import asset_files as bigmhc_files

        drafts.extend(bigmhc_files(bigmhc_assets))
    if args.until == "report" and (netmhcstabpan_assets := rt.paths.get("netmhcstabpan_assets")) is not None:
        from .netmhcstabpan import asset_files as stability_assets

        drafts.extend(stability_assets(netmhcstabpan_assets))
    fasta = rt.path("fasta")
    index = packed_index_prefix(rt.path("bwa_index"))
    drafts.extend((Path(f"{fasta}.fai"), fasta.with_suffix(".dict")))
    drafts.extend(Path(f"{index}.{suffix}") for suffix in ("amb", "ann", "bwt", "pac", "sa"))
    if (alt := Path(f"{index}.alt")).is_file():
        drafts.append(alt)
    if (star := rt.paths.get("star")) and star.is_dir() and any(
        name.endswith(("/rna_chimeric", "/rna_expression_alignment", "/neofuse")) for name in tasks
    ):
        drafts.extend(path for path in sorted(star.iterdir()) if path.is_file())
    for path in rt.paths.values():
        if path.name.endswith((".vcf.gz", ".bed.gz", ".bam", ".vcf")):
            drafts.extend(sidecar for suffix in (".tbi", ".csi", ".bai", ".idx")
                          if (sidecar := Path(f"{path}{suffix}")).is_file())
    drafts.extend(path for sample in batch.cases for lane in sample.lanes
                  for path in (lane.first, lane.second, lane.hla) if path is not None)
    if args.until != "dna" and (release := variants.vep_release(rt)) is not None:
        from .vep_cache import cache_files

        drafts.extend(cache_files(release))
    if any(name.endswith(("/hla_dna", "/hla_rna")) for name in tasks):
        drafts.extend(file for kind in ("dna", "rna") if f"hla_{kind}_fasta" not in rt.paths
                      and (prefix := rt.paths.get(f"hla_{kind}")) is not None
                      for file in packed_panel_files(prefix) if file.is_file())
    # Use the paths bound to the actual tasks. A second library lookup can
    # pick a different file if aliases change after task construction.
    drafts.extend(dict.fromkeys(path for task in tasks.values() for path in task.resolved_inputs))
    inputs = {str(path): file_stamp(path) for path in drafts}
    identity = {"config": config_text, "manifest": manifest_text, "assay": args.assay,
                "capture_kit": args.capture_kit, "rna_protocol": args.rna_protocol, "until": args.until,
                "inputs": inputs, "implementation": implementation, "planned_tasks": sorted(tasks), **provenance}
    if scratch:
        identity["scratch_directories"] = scratch
    return execute_artifacts(tasks, status, workers=args.workers, identity=identity,
                             preparation_seconds=perf_counter() - started, schedule=schedule)
