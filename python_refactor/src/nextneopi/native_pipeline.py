"""Run a paired-tumor workflow from reads through candidate reports in Python."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from hashlib import sha256
import json
from multiprocessing import get_context
from os import environ
from pathlib import Path
from shutil import copyfile, rmtree
from tempfile import TemporaryDirectory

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
from .scientific_steps import summarize
from .source_provenance import require_source, source_digest, source_manifest
from .task_graph import ArtifactTask, execute_artifacts, file_stamp, write_status
from .upstream_inputs import CaseInputs, InputBatch, merge_reads, parse_batch


RUN_STATUS = "native-execution.json"
PAIRED_WES_DEFAULTS = {
    "nvscore_engine": "python",
}


def listed_files(receipt: Path, key: str) -> tuple[Path, ...]:
    return tuple(Path(path) for path in json.loads(receipt.read_text())[key])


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


def trim(rt: Runtime, reads: tuple[Path, ...], trimmed: tuple[Path, ...], report: Path, work: Path,
         *, output_plan=None) -> None:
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
    options = [item for index, (input_file, output) in enumerate(zip(reads, trimmed, strict=True), 1)
               for item in (f"--in{index}", input_file, f"--out{index}", output)]
    rt.run("fastp", "fastp", "--thread", rt.threads, *options, "--json", report, *flags, cwd=work)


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
                                     "unaligned_bam.py", "alignment_tags.py", "duplicate_marking.py", "sambamba_order.py", "alignment_order.py", "alignment_merge.py",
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
               validate_resources: bool = False) -> None:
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

    def add(name, parents, outputs, function, *arguments, discover=None, **kwargs):
        deps = tuple(parent if parent == "reference" else f"{case}/{parent}" for parent in parents)
        tasks[f"{case}/{name}"] = ArtifactTask(deps, tuple(outputs), partial(function, *arguments, **kwargs), discover)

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
                output_plan=plan, discover=discover)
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
            if staged_bam is not None and staged_bam.absolute() == chimeric_bam.absolute():
                raise ValueError("paths.arriba_chimeric_bam must be separate from the native fusion output")
            add("rna_chimeric", () if staged_bam is not None else (rna_input,),
                (chimeric_bam,),
                evidence.chimeric_rna_bam, rt, reads["tumor_RNA"], chimeric_bam, chimeric_bam.parent)
            staged_expression = rt.paths.get("rna_expression_bam")
            if staged_expression is not None and staged_expression.absolute() == rna_bam.absolute():
                raise ValueError("paths.rna_expression_bam must be separate from the native expression output")
            add(alignment_task, () if staged_expression is not None else (rna_input,), (rna_bam, Path(str(rna_bam) + ".bai")),
                evidence.expression_rna_bam, rt, reads["tumor_RNA"], rna_bam, rna_bam.parent)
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
                genomic_sv=genomic_sv,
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
    if "mixcr_engine" in rt.options or {"mixcr_germline_segments", "mixcr"} & rt.paths.keys():
        if rt.options.get("mixcr_engine", "python") != "python":
            raise ValueError("Set options.mixcr_engine to python or remove it to use native clone analysis")
        reference = evidence.mixcr_reference(rt)
        if reference is None or (validate_resources and not reference.is_file()):
            raise ValueError("Set paths.mixcr_germline_segments to a local RepSeq.io library, MiXCR JAR, or germline TSV")
        for role, inputs in reads.items():
            receipt = analysis / "15_BCR_TCR" / f"{role}-mixcr.json"
            read_task = f"{role}.trim" if rt.options.get("trim_rna" if role == "tumor_RNA" else "trim_dna") else f"{role}.reads"
            add(f"{role}.mixcr", (read_task,), (receipt,), evidence.mixcr, rt, role, inputs, case, receipt, reference,
                discover=partial(listed_files, receipt, "files"))
    report = neo / f"{case}_sample_info.tsv"
    tmb_files = tuple(analysis / "07_MutationalBurden" / f"{case}_mutational_burden{suffix}.txt" for suffix in ("", "_coding"))
    add("sample_report", ("ccf", "pvacseq", "vep"), (report, *tmb_files, analysis / "14_CSiN" / f"{case}_CSiN.tsv"),
        tables_for, rt, case, purity, ccf, all_vep, tumor, normal, canonical, analysis, report)


def build_tasks(rt: Runtime, batch: InputBatch, output: Path, *, dna_only: bool, variants_only: bool = False,
                validate_resources: bool = False) -> dict[str, ArtifactTask]:
    resources = output / "results/supplemental/00_prepare_Intervals"
    tasks = {"reference": ArtifactTask((), (resources / "reference.json", *interval_products(rt, batch.assay == "wes", resources),
                                            resources / "regions.bed.gz", resources / "regions.bed.gz.tbi"),
                                       partial(prepare_reference, rt, batch.assay == "wes", resources),
                                       lambda: (*listed_files(resources / "reference.json", "shards"),
                                                *listed_files(resources / "reference.json", "files")))}
    for sample in batch.cases:
        case_tasks(rt, batch, sample, output, resources, tasks, dna_only=dna_only,
                   variants_only=variants_only, validate_resources=validate_resources)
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


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--assay", choices=("wgs", "wes"), default="wes")
    parser.add_argument("--capture-kit")
    parser.add_argument("--rna-protocol", choices=("standard", "tag3"), default="standard")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--expected-source-sha256", help="Require the source digest approved for this run")
    parser.add_argument("--until", choices=("dna", "variants", "report"), default="report",
                        help="Stop after DNA preparation, variant annotation and phasing, or the full report")


def launch(args: argparse.Namespace) -> dict:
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
    tasks = build_tasks(rt, batch, output, dna_only=args.until == "dna", variants_only=args.until == "variants",
                        validate_resources=not args.plan_only)
    if (config.read_text(), args.manifest.read_text()) != (config_text, manifest_text):
        raise ValueError("Config or manifest changed while preparing the workflow")
    provenance = {"source_sha256": implementation_digest, "config_sha256": sha256(config_text.encode()).hexdigest(),
                  "manifest_sha256": sha256(manifest_text.encode()).hexdigest()}
    if args.plan_only:
        return {"state": "PLANNED", "engine": "python", **provenance, "tasks": {
            name: {"parents": list(step.parents), "outputs": [str(p) for p in step.outputs]} for name, step in tasks.items()
        }}
    if not 1 <= args.workers:
        raise ValueError("workers must be positive")
    if args.until == "report" and "supported_hla" not in rt.paths:
        raise ValueError("Supply paths.supported_hla for the full run")
    drafts = [p for p in rt.paths.values() if p.exists()]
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
    alt = Path(f"{packed_index_prefix(rt.path('bwa_index'))}.alt")
    if alt.is_file():
        drafts.append(alt)
    drafts.extend(path for sample in batch.cases for lane in sample.lanes
                  for path in (lane.first, lane.second, lane.hla) if path is not None)
    if args.until != "dna" and (release := variants.vep_release(rt)) is not None:
        from .vep_cache import cache_files

        drafts.extend(cache_files(release))
    if any(name.endswith(("/hla_dna", "/hla_rna")) for name in tasks):
        drafts.extend(file for kind in ("dna", "rna") if f"hla_{kind}_fasta" not in rt.paths
                      and (prefix := rt.paths.get(f"hla_{kind}")) is not None
                      for file in packed_panel_files(prefix) if file.is_file())
    if any(name.endswith(".mixcr") for name in tasks) and (reference := evidence.mixcr_reference(rt)) is not None:
        drafts.append(reference)
    inputs = {str(path): file_stamp(path) for path in drafts}
    status = output / "results/pipeline_info" / RUN_STATUS
    identity = {"config": config_text, "manifest": manifest_text, "assay": args.assay,
                "capture_kit": args.capture_kit, "rna_protocol": args.rna_protocol, "until": args.until,
                "inputs": inputs, "implementation": implementation, **provenance}
    return execute_artifacts(tasks, status, workers=args.workers, identity=identity)
