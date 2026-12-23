"""Somatic callers, germline calls and annotation in the Python workflow."""

from argparse import Namespace
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import closing, nullcontext
from functools import partial
from hashlib import sha256
from itertools import groupby
import json
from multiprocessing import get_context
from pathlib import Path
from shutil import copyfile

from .bam_readcounts import write_readcounts
from .bqsr_estimate import stage_known_sites
from .contamination import write_contamination
from .decision_steps import write_somatic_consensus
from .dna_steps import gather_recalibrated_bams
from .germline_shards import call_germline_shard
from .manta_calling import call_manta
from .manta_steps import generate_candidates as generate_manta_candidates
from .manta_vcf import write_candidate_variants
from .mpileup import mpileup_fields, pileup_engine
from .mutect_activity import write_mutect_activity
from .mutect_evidence import merge_callable_stats, select_supported_variants, write_pileup_summaries
from .mutect_filter import filter_somatic_calls
from .mutect_shards import call_somatic_shard
from .mutect_wgs import WGS_TILE_SIZE
from .native_runtime import Runtime
from .pair_hmm_batch import run_cuda_shard
from .read_orientation import write_orientation_priors
from .read_phasing import write_read_phasing
from .realigned_bam import write_realigned_bam
from .realignment_targets import write_realignment_targets
from .rna_workflow import pack_vcf
from .strelka_depth import chromosome_depth
from .strelka_evs import EVSModel
from .strelka_shards import call_shard as call_strelka_shard
from .strelka_shards import format_strelka_record, publish_blocks, shard_blocks
from .task_graph import ArtifactTask, execute_artifacts, file_stamp
from .transcript_consequences import annotate_small_variants
from .variant_tranches import filter_tranches
from .varscan_artifacts import filter_artifacts
from .varscan_confidence import process_somatic
from .varscan_somatic import SomaticParameters, call_somatic, call_somatic_pileup
from .vcf_shards import merge_shards, rename_somatic_samples
from .vep_proteins import write_vep_proteins


def indexed(vcf: Path) -> tuple[Path, Path]:
    return vcf, Path(str(vcf) + ".tbi")


def repeat(flag: str, paths) -> list:
    return [item for path in paths for item in (flag, path)]


def intervals(directory: Path) -> list[Path]:
    shards = sorted((directory / "split").glob("*-scattered.interval_list"))
    if not shards:
        raise ValueError(f"No interval shards in {directory}")
    return shards


def run_shards(rt: Runtime, regions: Path, action) -> list:
    with ThreadPoolExecutor(max_workers=rt.options.get("variant_shard_workers", 1)) as pool:
        return list(pool.map(action, intervals(regions)))


def mutect(rt: Runtime, case: str, tumor: Path, normal: Path, regions: Path, output: Path, work: Path, *,
           wgs: bool = False) -> None:
    fasta = rt.path("fasta")
    common_sites = rt.path("common_sites")
    region_list = Path(json.loads((regions / "reference.json").read_text())["regions"])
    gatk = partial(rt.run, "dna", "gatk")
    steps, raw_slices = {}, []
    audit_activity = bool(rt.options.get("mutect_activity_audit", False))
    engine = rt.options.get("mutect_engine", "python")
    if engine not in {"gatk", "python"}:
        raise ValueError(f"Unknown Mutect2 engine: {engine}")
    python_engine = engine == "python"
    combined_downsampling = bool(rt.options.get("mutect_combined_downsampling", True))
    tile_size = int(rt.options.get("mutect_wgs_tile_size", WGS_TILE_SIZE)) if wgs and python_engine else None
    if tile_size is not None and tile_size < 1:
        raise ValueError("options.mutect_wgs_tile_size must be positive")
    single_precision = bool(rt.options.get("mutect_single_precision", not wgs))
    device = rt.options.get("mutect_pairhmm_device", "cpu")
    if device not in ("cpu", "cuda-fp32"):
        raise ValueError("Expected cpu or cuda-fp32 for mutect_pairhmm_device")
    if device == "cuda-fp32" and (wgs or not single_precision or not python_engine):
        raise ValueError("CUDA PairHMM requires the Python WES single-precision Mutect2 engine")
    workers = rt.options.get("variant_shard_workers", 1)
    tumor_sample, normal_sample = f"{case}_tumor", f"{case}_normal"
    shard_pool = ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) if python_engine and workers > 1 else None

    def call(shard: Path, raw: Path, orientation: Path, stats: Path, directory: Path) -> None:
        if audit_activity:
            write_mutect_activity(tumor, normal, fasta, shard, directory / "activity", panel=rt.paths.get("pon"),
                                  block_size=tile_size)
        if python_engine:
            run = partial(call_somatic_shard, tumor, normal, fasta, shard, raw, stats, tumor_sample, normal_sample,
                          panel=rt.paths.get("pon"), germline=rt.path("germline_sites"), orientation=orientation,
                          combined_downsampling=combined_downsampling, single_precision=single_precision,
                          wgs_tile_size=tile_size)
            if device == "cuda-fp32":
                run = partial(run_cuda_shard, run)
            if shard_pool is None:
                run()
            else:
                shard_pool.submit(run).result()
            return
        pon = ["--panel-of-normals", rt.path("pon")] if "pon" in rt.paths else []
        gatk("Mutect2", "-R", fasta, "-I", tumor, "-tumor", tumor_sample, "-I", normal, "-normal",
             normal_sample, "--germline-resource", rt.path("germline_sites"), *pon, "-L", shard,
             "--native-pair-hmm-threads", rt.threads, "--f1r2-tar-gz", orientation, "-O", raw, cwd=directory)

    shards = intervals(regions)
    for shard in shards:
        directory = work / shard.name
        raw, model = directory / "raw.vcf.gz", directory / "orientation.tar.gz"
        stats = Path(str(raw) + ".stats")
        raw_slices.append((raw, model, stats))
        audit = (tuple(directory / "activity" / name for name in ("activity.tsv", "active-regions.bed", "callable.tsv"))
                 if audit_activity else ())
        steps[shard.name] = ArtifactTask((), (*indexed(raw), model, stats, *audit),
                                         partial(call, shard, raw, model, stats, directory))

    def gather() -> None:
        raw, orientation, stats = zip(*raw_slices, strict=True)
        combined = work / "merged.vcf.gz"
        priors = work / "orientations.tar.gz"
        merge_shards(raw, combined)
        combined_stats = Path(str(combined) + ".stats")
        merge_callable_stats(stats, combined_stats)
        write_orientation_priors(orientation, priors)
        pileups = [work / f"{role}.table" for role in ("tumor", "normal")]
        for bam, table in zip((tumor, normal), pileups, strict=True):
            write_pileup_summaries(bam, common_sites, region_list, table, executor=shard_pool)
        contamination = work / "contamination.table"
        write_contamination(pileups[0], pileups[1], contamination)
        once = work / "filtered.vcf.gz"
        if python_engine:
            filter_somatic_calls(combined, fasta, combined_stats, once, tumor_sample, normal_sample,
                                 contamination=contamination, orientation=priors, report=work / "filter-model.json")
        else:
            gatk("FilterMutectCalls", "-R", fasta, "-V", combined, "--contamination-table", contamination,
                 "--ob-priors", priors, "-O", once, cwd=work)
        select_supported_variants(once, tumor_sample, int(rt.options.get("min_ad", 5)), output, gatk_format=python_engine)

    report = (work / "filter-model.json", *indexed(work / "merged.vcf.gz"),
              work / "merged.vcf.gz.stats", work / "orientations.tar.gz", work / "contamination.table",
              work / "tumor.table", work / "normal.table", *indexed(work / "filtered.vcf.gz"),
              work / "filtered.vcf.gz.filteringStats.tsv") if python_engine else ()
    steps["gather"] = ArtifactTask(tuple(steps), (*indexed(output), *report), gather)
    resources = (fasta, common_sites, rt.path("germline_sites"), region_list)
    if "pon" in rt.paths:
        resources = (*resources, rt.path("pon"))
    python_sources = ("mutect_shards", "mutect_activity", "mutect_wgs", "germline_activity", "mutect_orientation_counts",
                      "mutect_orientation_traversal", "mutect_read_clip",
                      "mutect_genotyping_region", "local_assembly",
                      "germline_seqgraph", "germline_pair_hmm", "germline_pair_hmm_vector", "mutect_downsample",
                      "mutect_projection", "java_random",
                      "dangling_branches", "haplotype_alignment", "pair_hmm", "somatic_region", "somatic_likelihoods",
                      "somatic_vcf", "mutect_filter", "mutect_clustering", "mutect_hard_filters",
                      "mutect_filter_threshold", "mutect_probabilities", "mutect_germline", "mutect_evidence",
                      "contamination", "read_orientation", "vcf_shards")
    if device == "cuda-fp32":
        python_sources += ("pair_hmm_batch", "pair_hmm_cuda", "pair_hmm_kernel")
    options = {"case": case, "min_ad": rt.options.get("min_ad", 5), "threads": rt.threads, "engine": engine,
               "python_contamination": 1, "python_vcf_merge": 1, "python_orientation_model": 1}
    if audit_activity:
        options["mutect_activity_audit"] = file_stamp(Path(__file__).with_name("mutect_activity.py"))
    if python_engine:
        options["sources"] = {name: file_stamp(Path(__file__).with_name(f"{name}.py")) for name in python_sources}
        options["combined_downsampling"] = combined_downsampling
        options["single_precision"] = single_precision
        options["pairhmm_device"] = device
        if device == "cuda-fp32":
            options["pairhmm_sha256"] = {
                name: sha256(Path(__file__).with_name(f"{name}.py").read_bytes()).hexdigest()
                for name in ("pair_hmm_batch", "pair_hmm_cuda", "pair_hmm_kernel")
            }
        options["wgs_tile_size"] = tile_size
    with shard_pool if shard_pool is not None else nullcontext():
        execute_artifacts(steps, work / "execution.json", workers=workers, refresh_inputs=True, identity={
            "inputs": {str(p): file_stamp(p) for p in (tumor, normal, *shards, *resources)},
            "options": options,
        })


def manta(rt: Runtime, tumor: Path, normal: Path, regions: Path, wes: bool, work: Path) -> None:
    config_run_directory(rt, "manta", "configManta.py", tumor, normal, regions, wes, work)


def manta_paired_wes(rt: Runtime, tumor: Path, normal: Path, regions: Path, work: Path) -> None:
    manta_native(rt, tumor, normal, regions, work, wes=True, paired_samples=(True, True))


def _manta_targets(rt: Runtime, regions: Path, wes: bool) -> Path | None:
    return rt.paths.get("manta_call_regions", regions / "regions.bed.gz" if wes else None)


def manta_native(rt: Runtime, tumor: Path, normal: Path, regions: Path, work: Path, *, wes: bool, paired_samples) -> None:
    call_manta(rt.path("fasta"), normal, tumor, _manta_targets(rt, regions, wes), work / "results/variants",
               workers=rt.options.get("variant_shard_workers", 1), exome=wes, paired_samples=paired_samples)


def manta_small_indels(rt: Runtime, tumor: Path, normal: Path, regions: Path, output: Path, *,
                       wes=True, paired_samples=(True, True)) -> None:
    write_candidate_variants(rt.path("fasta"), normal, tumor, _manta_targets(rt, regions, wes), output,
                             workers=rt.options.get("variant_shard_workers", 1), exome=wes, paired_samples=paired_samples,
                             small_only=True)


def manta_candidates(rt: Runtime, tumor: Path, normal: Path, regions: Path, work: Path, *,
                     wes=True, paired_samples=(True, True)) -> None:
    variants = work / "results/variants"
    generate_manta_candidates(rt.path("fasta"), normal, tumor, _manta_targets(rt, regions, wes),
                              variants / "candidateSV.vcf.gz", variants / "candidateSmallIndels.vcf.gz",
                              workers=rt.options.get("variant_shard_workers", 1), exome=wes, paired_samples=paired_samples)


def config_run_directory(rt: Runtime, group: str, config: str, tumor: Path, normal: Path, regions: Path, wes: bool,
                         work: Path, *extra) -> None:
    # The tools keep their own resumable state. Use a fresh configuration run
    # for a rebuilt Python artifact so stale outputs cannot pass validation.
    if work.exists():
        from shutil import rmtree
        rmtree(work)
    work.parent.mkdir(parents=True, exist_ok=True)
    exome = ["--callRegions", regions / "regions.bed.gz", "--exome"] if wes else []
    rt.run(group, config, "--tumorBam", tumor, "--normalBam", normal, "--referenceFasta", rt.path("fasta"),
           "--runDir", work, *exome, *extra, cwd=work.parent)
    rt.run(group, work / "runWorkflow.py", "-m", "local", "-j", rt.threads, cwd=work)


def _strelka_segments(fasta: Path, bed: Path | None):
    import pysam

    with (pysam.FastaFile(str(fasta)) as reference,
          (pysam.TabixFile(str(bed)) if bed is not None else nullcontext()) as targets):
        contigs = targets.contigs if targets is not None else reference.references
        for chrom in contigs:
            length = reference.get_reference_length(chrom)
            if not length:
                continue
            count = (length + 11_999_999) // 12_000_000
            width, remainder = divmod(length, count)
            start = 0
            for index in range(count):
                end = start + width + (index < remainder)
                if targets is None or next(targets.fetch(chrom, start, end), None) is not None:
                    yield chrom, index, start, end
                start = end


def _strelka_longest_first(segments, bed):
    """Schedule shards by the union of callable BED bases they cover."""
    import pysam

    with pysam.TabixFile(str(bed)) as targets:
        def covered_bases(segment):
            chrom, _, start, end = segment
            covered, covered_until = 0, start
            for row in targets.fetch(chrom, start, end, parser=pysam.asTuple()):
                left = max(covered_until, int(row[1]))
                right = min(end, int(row[2]))
                if left < right:
                    covered += right - left
                    covered_until = right
            return covered

        return sorted(segments, key=covered_bases, reverse=True)


def _strelka_depth_for_chromosome(normal, chrom):
    import pysam

    with pysam.AlignmentFile(normal, require_index=True) as source:
        return chromosome_depth(source, chrom)


def _call_strelka_segment(normal, tumor, fasta, bed, work, snv_model, indel_model, manta_vcf, segment, depth, block=None):
    chrom, index, start, end = segment
    directory = work / f"{chrom}_{index:04d}"
    snvs, indels = (directory / name for name in ("somatic.snvs.vcf.gz", "somatic.indels.vcf.gz"))
    result = call_strelka_shard(normal, tumor, fasta, bed, chrom, start, end, snvs, indels, snv_model=snv_model,
                                indel_model=indel_model, manta_vcf=manta_vcf, chromosome_depth=depth,
                                **({"block": block} if block is not None else {}))
    if block is not None:
        return result
    return snvs, indels


def _wes_strelka_schedule(pool, run, scheduled, bed, fasta, work, workers):
    # Share the existing pool. Keep one result pair per original segment.
    batches = {}
    for rank, segment in enumerate(scheduled):
        chrom, index, start, end = segment
        batches[segment] = (shard_blocks(bed, chrom, start, end, workers)
                            if rank < workers else (None,))
    jobs = [(segment, block) for segment, groups in batches.items() for block in groups]
    futures = [pool.submit(run, segment, None, block) for segment, block in jobs]
    results = iter(futures)
    completed = {}
    for segment, groups in batches.items():
        if groups == (None,):
            completed[segment] = next(results).result()
            continue
        parts = [next(results).result() for _ in groups]
        chrom, index, _, _ = segment
        directory = work / f"{chrom}_{index:04d}"
        paths = directory / "somatic.snvs.vcf.gz", directory / "somatic.indels.vcf.gz"
        publish_blocks(fasta, *paths, parts)
        completed[segment] = paths
    return completed


def strelka(rt: Runtime, case: str, tumor: Path, normal: Path, regions: Path, wes: bool, manta_work: Path | None,
            output: Path, work: Path) -> None:
    engine = rt.options.get("strelka_engine", "python")
    if engine not in ("strelka", "python"):
        raise ValueError(f"Unknown Strelka engine: {engine}")
    manta_vcf = manta_work / "results/variants/candidateSmallIndels.vcf.gz" if manta_work else None
    fasta = rt.path("fasta")
    dictionary = fasta.with_suffix(".dict")
    raw = work / "combined.vcf.gz"
    if engine == "python":
        models = (EVSModel.load(rt.path("strelka_snv_evs"), "SNV"),
                  EVSModel.load(rt.path("strelka_indel_evs"), "INDEL"))
        bed = regions / "regions.bed.gz" if wes else None
        segments = tuple(_strelka_segments(fasta, bed))
        if not segments:
            raise ValueError("The Strelka reference and targets contain no callable regions")
        run = partial(_call_strelka_segment, normal, tumor, fasta, bed, work, *models, manta_vcf)
        workers = min(rt.options.get("variant_shard_workers", 1), len(segments))
        with (ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"))
              if workers > 1 else nullcontext()) as pool:
            submit = pool.map if pool is not None else map
            depths = {}
            if not wes:
                contigs = tuple(dict.fromkeys(segment[0] for segment in segments))
                depth_jobs = submit(partial(_strelka_depth_for_chromosome, normal), contigs)
                depths = dict(zip(contigs, depth_jobs, strict=True))
            scheduled = segments
            if pool is not None:
                scheduled = (_strelka_longest_first(segments, bed) if bed is not None
                             else sorted(segments, key=lambda segment: segment[3] - segment[2], reverse=True))
            if pool is not None and bed is not None and wes:
                completed = _wes_strelka_schedule(pool, run, scheduled, bed, fasta, work, workers)
            else:
                shard_depths = (depths.get(segment[0]) for segment in scheduled)
                completed = dict(zip(scheduled, submit(run, scheduled, shard_depths), strict=True))
        results = (completed[segment] for segment in segments)
        products = []
        for chrom, shard_group in groupby(zip(segments, results, strict=True), key=lambda item: item[0][0]):
            merged = work / f"{chrom}.vcf.gz"
            merge_shards(tuple(path for _, pair in shard_group for path in pair), merged, dictionary)
            products.append(merged)
    else:
        extra = ["--indelCandidates", manta_vcf] if manta_vcf is not None else []
        workflow = work / "strelka"
        config_run_directory(rt, "strelka", "configureStrelkaSomaticWorkflow.py", tumor, normal, regions, wes, workflow,
                             *extra)
        variants = workflow / "results/variants"
        products = [variants / "somatic.snvs.vcf.gz", variants / "somatic.indels.vcf.gz"]
    merge_shards(products, raw, dictionary)
    rename_somatic_samples(raw, output, case, filtered=True,
                           format_record=format_strelka_record if engine == "python" else None)


def _scan_varscan_shard(rt: Runtime, work: Path, normal: Path, tumor: Path, pileup_backend: str,
                       shard: Path) -> dict[str, Path]:
    fasta = rt.path("fasta")
    directory = work / shard.name
    directory.mkdir(parents=True, exist_ok=True)
    bed, pileup, prefix = (directory / name for name in ("regions.bed", "pileup.txt", "somatic"))
    with shard.open() as source, bed.open("w") as target:
        for line in source:
            if not line.startswith("@"):
                chrom, start, end, *_ = line.split("\t")
                target.write(f"{chrom}\t{int(start) - 1}\t{end}\n")
    if pileup_backend == "python":
        settings = SomaticParameters()
        fields = mpileup_fields((normal, tumor), fasta, bed=bed, min_mapq=1,
                                minimum_alt_observations=settings.minimum_reads)
        with closing(fields):
            call_somatic_pileup(fields, prefix, settings)
    else:
        try:
            rt.run("dna", "samtools", "mpileup", "-q", 1, "-f", fasta, "-l", bed, normal, tumor,
                   cwd=directory, output=pileup)
            call_somatic(pileup, prefix)
        finally:
            pileup.unlink(missing_ok=True)
    products = {}
    for kind in ("snp", "indel"):
        source, clean = (directory / name for name in (f"somatic.{kind}.vcf", f"{kind}.vcf"))
        with source.open() as stream, clean.open("w") as target:
            for line in stream:
                if line.startswith("#") or set(line.split("\t", 4)[3]) & set("ACGT"):
                    target.write(line)
        products[kind] = clean
    return products


def varscan(rt: Runtime, case: str, tumor: Path, normal: Path, regions: Path, output: Path, work: Path) -> None:
    filter_engine = rt.options.get("varscan_fpfilter_engine", "python")
    pileup_backend = pileup_engine(rt.options, "varscan", default="python")
    if filter_engine not in ("python", "varscan"):
        raise ValueError(f"Unknown VarScan fpfilter engine: {filter_engine}")
    scan = partial(_scan_varscan_shard, rt, work, normal, tumor, pileup_backend)
    workers = rt.options.get("variant_shard_workers", 1)
    if pileup_backend == "python" and workers > 1:
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
            shards = list(pool.map(scan, intervals(regions)))
    else:
        shards = run_shards(rt, regions, scan)
    finish_varscan(rt, case, tumor, shards, output, work)


def finish_varscan(rt: Runtime, case: str, tumor: Path, shards: list[dict[str, Path]],
                   output: Path, work: Path) -> None:
    """Gather the called shards and apply the VarScan confidence and artifact filters."""
    filter_engine = rt.options.get("varscan_fpfilter_engine", "python")
    if filter_engine not in ("python", "varscan"):
        raise ValueError(f"Unknown VarScan fpfilter engine: {filter_engine}")
    fasta = rt.path("fasta")
    filtered = []
    for kind in ("snp", "indel"):
        merged = work / f"merged.{kind}.vcf"
        merge_shards([shard[kind] for shard in shards], merged, fasta.with_suffix(".dict"), gatk_format=True)
        high = process_somatic(merged, gatk_gathered=True)
        locations, readcounts, selected = (work / f"{kind}.{ext}" for ext in ("positions", "readcounts", "filtered.vcf"))

        def sites():
            with high.open() as source, locations.open("w") as target:
                for line in source:
                    if not line.startswith("#"):
                        chrom, pos, _, _, alt, *_ = line.split("\t")
                        start, end = int(pos), int(pos) + len(alt) - 1
                        target.write(f"{chrom}\t{start}\t{end}\n")
                        yield chrom, start, end

        write_readcounts(tumor, fasta, sites(), readcounts, min_mapq=10)
        if filter_engine == "python":
            filter_artifacts(high, readcounts, selected)
        else:
            rt.run("dna", "varscan", f"-Xmx{min(rt.memory, 16)}G", "fpfilter",
                   high, readcounts, "--output-file", selected, cwd=work)
        packed = work / (selected.name + ".gz")
        pack_vcf(selected, packed)
        filtered.append(packed)
    combined = work / "combined.vcf.gz"
    merge_shards(filtered, combined, fasta.with_suffix(".dict"))
    rename_somatic_samples(combined, output, case, filtered=False, sort_info=True)


def mutect1(rt: Runtime, case: str, tumor: Path, normal: Path, regions: Path, output: Path, work: Path) -> None:
    engine = rt.options.get("mutect1_engine", "python")
    fasta = rt.path("fasta")
    work.mkdir(parents=True, exist_ok=True)
    if engine == "python":
        from .mutect1_native import ReadFilters, call_mutect1_shard

        metadata = regions / "reference.json"
        resources = json.loads(metadata.read_text()).get("bqsr_known_sites", ()) if metadata.is_file() else ()
        known = Path(resources[0]) if resources else stage_known_sites((rt.path("dbsnp"),), work / "dbsnp")[0]
        cosmic = rt.paths.get("cosmic")
        if cosmic is not None:
            cosmic = stage_known_sites((cosmic,), work / "cosmic")[0]
        panel = rt.paths.get("mutect1_panel_of_normals")
        if panel is not None:
            panel = stage_known_sites((panel,), work / "panel")[0]
        lod = float(rt.options.get("mutect1_tumor_lod", 6.3))
        initial_lod = float(rt.options.get("mutect1_initial_tumor_lod", min(lod, 4.0)))
        read_filters = ReadFilters(**rt.options.get("mutect1_read_filters", {}))

        def call(shard):
            raw = work / f"{shard.stem}.raw.vcf.gz"
            call_mutect1_shard(tumor, normal, fasta, shard, known, cosmic, case, raw,
                               contamination=float(rt.options.get("mutect1_contamination", 0.02)),
                               tumor_lod=lod, initial_lod=initial_lod, panel=panel,
                               stats=work / f"{shard.stem}.stats.txt", filters=read_filters)
            return raw

    elif engine == "mutect1":
        cosmic_args = ["--cosmic", rt.path("cosmic")] if "cosmic" in rt.paths else []

        def call(shard):
            raw = work / f"{shard.stem}.raw.vcf.gz"
            rt.run("mutect1", rt.options.get("java7", "java"), f"-Xmx{min(rt.memory, 16)}G", "-jar",
                   rt.path("mutect1"), "--analysis_type", "MuTect", "--reference_sequence", fasta, *cosmic_args,
                   "--dbsnp", rt.path("dbsnp"), "-L", shard, "--input_file:normal", normal, "--input_file:tumor", tumor,
                   "--out", work / f"{shard.stem}.stats.txt", "--vcf", raw, cwd=work)
            return raw

    else:
        raise ValueError(f"Unknown MuTect1 engine: {engine}")
    calls = run_shards(rt, regions, call) if engine == "python" else [call(shard) for shard in intervals(regions)]
    merged = work / "mutect1_raw.vcf.gz"
    merge_shards(calls, merged)
    minimum = int(rt.options.get("min_ad", 5))
    select_supported_variants(merged, f"{case}_tumor", minimum, output, gatk_format=True)


def consensus(rt: Runtime, case: str, primary: Path, vs: Path, st: Path, other: Path | None,
              output: Path, work: Path) -> None:
    work.mkdir(parents=True, exist_ok=True)
    confirmed = work / "consensus.vcf"
    calls = {"M2": primary, "VS": vs, "ST": st}
    if other is not None:
        calls = {"M2": primary, "M1": other, "VS": vs, "ST": st}
    primary_name = rt.options.get("primary_caller", "M2")
    if primary_name not in calls:
        raise ValueError(f"Primary caller is not configured: {primary_name}")
    main = calls.pop(primary_name)
    write_somatic_consensus(main, primary_name, calls, f"{case}_normal", confirmed, work / "single.vcf")
    pack_vcf(confirmed, output)


def germline_raw_shards(rt: Runtime, normal: Path, regions: Path, work: Path) -> list[Path]:
    """Run the deterministic Python caller on each interval shard before scoring."""
    metadata = regions / "reference.json"
    known_sites = json.loads(metadata.read_text()).get("bqsr_known_sites", ()) if metadata.is_file() else ()
    dbsnp = Path(known_sites[0]) if known_sites else stage_known_sites((rt.path("dbsnp"),), work / "references")[0]
    shards = intervals(regions)
    outputs = [work / shard.name / "raw.vcf.gz" for shard in shards]
    region_workers = rt.options.get("haplotype_region_workers", 1)
    call = partial(call_germline_shard, normal, rt.path("fasta"), dbsnp=dbsnp, workers=region_workers)
    device = rt.options.get("germline_pairhmm_device", "cpu")
    if device not in ("cpu", "cuda-fp32"):
        raise ValueError("Expected cpu or cuda-fp32 for germline_pairhmm_device")
    if device == "cuda-fp32":
        if region_workers != 1:
            raise ValueError("CUDA PairHMM requires one region worker per Germline shard")
        call = partial(run_cuda_shard, call)
    workers = rt.options.get("variant_shard_workers", 1)
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
            list(pool.map(call, shards, outputs))
    else:
        for shard, raw in zip(shards, outputs, strict=True):
            call(shard, raw)
    return outputs


def _score_groups(paths, workers):
    """Balance model lifetimes independently of input order and without consulting any results."""
    if type(workers) is not int or workers < 1:
        raise ValueError("nvscore_shard_workers must be a positive integer")
    groups = [[] for _ in range(workers)]
    loads = [0] * workers
    for path in sorted(paths, key=lambda p: -p.stat().st_size):
        index = min(range(workers), key=loads.__getitem__)
        groups[index].append(path)
        loads[index] += path.stat().st_size
    return [group for group in groups if group]


def _resident_nvscore(rt: Runtime, normal: Path, raw_shards: list[Path]) -> list[tuple[Path, bool]]:
    """One CLI call per worker, followed by publication in original interval order."""
    from pysam import VariantFile

    def python_scores(paths):
        first, *rest = paths
        extras = [arg for other in rest for arg in ("--shard", other, other.parent / "cnn.vcf.gz")]
        runtime_group = "nvscore" if "nvscore" in rt.prefixes else "dna"
        rt.python(runtime_group, "nvscore", normal, rt.path("fasta"), first, first.parent / "cnn.vcf.gz",
                  rt.path("nvscore_weights"), "--batch-size", rt.options.get("nvscore_batch_size", 128),
                  "--threads", rt.options.get("nvscore_threads", 16),
                  "--device", rt.options.get("nvscore_device", "cpu"), *extras, cwd=first.parent)

    workers = rt.options.get("nvscore_shard_workers", 2)
    ready = []
    reports = []
    for raw in raw_shards:
        with VariantFile(str(raw)) as stream:
            if next(stream, None) is None:
                reports.append((raw, False))
                continue
        ready.append(raw)
        reports.append((raw.parent / "cnn.vcf.gz", True))
    groups = _score_groups(ready, workers)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(python_scores, groups))
    return reports


def _finish_germline(rt: Runtime, reports: list[tuple[Path, bool]], output: Path, work: Path) -> None:
    from pysam import tabix_index

    calls = [path for path, scored in reports if scored]
    if not calls:
        copyfile(reports[-1][0], output)
        tabix_index(str(output), preset="vcf", force=True)
        return
    merged = work / "scored.vcf.gz"
    merge_shards(calls, merged, gatk_format=True)
    filter_tranches(merged, (rt.path("hc_snps"), rt.path("hapmap"), rt.path("mills")), output,
                    key="CNN_2D", snp=(99.95,), indel=(99.4,))


def germline(rt: Runtime, normal: Path, regions: Path, output: Path, work: Path) -> None:
    from pysam import VariantFile, tabix_index

    gatk = partial(rt.run, "dna", "gatk")
    score_engine = rt.options.get("nvscore_engine", "python" if "nvscore_weights" in rt.paths else "gatk")
    if score_engine not in {"gatk", "python"}:
        raise ValueError(f"Unknown NVScoreVariants engine: {score_engine}")

    def score(raw: Path) -> tuple[Path, bool]:
        directory = raw.parent
        scored = directory / "cnn.vcf.gz"
        with VariantFile(str(raw)) as stream:
            has_variants = next(stream, None) is not None
        if not has_variants:
            # NVScoreVariants raises StopIteration when a shard has no records.
            return raw, False
        batch = rt.options.get("nvscore_batch_size", 128)
        if score_engine == "python":
            runtime_group = "nvscore" if "nvscore" in rt.prefixes else "dna"
            rt.python(runtime_group, "nvscore", normal, rt.path("fasta"), raw, scored, rt.path("nvscore_weights"),
                      "--batch-size", batch, "--threads", rt.options.get("nvscore_threads", 16),
                      "--device", rt.options.get("nvscore_device", "cpu"), cwd=directory)
        else:
            gatk("NVScoreVariants", "-R", rt.path("fasta"), "-I", normal, "-V", raw, "-tensor-type", "read_tensor",
                 "--batch-size", batch, "-O", scored, cwd=directory)
            tabix_index(str(scored), preset="vcf", force=True)
        return scored, True

    def call(shard: Path) -> Path:
        directory = work / shard.name
        raw = directory / "raw.vcf.gz"
        gatk("HaplotypeCaller", "-R", rt.path("fasta"), "-I", normal, "-L", shard, "--native-pair-hmm-threads",
             rt.threads, "--dbsnp", rt.path("dbsnp"), "-O", raw, cwd=directory)
        return raw

    engine = rt.options.get("haplotype_engine", "python")
    if engine == "python":
        raw_shards = germline_raw_shards(rt, normal, regions, work)
    elif engine == "gatk" and score_engine == "python":
        raw_shards = run_shards(rt, regions, call)
    else:
        if engine != "gatk":
            raise ValueError(f"Unknown HaplotypeCaller engine: {engine}")
        raw_shards = None
    if raw_shards is None:
        reports = run_shards(rt, regions, lambda shard: score(call(shard)))
    elif score_engine == "python" and rt.options.get("nvscore_reuse_model", False):
        reports = _resident_nvscore(rt, normal, raw_shards)
    else:
        option, default = ("nvscore_shard_workers", 2) if score_engine == "python" else ("variant_shard_workers", 1)
        with ThreadPoolExecutor(max_workers=rt.options.get(option, default)) as pool:
            reports = list(pool.map(score, raw_shards))
    _finish_germline(rt, reports, output, work)


def vep_release(rt: Runtime):
    from .vep_cache import release_root

    root = rt.paths.get("vep_cache")
    return release_root(root) if root is not None else None


def _vep_region_metadata(rt, source):
    from .vep_cache import load_region_cache

    root = vep_release(rt)
    if "vep_pick_cache" in rt.paths or root is None:
        return None
    metadata, _ = load_region_cache(root, source, perl=rt.options.get("vep_storable_perl", "perl"))
    return metadata


def _vep_gtf(rt, metadata):
    gtf = rt.paths.get("vep_gtf") or rt.paths.get("gtf")
    if gtf is not None and gtf.is_file():
        return gtf
    if metadata is not None and "vep_gtf" not in rt.paths:
        return None
    raise ValueError("VEP transcript annotation needs a readable GTF or original transcript cache")


def annotate(rt: Runtime, case: str, source: Path, destination: Path, work: Path, *, pick: bool,
             protein_fasta: tuple[Path, Path] | None = None) -> None:
    name = destination.name.removesuffix(".gz")
    plain = work / name
    annotator = rt.options.get("vep_engine", "python")
    if annotator == "python":
        workers = rt.threads if source.stat().st_size >= (1 << 20) else 1
        metadata = _vep_region_metadata(rt, source)
        annotate_small_variants(source, _vep_gtf(rt, metadata), rt.path("vep_fasta"), plain,
                                pick=pick, pick_cache=rt.paths.get("vep_pick_cache"), workers=workers,
                                protein_fasta=protein_fasta, release_metadata=metadata)
        pack_vcf(plain, destination)
        return
    if annotator != "vep":
        raise ValueError(f"Unknown variant annotation engine: {annotator}")
    engine = rt.options.get("vep_protein_engine", "vep")
    if pick and engine not in ("python", "vep"):
        raise ValueError(f"Unknown VEP protein engine: {engine}")
    python_proteins = pick and engine == "python"
    raw = work / f"without-proteins-{name}" if python_proteins else plain
    flags = ["--pick"] if pick else []
    if pick and not python_proteins:
        flags.extend(("--plugin", "Frameshift", "--plugin", "Wildtype"))
    rt.run("vep", "vep", "-i", source, "-o", raw, "--fork", rt.threads, "--force_overwrite", "--species", "homo_sapiens",
           "--assembly", "GRCh38", "--offline", "--cache", "--cache_version", "113", "--dir", rt.path("vep_cache"),
           "--dir_cache", rt.path("vep_cache"), "--fasta", rt.path("vep_fasta"), "--hgvs", *flags, "--symbol", "--terms", "SO",
           "--gene_version", "--transcript_version", "--tsl", "--format", "vcf", "--vcf", cwd=work)
    if python_proteins:
        write_vep_proteins(raw, rt.paths.get("vep_gtf", rt.path("gtf")), rt.path("vep_fasta"), plain)
    pack_vcf(plain, destination)


def annotate_tab(rt: Runtime, source: Path, destination: Path, work: Path, *, annotated: bool = False) -> None:
    from .vep_cache import annotated_transcripts, has_variant_layout, load_region_cache
    from .vep_tab import write_transcript_table

    if not annotated:
        vcf = work / "transcripts.vcf"
        workers = rt.threads if source.stat().st_size >= (1 << 20) else 1
        metadata = _vep_region_metadata(rt, source)
        annotate_small_variants(source, _vep_gtf(rt, metadata), rt.path("vep_fasta"), vcf,
                                pick=False, pick_cache=rt.paths.get("vep_pick_cache"), workers=workers,
                                release_metadata=metadata)
        source = vcf
    release = vep_release(rt)
    table_metadata, regulatory = rt.paths.get("vep_tab_metadata"), rt.paths.get("vep_tab_regulatory")
    decoded = None
    if release is not None and (table_metadata is None or regulatory is None):
        transcript = table_metadata is None
        want_regulatory = regulatory is None
        metadata, intervals = load_region_cache(
            release, source, transcript=transcript, regulatory=want_regulatory,
            selected=annotated_transcripts(source) if transcript else None, predictions=transcript,
            perl=rt.options.get("vep_storable_perl", "perl"))
        if transcript:
            decoded = metadata
        if want_regulatory:
            regulatory = intervals
    known = rt.paths.get("vep_tab_known_variants")
    if known is None and release is not None and has_variant_layout(release):
        known = release
    write_transcript_table(source, destination, table_metadata, known_variants=known, regulatory=regulatory,
                           release_metadata=decoded)


def phase(rt: Runtime, case: str, source: Path, inherited: Path, tumor: Path, regions: Path,
          output: Path, work: Path) -> None:
    combined, vep = (work / name for name in ("combined.vcf.gz", "combined_vep.vcf.gz"))
    rt.python("dna", "dna_steps", "prepare-phasing-input", "--memory", rt.memory, "--threads", rt.threads,
              "--tmp", work / "tmp", "--sample", case, "--somatic", source, "--germline", inherited,
              "--phasing-input-engine", rt.options.get("phasing_input_engine", "python"),
              "--reference", rt.path("fasta"), "--output", combined, cwd=work)
    annotate(rt, case, combined, vep, work, pick=True)
    jar = rt.options.get("gatk3_jar", rt.paths.get("gatk3"))
    engine = rt.options.get("read_phasing_engine", "python")
    if engine not in ("python", "gatk3"):
        raise ValueError(f"Unknown read phasing engine: {engine}")
    if engine == "gatk3" and jar is None:
        raise ValueError("Provide a GATK 3 JAR when selecting its read phasing engine")

    workers = rt.options.get("variant_shard_workers", 1)
    if engine == "python" and workers > 1:
        shards = intervals(regions)
        paths = [work / f"{shard.stem}.vcf.gz" for shard in shards]
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
            list(pool.map(partial(write_read_phasing, vep, tumor), shards, paths))
        merge_shards(paths, output)
        return

    def phase_shard(shard: Path) -> Path:
        path = work / f"{shard.stem}.vcf.gz"
        if engine == "python":
            write_read_phasing(vep, tumor, shard, path)
        else:
            rt.run("gatk3", "java", f"-Xmx{min(rt.memory, 16)}G", "-jar", jar, "-T", "ReadBackedPhasing",
                   "-R", rt.path("fasta"), "-I", tumor, "-V", vep, "-L", shard, "-o", path, cwd=work / shard.name)
        return path

    merge_shards(run_shards(rt, regions, phase_shard), output)


def _realign_python_shard(bam: Path, fasta: Path, known: tuple[Path, Path], work: Path,
                          threads: int, memory: str, coordinate_engine: str, shard: Path) -> Path:
    targets = work / f"{shard.stem}.targets.list"
    product = work / f"{shard.stem}.bam"
    write_realignment_targets(bam, shard, known[::-1], targets)
    write_realigned_bam(bam, fasta, shard, targets, known, product, threads=threads, memory=memory,
                        coordinate_engine=coordinate_engine)
    return product


def realign(rt: Runtime, bam: Path, regions: Path, output: Path, work: Path) -> None:
    jar = rt.options.get("gatk3_jar", rt.paths.get("gatk3"))
    gatk3 = partial(rt.run, "gatk3", "java", f"-Xmx{min(rt.memory, 16)}G", "-jar", jar)
    backend = rt.options.get("realignment_engine", "python")
    if backend not in ("python", "gatk3"):
        raise ValueError(f"Unknown realignment engine: {backend}")
    target_engine = rt.options.get("realignment_targets_engine", backend)
    coordinate_engine = rt.options.get("coordinate_order_engine", "python")
    if target_engine not in ("python", "gatk3"):
        raise ValueError(f"Unknown realignment target engine: {target_engine}")
    if coordinate_engine not in ("python", "samtools"):
        raise ValueError(f"Unknown coordinate ordering engine: {coordinate_engine}")
    if "python" in (backend, target_engine):
        sites = json.loads((regions / "reference.json").read_text())["bqsr_known_sites"]
        _, known_indels, mills = map(Path, sites)
    if "gatk3" in (backend, target_engine) and jar is None:
        raise ValueError("Provide a GATK 3 JAR when selecting its realignment engine")

    if backend == target_engine == "python":
        shards = intervals(regions)
        workers = min(rt.options.get("variant_shard_workers", 1), len(shards))
        if workers < 1:
            raise ValueError("variant_shard_workers must be positive")
        threads = min(4, max(rt.threads // workers, 1))
        memory = f"{max((rt.memory - 4) // (workers * threads), 1)}G"
        run = partial(_realign_python_shard, bam, rt.path("fasta"), (known_indels, mills), work, threads, memory,
                      coordinate_engine)
        work.mkdir(parents=True, exist_ok=True)
        if workers == 1:
            products = [run(shard) for shard in shards]
        else:
            with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
                products = list(pool.map(run, shards))
        from .realign_gather import gather_realigned

        gather_realigned(Namespace(threads=rt.threads, memory=rt.memory, tmp=work / "tmp",
                                   output=output, inputs=[str(path) for path in products],
                                   coordinate_order_engine=coordinate_engine))
        return

    def realign_shard(shard: Path) -> Path:
        target = work / f"{shard.stem}.targets.list"
        product = work / f"{shard.stem}.bam"
        common = ("-R", rt.path("fasta"), "-L", shard, "-I", bam)
        if target_engine == "python":
            write_realignment_targets(bam, shard, (mills, known_indels), target)
        else:
            gatk3("-T", "RealignerTargetCreator", *common, "--known", rt.path("mills"), "--known", rt.path("known_indels"),
                  "-o", target, "-nt", rt.threads, cwd=work / shard.name)
        if backend == "python":
            threads = min(rt.threads, 4)
            write_realigned_bam(bam, rt.path("fasta"), shard, target, (known_indels, mills), product,
                                threads=threads, memory=f"{max((rt.memory - 4) // threads, 1)}G",
                                coordinate_engine=coordinate_engine)
        else:
            gatk3("-T", "IndelRealigner", *common, "-targetIntervals", target, "-known", rt.path("known_indels"),
                  "-known", rt.path("mills"), "-o", product, cwd=work / shard.name)
        return product

    products = run_shards(rt, regions, realign_shard)
    if backend == "python":
        gather_recalibrated_bams(Namespace(threads=rt.threads, memory=rt.memory, tmp=work / "tmp",
                                           output=output, inputs=[str(path) for path in products],
                                           coordinate_order_engine=coordinate_engine))
    else:
        rt.python("dna", "dna_steps", "gather-recalibrated-bams", "--threads", rt.threads, "--memory", rt.memory,
                  "--tmp", work / "tmp", "--max-records", 4194304, "--output", output, "--inputs", *products, cwd=work)
