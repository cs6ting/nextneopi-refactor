"""HLA, purity, RNA evidence and final candidate reporting."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack, closing
import json
import math
from multiprocessing import get_context
import os
from pathlib import Path
from shutil import copyfile, copyfileobj, which
from tempfile import TemporaryDirectory
import time

from . import mixcr_reference_run as licensed
from .aggregate_candidates import copy_aggregate_view, write_aggregate_candidates, write_aggregate_splice
from .ascat_copy_number import write_copy_numbers
from .ascat_correction import correct_log_ratios
from .ascat_plots import write_signal_plots
from .ascat_segmentation import write_segmentation
from .ascat_signals import count_and_write_signals
from .bam_fastq import extract_mhc_fastq, write_fastq
from .ccf_input import attach_ccf, write_ccf_input
from .cis_splice import write_cis_splice
from .decision_steps import resolved_hla
from .hla_alignment import HlaPanel
from .hla_diploid import write_hla_diploid
from .hla_hd_scoring import write_hla_hd_regions
from .hla_order import configured_order
from .hla_pairing import Library
from .immune_clonotypes import write_immune_clonotypes
from .immunogenicity_tables import write_model_input, write_scored_candidates
from .mpileup import mpileup_base_counts, pileup_engine
from .native_runtime import Runtime
from .optitype_evidence import prepare_optitype_hits, read_optitype_metadata, write_optitype_genotype
from .optitype_reference import optitype_inputs
from .prediction_workflow import MHC_CLASSES, SPLICE_SUMMARY, SUMMARY, TABLES, table_paths
from .protein_evidence import attach_matches, make_queries
from .protein_search import write_reference_hits
from .rna_strand import write_strand_bam, write_strandedness
from .scientific_steps import ccf_table, choose_purity, infer_strand
from .sequenza_fit import write_sequenza_fit
from .seqz_binning import binned_rows
from .seqz_sites import partition_gc_wig, write_seqz_counts, write_seqz_sites
from .task_graph import write_status


ALGORITHMS = "NetMHCpan NetMHCpanEL MHCflurry MHCflurryEL MHCnuggetsI NetMHCIIpan NetMHCIIpanEL MHCnuggetsII BigMHC_IM DeepImmuno"


def fastq_from_bam(rt: Runtime, bam: Path, reads: tuple[Path, ...], work: Path) -> None:
    work.mkdir(parents=True, exist_ok=True)
    write_fastq(bam, reads, work, threads=rt.threads)


def select_hla_reads(mapped: Path, outputs: tuple[Path, ...]) -> int:
    """Write mapped reads in input order, retaining the required mate flags."""
    from pysam import AlignmentFile

    masks = (0,) if len(outputs) == 1 else (0x40, 0x80)
    count = 0
    with AlignmentFile(str(mapped), "rb", check_sq=False) as source, ExitStack() as files:
        targets = [files.enter_context(AlignmentFile(str(path), "wb", template=source)) for path in outputs]
        for read in source.fetch(until_eof=True):
            if read.is_unmapped:
                continue
            count += 1
            for mask, target in zip(masks, targets, strict=True):
                if (read.flag & mask) == mask:
                    target.write(read)
    return count


def optitype_coverage_path(output: Path) -> Path:
    return output.with_name(output.name.removesuffix("_result.tsv") + "_coverage_plot.pdf")


def optitype_coverage_files(output: Path) -> tuple[Path, ...]:
    return (optitype_coverage_path(output),) if output.stat().st_size else ()


def validate_optitype_engines(options: dict) -> None:
    for key in ("hla_alignment_engine", "optitype_evidence_engine"):
        if options.get(key, "python") != "python":
            raise ValueError(f"Set options.{key} to python or remove it. OptiType evidence uses the native HLA workflow.")


def optitype(rt: Runtime, reads: tuple[Path, ...], output: Path, *, rna: bool) -> None:
    validate_optitype_engines(rt.options)
    if len(reads) not in {1, 2}:
        raise ValueError("HLA typing requires one or two FASTQ files")
    metadata, frequency, fasta, prefix = optitype_inputs(rt.paths, rna=rna)
    alleles = read_optitype_metadata(metadata, frequency)
    panel = HlaPanel.from_fasta(fasta) if fasta is not None else HlaPanel.from_yara_index(prefix)
    if not any(name.partition("_")[0] in alleles for name in panel.names):
        raise ValueError(f"HLA panel {fasta or prefix} has no eligible allele IDs in {metadata}")
    length = int(rt.options.get("hla_library_length", 0))
    deviation = int(rt.options.get("hla_library_deviation", 0))
    if (length > 0) != (deviation > 0) or min(length, deviation) < 0:
        raise ValueError("Set both HLA fragment length and deviation to positive values")
    library = Library(length, deviation) if length and deviation else None
    library_blocks = [] if len(reads) == 2 and panel.yara_boundaries and library is None else None
    if len(reads) == 2 and library_blocks is None:
        library = library or panel.estimate_paired_library(*reads)
    coverage_reads = None
    if rna and library_blocks is not None and rt.paths.get("optitype_features"):
        from .hla_alignment import CoverageReads
        coverage_reads = CoverageReads()
    if len(reads) == 2 and (library is not None or library_blocks is not None):
        hits = panel.read_paired_hits(*reads, library, workers=rt.options.get("hla_alignment_workers", min(rt.threads, 6)),
                                      library_blocks=library_blocks, coverage_reads=coverage_reads)
    else:
        hits = tuple(panel.read_hits(input_file, paired=len(reads) == 2) for input_file in reads)
    evidence = prepare_optitype_hits(panel.names, hits, alleles,
                                    unpaired_weight=float(rt.options.get("optitype_unpaired_weight", 0)),
                                    use_discordant=bool(rt.options.get("optitype_use_discordant", False)))
    output.parent.mkdir(parents=True, exist_ok=True)
    coverage = optitype_coverage_path(output)
    if rna and not evidence.patterns:
        output.write_text("")
        coverage.unlink(missing_ok=True)
        return
    selected = write_optitype_genotype(evidence, alleles, output)
    if features := rt.paths.get("optitype_features"):
        from .optitype_coverage import panel_coverage, plot_allele_coverage

        profiles = panel_coverage(panel, reads, hits, selected, metadata, features, rna=rna,
                                  library=library, library_blocks=library_blocks,
                                  retained=coverage_reads.finish() if coverage_reads is not None else None)
        plot_allele_coverage(profiles, coverage)


def mhc_reads(rt: Runtime, marked: Path, extracted: tuple[Path, ...], work: Path) -> None:
    region = rt.options.get("mhc_region", "chr6:28510120-33480577")
    extract_mhc_fastq(marked, extracted, region, work, rt.threads)


def hla_hd_engine(rt: Runtime) -> str:
    return rt.resource_engine("hla_hd", "hla_hd_dictionary", "hla_hd_panel", "hla_hd")


def hla_hd(rt: Runtime, case: str, reads: tuple[Path, ...], output: Path, work: Path) -> None:
    engine = hla_hd_engine(rt)
    if engine == "python":
        dictionary = rt.paths.get("hla_hd_dictionary")
        installation = rt.paths.get("hla_hd")
        panel = rt.paths.get("hla_hd_panel")
        frequencies = rt.paths.get("hla_hd_frequencies")
        gene_split = rt.paths.get("hla_hd_gene_split")
        if dictionary is None and panel is None and installation is not None:
            dictionary = installation
        if frequencies is None and dictionary is not None and dictionary.is_dir():
            root = dictionary.parent if dictionary.name == "dictionary" else dictionary
            original_frequencies = root / "freq_data"
            if original_frequencies.is_dir():
                frequencies = original_frequencies
        if dictionary is not None:
            write_hla_hd_regions(reads, dictionary, output, gene_split=gene_split, frequencies=frequencies,
                                 min_length=int(rt.options.get("hla_hd_minimum_read_length", 50)),
                                 trim_ratio=float(rt.options.get("hla_hd_trim_ratio", 1.0)))
        elif panel is not None:
            write_hla_diploid(reads, panel, output, frequencies=frequencies)
        else:
            raise ValueError("Python HLA-HD requires a region dictionary or an explicitly configured allele panel")
        return
    if engine != "hla_hd":
        raise ValueError(f"Unknown HLA-HD engine: {engine}")
    directory = rt.path("hla_hd")
    args = reads if len(reads) == 2 else (*reads, *reads)
    with TemporaryDirectory(prefix="hlahd-", dir=output.parent) as temporary:
        rt.run("hla_hd", directory / "bin/hlahd.sh", "-t", rt.threads, "-m", 50, "-f", directory / "freq_data",
               *args, directory / "HLA_gene.split.txt", directory / "dictionary", case, temporary, cwd=work)
        result, = Path(temporary).rglob("*_final.result.txt")
        copyfile(result, output)


def resolve_hla(rt: Runtime, dna: Path | None, rna: Path | None, custom: Path | None, output: Path,
                dna_hd: Path | None, rna_hd: Path | None) -> None:
    calls = resolved_hla(rt.path("supported_hla"), dna=dna, rna=rna,
                         dna_hd=dna_hd, rna_hd=rna_hd, custom_path=custom)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(f"{allele}\n" for allele in calls))


def prepare_ascat(rt: Runtime, case: str, sex: str | None, tumor: Path, normal: Path, output: Path) -> None:
    count_and_write_signals(tumor, normal, rt.path("ascat_loci") / "G1000_loci_hg38_chr",
                            rt.path("ascat_alleles") / "G1000_alleles_hg38_chr", output, case,
                            sex="XX" if sex == "female" else "XY", threads=rt.threads, seed=rt.options.get("ascat_seed"))


def correct_ascat(rt: Runtime, tumor_logr: Path, corrected: Path, metrics: Path) -> None:
    correct_log_ratios(tumor_logr, rt.path("ascat_gc"), rt.path("ascat_rt"), corrected, metrics)


def segment_ascat(rt: Runtime, case: str, sex: str | None, corrected: Path, output: Path) -> None:
    seed = rt.options.get("ascat_segmentation_seed")
    write_segmentation(corrected, output / f"{case}_tumor_BAF.txt", output / f"{case}_normal_BAF.txt",
                       output, f"{case}_tumor", sex="XX" if sex == "female" else "XY",
                       seed=seed if seed is not None else int(time.time()))


def ascat(case: str, sex: str | None, corrected: Path, metrics: Path, output: Path) -> None:
    sample = f"{case}_tumor"
    write_copy_numbers(corrected, output / f"{sample}.LogR.PCFed.txt", output / f"{sample}.BAF.PCFed.txt",
                       output, sample, sex="XX" if sex == "female" else "XY",
                       qc_inputs=(output / f"{case}_normal_LogR.txt", output / f"{sample}_BAF.txt", metrics))
    write_signal_plots(output, sample, f"{case}_normal", corrected)


def _sequenza_chromosome(rt: Runtime, normal: Path, tumor: Path, work: Path, directory: Path, chrom: str, *,
                         python_pileup: bool = False, gc_section: Path | None = None,
                         tile: tuple[int, int] | None = None) -> Path:
    pileup, binned = (directory / f"{chrom}.{suffix}" for suffix in ("pileup", "binned.seqz"))
    fasta = rt.path("fasta")
    gc = gc_section if gc_section is not None else rt.path("sequenza_gc")
    bin_width = int(str(rt.options.get("sequenza_window", 50)))
    if python_pileup:
        bed = None
        if tile is not None:
            first, last = tile
            bed = directory / f"{chrom}.{first}.bed"
            bed.write_text(f"{chrom}\t{first}\t{last}\n")
            binned = directory / f"{chrom}.{first}.raw.seqz"
            bin_width = None
        observations = mpileup_base_counts((normal, tumor), fasta, chrom=chrom, bed=bed, seqz=True)
        with closing(observations):
            write_seqz_counts(observations, gc, chrom, binned, bin_width=bin_width)
        return binned

    try:
        rt.run("sequenza_utils", "samtools", "mpileup", "-r", chrom, "-q", 20, "-Q", 20, "-f", fasta,
               normal, tumor, cwd=work / chrom, output=pileup)
        write_seqz_sites(pileup, gc, chrom, binned, bin_width=bin_width)
    finally:
        pileup.unlink(missing_ok=True)
    return binned


def _combine_seqz_tiles(paths: list[Path], output: Path, width: int) -> Path:
    def raw_sites():
        for index, path in enumerate(paths):
            with path.open() as source:
                if index:
                    source.readline()
                yield from source
    with output.open("w") as target:
        target.writelines(binned_rows(raw_sites(), width))
    return output


def sequenza(rt: Runtime, case: str, sex: str | None, tumor: Path, normal: Path, output: Path, work: Path) -> None:
    engine = rt.options.get("sequenza_fit_engine", "python")
    if engine not in {"python", "sequenza"}:
        raise ValueError(f"Unknown Sequenza fit engine: {engine}")
    python_pileup = pileup_engine(rt.options, "sequenza", default="python") == "python"
    reference = rt.path("fasta")
    canonical = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
    names = Path(str(reference) + ".fai").read_text().splitlines()
    contigs = [line.split("\t")[0] for line in names if line.split("\t")[0] in canonical]
    if not contigs:
        raise ValueError("Sequenza requires the canonical hg38 contigs")
    work.mkdir(parents=True, exist_ok=True)
    # Every native intermediate is consumed on the same host. Keeping it in
    # local scratch lets workers stream output without competing for shared storage.
    scratch_root = None if python_pileup and engine == "python" else work
    with TemporaryDirectory(prefix="seqz-", dir=scratch_root) as temporary:
        directory = Path(temporary)
        merged = directory / f"{case}.seqz"
        gc_sections = {}
        scheduled = [(chrom, None) for chrom in contigs]
        if python_pileup:
            from pysam import AlignmentFile
            from ._seqz_shards import plan_seqz_shards

            gc_sections = partition_gc_wig(rt.path("sequenza_gc"), directory, contigs)
            mapped = Counter()
            for bam in (normal, tumor):
                with AlignmentFile(bam, "rb", require_index=True) as source:
                    mapped.update({row.contig: row.mapped for row in source.get_index_statistics()})
            plans = plan_seqz_shards((normal, tumor), reference, contigs, rt.threads, weights=mapped, balance=True)
            scheduled = [(chrom, tile) for chrom in contigs
                         for tile in (plans[chrom] if len(plans[chrom]) > 1 else (None,))]
            scheduled.sort(key=lambda task: mapped[task[0]] / len(plans[task[0]]), reverse=True)

        width = int(str(rt.options.get("sequenza_window", 50)))
        with merged.open("wb") as stream, ProcessPoolExecutor(max_workers=min(rt.threads, len(scheduled)),
                                                              mp_context=get_context("spawn")) as pool:
            pending = {chrom: {} for chrom in contigs}
            for chrom, tile in scheduled:
                options = {"python_pileup": python_pileup}
                if chrom in gc_sections:
                    options["gc_section"] = gc_sections[chrom]
                if tile is not None:
                    options["tile"] = tile
                pending[chrom][tile] = pool.submit(_sequenza_chromosome, rt, normal, tumor, work, directory, chrom, **options)
            for i, chrom in enumerate(contigs):
                tasks = pending[chrom]
                if None in tasks:
                    binned = tasks[None].result()
                else:
                    files = [tasks[tile].result() for tile in sorted(tasks)]
                    binned = _combine_seqz_tiles(files, directory / f"{chrom}.binned.seqz", width)
                with binned.open("rb") as file:
                    if i:
                        file.readline()
                    copyfileobj(file, stream)
        if engine == "python":
            chromosomes = tuple(f"chr{chrom}" for chrom in (*range(1, 23), "X", "Y")
                                if chrom != "Y" or sex != "female")
            write_sequenza_fit(merged, case, output, chromosomes=chromosomes)
        else:
            rt.run("sequenza", "Rscript", rt.path("sequenza_script"), merged, case,
                   "XX" if sex == "female" else "XY", cwd=output, environment={"VROOM_CONNECTION_SIZE": "10000000"})


def purity(rt: Runtime, ascat: Path, sequenza: Path, output: Path) -> None:
    value, source = choose_purity(ascat, sequenza, bool(rt.options.get("prefer_sequenza")))
    write_status(output, {"value": value, "source": source})


def clonality(rt: Runtime, case: str, vcf: Path, purity_file: Path, ascat: tuple[Path, Path],
              seq: tuple[Path, Path], output: Path, work: Path) -> None:
    estimate = json.loads(purity_file.read_text())
    if estimate["source"] == "upstream fallback":
        output.write_text("Not avaliable\n")
        return
    sequenza_source = estimate["source"] == "Sequenza"
    segments = seq[0] if sequenza_source else ascat[0]
    work.mkdir(parents=True, exist_ok=True)
    table = work / "ccf-input.tsv"
    caller = {"M2": "mutect2", "M1": "mutect", "VS": "varscan", "ST": "strelka2"}[rt.options.get("primary_caller", "M2")]
    write_ccf_input(vcf, f"{case}_tumor", segments, estimate["value"], table, caller=caller, sequenza=sequenza_source)
    ccf_table(table, output)


def neofuse(rt: Runtime, case: str, reads: tuple[Path, ...], hla: Path, manta: Path | None, work: Path) -> None:
    flags = ["-1", reads[0], "-2", reads[1]] if len(reads) == 2 else ["-1", reads[0]]
    sv = ["-v", manta / "results/variants/somaticSV.vcf.gz"] if manta else []
    rt.run("neofuse", "NeoFuse_single", *flags, "-d", case, "-o", work, "-m", 8, "-M", 11,
           "-n", rt.threads, "-t", 500, "-T", rt.options.get("fusion_rank", 2), "-c", "L",
           "-s", rt.path("star"), "-g", rt.path("fasta"), "-a", rt.path("gtf"),
           "-N", rt.options.get("neofuse_netmhcpan", "false"), "-C", hla, *sv, "-k", "true", cwd=work)


def _run_external_star(rt, reads, work, prefix, sorting, *profile):
    work.mkdir(parents=True, exist_ok=True)
    decompressor = ("--readFilesCommand", "zcat") if all(path.suffix == ".gz" for path in reads) else ()
    # Parameters.cpp deletes the default <prefix>_STARtmp tree before
    # alignment. Give this invocation a fresh, nonexistent child instead.
    with TemporaryDirectory(dir=work, prefix="star-external-") as scratch:
        rt.run("neofuse", "STAR", "--runThreadN", rt.threads, "--genomeDir", rt.path("star"),
               "--readFilesIn", *reads, *decompressor, "--outFileNamePrefix", prefix,
               "--outTmpDir", Path(scratch).resolve() / "tmp", "--outSAMtype", "BAM", sorting,
               *profile, cwd=work)


def chimeric_rna_bam(rt: Runtime, reads: tuple[Path, ...], output: Path, work: Path) -> None:
    from .star_chimeric import ChimeraScoring

    staged = rt.paths.get("arriba_chimeric_bam")
    engine = rt.options.get("star_alignment_engine", "python")
    segment = int(rt.options.get("star_chim_segment_min", 10))
    gap = int(rt.options.get("star_chim_read_gap", 3))
    scoring = ChimeraScoring(
        overhang=int(rt.options.get("star_chim_junction_overhang", 10)),
        minimum_score=int(rt.options.get("star_chim_score_min", 1)),
        maximum_drop=int(rt.options.get("star_chim_score_drop", 30)),
        separation=int(rt.options.get("star_chim_score_separation", 1)),
        noncanonical_penalty=int(rt.options.get("star_chim_noncanonical_penalty", 0)),
        max_segments=int(rt.options.get("star_chim_max_segments", 2)),
    )
    if segment < 8 or gap < 0:
        raise ValueError("Invalid STAR chimeric segment or read gap")
    if staged is not None:
        if staged.resolve() == output.resolve():
            raise ValueError("The configured chimeric BAM must be separate from the workflow output")
        output.symlink_to(staged.resolve())
    elif engine == "python":
        from .star_execution import write_chimeric_bam

        write_chimeric_bam(rt.path("star"), reads, output, work, threads=rt.threads,
                           workers=int(rt.options.get("star_alignment_workers", rt.threads)),
                           batch_size=int(rt.options.get("star_alignment_batch_size", 4096)),
                           minimum=segment, gap=gap, scoring=scoring, coordinate_sorted=False)
    elif engine == "star":
        # Use the chimeric STAR preset independently from the NeoFuse wrapper.
        prefix = str(work / "chimeric.")
        _run_external_star(rt, reads, work, prefix, "Unsorted", "--outSAMunmapped", "Within",
               "--outFilterMultimapNmax", 1, "--outFilterMismatchNmax", 3, "--chimSegmentMin", segment,
               "--chimOutType", "WithinBAM", "SoftClip", "--chimJunctionOverhangMin", scoring.overhang,
               "--chimScoreMin", scoring.minimum_score, "--chimScoreDropMax", scoring.maximum_drop,
               "--chimScoreJunctionNonGTAG", scoring.noncanonical_penalty, "--chimScoreSeparation", scoring.separation,
               "--alignSJstitchMismatchNmax", 5, -1, 5, 5, "--chimSegmentReadGapMax", gap)
        generated = Path(prefix + "Aligned.out.bam")
        generated.replace(output)
    else:
        raise ValueError(f"Unknown STAR alignment engine: {engine}")


def expression_rna_bam(rt: Runtime, reads: tuple[Path, ...], output: Path, work: Path) -> None:
    from pysam import index

    staged = rt.paths.get("rna_expression_bam")
    engine = rt.options.get("star_alignment_engine", "python")
    if staged is not None:
        if staged.resolve() == output.resolve():
            raise ValueError("The configured expression BAM must be separate from the workflow output")
        output.symlink_to(staged.resolve())
    elif engine == "python":
        from .star_execution import write_expression_bam

        # NeoFuse sorts STAR's unsorted expression records with samtools.
        # RegTools can retain the first strand encountered at a tied junction.
        write_expression_bam(rt.path("star"), reads, output, work, threads=rt.threads,
                             workers=int(rt.options.get("star_alignment_workers", rt.threads)),
                             batch_size=int(rt.options.get("star_alignment_batch_size", 4096)),
                             samtools_order=True)
    elif engine == "star":
        prefix = str(work / "expression.")
        _run_external_star(rt, reads, work, prefix, "SortedByCoordinate")
        Path(prefix + "Aligned.sortedByCoord.out.bam").replace(output)
    else:
        raise ValueError(f"Unknown STAR alignment engine: {engine}")
    index("-@", str(rt.threads), str(output))


def rna_evidence(rt: Runtime, case: str, vcf: Path, tpm: Path, bam: Path, output: Path) -> None:
    rt.python("pvac", "rna_workflow", "--case", case, "--vcf", vcf, "--tpm", tpm, "--gtf", rt.path("gtf"),
              "--reference", rt.path("fasta"), "--rna-bam", bam, "--output", output, "--refresh-inputs",
              "--readcount-engine", rt.options.get("rna_readcount_engine", "python"),
              "--expression-id-mode", rt.options.get("rna_expression_id_mode", "original"), cwd=output)


def splice_junctions(rt: Runtime, bam: Path, vcf: Path, output: Path, work: Path) -> None:
    work.mkdir(parents=True, exist_ok=True)
    report = work / "strandedness.txt"
    write_strandedness(bam, rt.path("gene_models"), report, threads=rt.threads)
    strandedness = infer_strand(report)
    if strandedness == "XS":
        annotated = work / "strand.bam"
        write_strand_bam(bam, annotated, threads=rt.threads)
        bam = annotated
    output.parent.mkdir(parents=True, exist_ok=True)
    write_cis_splice(bam, vcf, rt.path("fasta"), rt.path("gtf"), output, strandedness, threads=rt.threads)


def _iedb_environment(flags, cwd: Path) -> dict[str, str]:
    # Match the final CLI override, including the --option=value form.
    # These paths can be container-only. Do not resolve host symlinks here.
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False, exit_on_error=False)
    parser.add_argument("--iedb-install-directory")
    args, _ = parser.parse_known_args(list(map(str, flags)))
    if not args.iedb_install_directory:
        raise ValueError("Expected a nonempty IEDB install directory")
    root = cwd.absolute() / args.iedb_install_directory
    if os.pathsep in str(root):
        raise ValueError("IEDB root cannot contain the Python search path separator")
    # Runtime.run prepends this checkout and forwards PYTHONPATH to Apptainer.
    # Keep safe-path mode for both IEDB scripts and their Python descendants.
    inherited = os.environ.get("PYTHONPATH", "").split(os.pathsep)
    paths = [str(root / "mhc_II"), str(root / "mhc_i/src"), *(p for p in inherited if os.path.isabs(p))]
    return {"PYTHONPATH": os.pathsep.join(dict.fromkeys(paths))}


def predict(rt: Runtime, case: str, vcf: Path, hla: Path, purity_file: Path, output: Path, *,
            phased: Path | None = None, junctions: Path | None = None, tag3: bool = False) -> None:
    value = json.loads(purity_file.read_text())["value"]
    options = ["--iedb-install-directory", rt.options.get("iedb", "/opt/iedb"), "-t", rt.threads,
               "-e1", rt.options.get("mhci_lengths", "8,9,10,11"),
               "-e2", rt.options.get("mhcii_lengths", "15,16,17,18,19,20,21,22,23,24,25"),
               "--normal-sample-name", f"{case}_normal", "--tumor-purity", value]
    standard = ["--binding-threshold", "500", "--top-score-metric", "median", "--normal-cov", "5", "--tdna-cov", "10",
                "--trna-cov", "0" if tag3 else "10", "--normal-vaf", "0.02", "--tdna-vaf", "0.25",
                "--trna-vaf", "0" if tag3 else "0.25", "--expn-val", "1", "--maximum-transcript-support-level", "1"]
    if rt.options.get("netmhc_stab", True):
        options.append("--netmhc-stab")
    if rt.options.get("net_chop", False):
        options.extend(["--net-chop-method", "cterm"])
    extra = rt.options.get("pvacsplice_flags" if junctions else "pvacseq_flags", standard)
    if junctions is None and "pvacseq_flags" not in rt.options:
        extra += ["--minimum-fold-change", "0.0"]
    if junctions:
        mode = ["--splice-junctions", junctions, "--reference", rt.path("fasta"), "--gtf", rt.path("gtf"),
                "--splice-peptide-engine", rt.options.get("splice_peptide_engine", "python")]
    else:
        mode = ["--phased-vcf", phased] if phased else []
    if deepimmuno_assets := rt.paths.get("deepimmuno_assets"):
        mode.extend(("--deepimmuno-assets", deepimmuno_assets))
    if mhcflurry_assets := rt.paths.get("mhcflurry_assets"):
        mode.extend(("--mhcflurry-assets", mhcflurry_assets))
    if mhcnuggets_assets := rt.paths.get("mhcnuggets_assets"):
        mode.extend(("--mhcnuggets-assets", mhcnuggets_assets))
    if bigmhc_assets := rt.paths.get("bigmhc_assets"):
        mode.extend(("--bigmhc-assets", bigmhc_assets))
        if reference_fasta := rt.paths.get("bigmhc_reference_fasta"):
            mode.extend(("--bigmhc-reference-fasta", reference_fasta))
    if netmhcstabpan_assets := rt.paths.get("netmhcstabpan_assets"):
        mode.extend(("--netmhcstabpan-assets", netmhcstabpan_assets))
    if junctions is None:
        order = configured_order(rt.options, case, "pvacseq")
        if order is not None:
            mode.extend(("--hla-merge-order", json.dumps(order, separators=(",", ":"))))
    flags = [*options, *extra]
    rt.python("pvac", "prediction_workflow", "--case", case, "--vcf", vcf, "--hla-file", hla,
              "--algorithms", rt.options.get("algorithms", ALGORITHMS), "--output", output, "--refresh-inputs",
              "--workers", rt.options.get("prediction_workers", 1), *mode,
              "--", *flags, cwd=output, environment=_iedb_environment(flags, output))
    receipt = output / (SPLICE_SUMMARY if junctions else SUMMARY)
    result = json.loads(receipt.read_text())
    if result["state"] != "SUCCEEDED":
        raise RuntimeError(f"Prediction needs review: {receipt}, {result.get('tool_errors')}")


def prediction_tables(case: str, root: Path, *, splice: bool = False) -> tuple[Path, ...]:
    summary = json.loads((root / (SPLICE_SUMMARY if splice else SUMMARY)).read_text())
    emitted = table_paths(root, case)
    return tuple(emitted[mhc][kind] for mhc in summary["classes"] for kind in TABLES)


def aggregate_report(rt: Runtime, caller: str, estimate: dict, table: Path, target: Path,
                     work: Path) -> Path | None:
    engine = rt.options.get("pvac_aggregate_engine", "python")
    if engine not in {"python", "pvactools"}:
        raise ValueError(f"Unknown pVAC aggregate engine: {engine}")
    if engine == "pvactools":
        rt.run("pvac", caller.lower(), "generate_aggregated_report", "--tumor-purity", estimate["value"],
               table, target, cwd=work)
        return None
    if caller == "pVACsplice":
        write_aggregate_splice(table, target, tumor_purity=float(estimate["value"]))
        return None
    metrics = target.with_suffix(".metrics.json")
    write_aggregate_candidates(table, target, tumor_purity=float(estimate["value"]), metrics_output=metrics,
                               allele_cutoffs=rt.paths.get("pvac_allele_cutoffs"),
                               ties_output=target.with_suffix(".hla-ties.json"))
    if assets := rt.paths.get("pvacview_assets"):
        copy_aggregate_view(assets, target.parent)
    return metrics


def protein_matches(rt: Runtime, case: str, standard: Path, splice: Path | None, fusions: tuple[Path, ...],
                    ccf: Path, purity: Path, destination: Path, work: Path) -> None:
    result = {}
    prepared = []
    work.mkdir(parents=True, exist_ok=True)
    estimate = json.loads(purity.read_text())
    write_ccf = estimate["source"] != "upstream fallback"
    query_sets = [("pVACseq", prediction_tables(case, standard))]
    if splice:
        query_sets.append(("pVACsplice", prediction_tables(case, splice, splice=True)))
    if fusions:
        query_sets.append(("NeoFuse", fusions))
    for caller, tables in query_sets:
        for table in tables:
            mhc = table.parent.name.removeprefix("MHC_")
            branch = {"pVACseq": "Canonical", "pVACsplice": "Splicing", "NeoFuse": "Fusions"}[caller]
            if caller != "NeoFuse" and table.name.endswith("_all_epitopes.tsv"):
                target = table.with_name(table.name.replace("_all_epitopes.tsv", "_all_aggregated.tsv"))
                metrics = aggregate_report(rt, caller, estimate, table, target, work)
                result[str(table) + ":aggregated"] = str(target)
                if metrics is not None:
                    result[str(table) + ":aggregate_metrics"] = str(metrics)
                    result[str(table) + ":hla_ties"] = str(target.with_suffix(".hla-ties.json"))
            if caller == "pVACseq" and write_ccf:
                target = destination / mhc / (table.stem + "_ccf.tsv")
                target.parent.mkdir(parents=True, exist_ok=True)
                attach_ccf(table, ccf, target)
                table = target
                result[str(table) + ":ccf"] = str(target)
            target = destination / mhc / branch / (table.stem + "_ref_match.tsv")
            target.parent.mkdir(parents=True, exist_ok=True)
            query, hits = (work / f"{caller}-{table.stem}.{suffix}" for suffix in ("fa", "exact-hits.tsv"))
            make_queries(table, caller, query)
            prepared.append((caller, table, target, query, hits))
    if prepared:
        write_reference_hits(rt.path("blast_db"), [(query, hits) for _, _, _, query, hits in prepared])
    for caller, table, target, _, hits in prepared:
        attach_matches(table, caller, hits, target)
        result[str(table)] = str(target)
    write_status(destination / "protein-evidence.json", result)


def matched_files(summary: Path) -> tuple[Path, ...]:
    return tuple(Path(path) for path in json.loads(summary.read_text()).values())


def immune_score(rt: Runtime, case: str, candidates: Path, receipt: Path, work: Path) -> None:
    source = table_paths(candidates, case)["MHC_Class_I"]["filtered"]
    if not source.is_file():
        write_status(receipt, {"files": [], "reason": "No class I report"})
        return
    peptides, intermediate = work / "epitopes.tsv", work / "scores.tsv"
    if not write_model_input(source, case, peptides):
        write_status(receipt, {"files": [], "reason": "No candidates to score"})
        return
    model = rt.path("igs")
    rt.run("igs", "Rscript", model / "NeoAg_immunogenicity_predicition_GBM.R", peptides, intermediate,
           model / "Final_gbm_model.rds", cwd=work)
    result = receipt.parent / f"{case}_Class_I_immunogenicity.tsv"
    write_scored_candidates(source, intermediate, result)
    write_status(receipt, {"files": [str(result)]})


def mixcr_reference(rt: Runtime, role: str | None = None) -> Path | None:
    """Bind the library used by this invocation of align, before launching workers."""
    if reference := rt.paths.get("mixcr_germline_segments"):
        return reference
    if (installation := rt.paths.get("mixcr")) is None:
        return None
    installation = installation.resolve()
    if installation.suffix.lower() == ".jar":
        return installation
    directory = installation if installation.is_dir() else installation.parent
    roots = (directory, directory / "lib", directory.parent / "share" / "mixcr")
    archives = tuple(dict.fromkeys(path.resolve() for root in roots for path in root.glob("mixcr*.jar")))
    if len(archives) == 1:
        return archives[0]
    # Main.kt also registers <mixcr.path>/libraries. Each align command
    # resolves its own libraryName, regardless of the other samples.
    if not archives:
        from .immune_clonotypes import load_clonotype_preset

        libraries = directory / "libraries"
        if not libraries.is_dir():
            return None
        requested = set()
        for assay, default in (("rna", "rna-seq"), ("dna", "exome-seq")):
            if role is not None and (assay == "rna") != (role == "tumor_RNA"):
                continue
            spec = rt.paths.get(f"mixcr_{assay}_preset_spec")
            preset = rt.options.get(f"mixcr_{assay}_preset") or default
            requested.add(load_clonotype_preset(preset, spec).library_name)
        if len(requested) != 1:
            return None
        name, = requested
        alias = libraries / f"{name}.alias"
        if alias.is_file():
            name = alias.read_text(encoding="utf-8-sig").strip()
        name = name.removesuffix(".gz") if name.endswith(".json.gz") else name
        name = name.removesuffix(".json")
        if not name or name in {".", ".."} or "/" in name or "\\" in name:
            raise ValueError("Invalid RepSeq.io library alias")
        files = [libraries / f"{name}{suffix}" for suffix in (".json", ".json.gz")]
        candidates = [path for path in files if path.is_file()]
        if len(candidates) == 1:
            return candidates[0].resolve()
    return None


def _licensed_limits(rt: Runtime):
    threads = rt.options.get("mixcr_read_workers", rt.threads)
    heap = rt.options.get("mixcr_heap_gb", 28)
    timeout = rt.options.get("mixcr_timeout_seconds")
    if any(type(n) is not int or n < 1 for n in (threads, heap)):
        raise ValueError("mixcr_read_workers and mixcr_heap_gb must be positive integers")
    if timeout is not None and (type(timeout) not in (int, float) or not math.isfinite(timeout) or timeout <= 0):
        raise ValueError("mixcr_timeout_seconds must be positive or omitted")
    return dict(threads=threads, heap_gb=heap, timeout=timeout)


def licensed_mixcr_resources(rt: Runtime, role: str, validate: bool) -> tuple[Path, Path, Path]:
    """Bind the actual 4.7 distribution launcher and JAR to the workflow identity."""
    kind = "rna" if role == "tumor_RNA" else "dna"
    preset = "rna-seq" if kind == "rna" else "exome-seq"
    if (rt.options.get(f"mixcr_{kind}_preset", preset) != preset
            or f"mixcr_{kind}_preset_spec" in rt.paths):
        raise ValueError(f"licensed_reference requires the standard {preset} preset")
    _licensed_limits(rt)
    launcher = rt.paths.get("mixcr_executable", rt.paths.get("mixcr"))
    if not launcher or launcher.is_dir() or launcher.suffix == ".jar":
        raise ValueError("Set paths.mixcr_executable to the licensed MiXCR 4.7.0 launcher")
    # A conda bin/mixcr link points into share/, while its Java lives next to the link.
    java = rt.paths.get("mixcr_java")
    if java is None:
        java = launcher.with_name("java")
        if not java.is_file() and (system_java := which("java")):
            java = Path(system_java)
    launcher = launcher.resolve()
    jar = next((p for p in (launcher.parent.parent / "jar/mixcr.jar", launcher.with_name("mixcr.jar"))
                if p.is_file()), launcher.with_name("mixcr.jar")).resolve()
    if validate:
        if not launcher.is_file() or not os.access(launcher, os.X_OK) or not jar.is_file():
            raise ValueError("Expected an executable MiXCR launcher with adjacent mixcr.jar")
        if java.name != "java" or not java.is_file() or not os.access(java, os.X_OK):
            raise ValueError("Set paths.mixcr_java to a compatible java executable")
        licensed.license_path()
    return launcher, jar, java.absolute()


def licensed_mixcr_outputs(receipt: Path, case: str, role: str) -> tuple[Path, ...]:
    """Never accept a native checkpoint or a partial set of licensed products."""
    result = json.loads(receipt.read_text())
    stem = f"{case}_{role}_mixcr"
    tables = sorted(receipt.parent.glob(f"{stem}.clones*.tsv"))
    reports = [receipt.parent / f"{stem}.{stage}.report.json" for stage in licensed.REPORT_STAGES]
    if (result.get("engine") != "licensed_reference" or result.get("role") != role or not tables
            or result["files"] != list(map(str, tables)) or result["reports"] != list(map(str, reports))
            or any(p.is_symlink() for p in (*tables, *reports))):
        raise ValueError("Inconsistent licensed MiXCR checkpoint")
    return (*tables, *reports)


def licensed_mixcr(rt: Runtime, role: str, reads: tuple[Path, ...], case: str,
                   receipt: Path, launcher: Path, jar: Path, java: Path) -> None:
    limits = _licensed_limits(rt)
    stem = f"{case}_{role}_mixcr"
    dest = receipt.parent
    dest.mkdir(parents=True, exist_ok=True)
    previous = set(dest.glob(f"{stem}.clones*.tsv"))
    allowed = {dest / f"{stem}.clones_{chain}.tsv" for chain in licensed.CHAINS}
    allowed.add(dest / f"{stem}.clones.tsv")
    if not previous <= allowed:
        raise FileExistsError("Unexpected MiXCR export in output directory")
    reports = [dest / f"{stem}.{stage}.report.json" for stage in licensed.REPORT_STAGES]
    if not rt.options.get("mixcr_force_overwrite", True) and (previous or any(p.exists() for p in reports)):
        raise FileExistsError("MiXCR outputs already exist")
    # Each attempt starts empty. Only promote a complete export, publishing the receipt last.
    with TemporaryDirectory(prefix=f".{role}-licensed-", dir=dest) as temporary:
        scratch = Path(temporary) / "run"
        run = licensed.run_reference(launcher, role, reads, case, scratch, java=java, **limits)
        details = licensed.validate_export(scratch, stem, reads, run)
        tables = [dest / name for name in run["tables"]]
        for path in (*tables, *reports):
            (scratch / path.name).replace(path)
        for stale in previous.difference(tables):
            stale.unlink()
        write_status(receipt, dict(**run, **details, files=list(map(str, tables)), reports=list(map(str, reports)),
                                   species="hsa", material="rna" if role == "tumor_RNA" else "dna",
                                   launcher=str(launcher), java=str(java), reference_file=str(jar), heap_gb=limits["heap_gb"],
                                   timeout_seconds=limits["timeout"]))


def mixcr(rt: Runtime, role: str, reads: tuple[Path, ...], case: str, receipt: Path, reference: Path) -> None:
    rna = role == "tumor_RNA"
    stem = f"{case}_{role}_mixcr"
    quality_threshold = rt.options.get("mixcr_bad_quality_threshold")
    max_bad_fraction = rt.options.get("mixcr_max_bad_fraction")
    preset_name = rt.options.get("mixcr_rna_preset" if rna else "mixcr_dna_preset")
    preset_spec = rt.paths.get("mixcr_rna_preset_spec" if rna else "mixcr_dna_preset_spec")
    # Resolve an expanded exome preset before deciding if it uses the same
    # native candidate screen as the built-in release settings.
    default_anchor_screen = False if rna else None
    anchor_screen = rt.options.get("mixcr_anchor_screen", default_anchor_screen)
    if "mixcr_anchor_screen" in rt.options and not isinstance(anchor_screen, bool):
        raise ValueError("Set options.mixcr_anchor_screen to true or false")
    seeded_dna_validation = rt.options.get("mixcr_seeded_dna_validation", False)
    if not isinstance(seeded_dna_validation, bool):
        raise ValueError("Set options.mixcr_seeded_dna_validation to true or false")
    assembly_counts = {}
    analysis_report = {}
    # execute_artifacts removes the receipt on invalidation, but leaves
    # discovered clone tables for the owning task to rebuild.
    force_overwrite = rt.options.get("mixcr_force_overwrite", True)
    if not isinstance(force_overwrite, bool):
        raise ValueError("Set options.mixcr_force_overwrite to true or false")
    read_workers = rt.options.get("mixcr_read_workers", rt.threads)
    cuda = rt.options.get("mixcr_cuda", False)
    cuda_report = {}
    if isinstance(read_workers, str):
        read_workers = int(read_workers)
    reports = write_immune_clonotypes(
        reads, reference, receipt.parent, stem, rna=rna,
        preset_name=preset_name, preset_spec=preset_spec,
        quality_threshold=int(quality_threshold) if quality_threshold is not None else None,
        max_bad_fraction=float(max_bad_fraction) if max_bad_fraction is not None else None,
        merge_cluster_counts=rt.options.get("mixcr_add_cluster_reads"),
        read_workers=read_workers, cuda=cuda, cuda_report=cuda_report,
        anchor_screen=anchor_screen, seeded_dna_validation=seeded_dna_validation, assembly_counts=assembly_counts,
        analysis_report=analysis_report, force_overwrite=force_overwrite,
    )
    write_status(receipt, {"files": [str(path) for path in reports], "reference_file": str(reference.resolve()),
                           "preset_file": str(preset_spec.resolve()) if preset_spec else None,
                           "native_assembly_counts": assembly_counts,
                           **({"mixcr_cuda": cuda_report} if cuda else {}),
                           "native_analysis": analysis_report})


def cnvkit(rt: Runtime, tumor: Path, normal: Path, purity: Path, sex: str, wes: bool, output: Path) -> None:
    engine = rt.options.get("cnvkit_engine", "python")
    value = json.loads(purity.read_text())["value"]
    if engine == "python":
        from .cnvkit_native import write_cnvkit

        targets = rt.paths.get("baits", rt.paths.get("targets")) if wes else None
        write_cnvkit(tumor, normal, rt.path("fasta"), rt.path("gtf"), output,
                     targets=targets, purity=float(value), sex=sex,
                     target_size=int(rt.options.get("cnvkit_target_size", 270)),
                     antitarget_size=int(rt.options.get("cnvkit_antitarget_size", 150_000)),
                     wgs_size=int(rt.options.get("cnvkit_wgs_size", 5000)),
                     min_mapq=int(rt.options.get("cnvkit_min_mapq", 0)),
                     permutations=int(rt.options.get("cnvkit_cbs_permutations", 999)),
                     bootstrap=int(rt.options.get("cnvkit_ci_bootstrap", 1000)))
        return
    if engine != "cnvkit":
        raise ValueError(f"Unknown CNVkit engine: {engine}")
    run = lambda *args: rt.run("cnvkit", "cnvkit.py", *args, cwd=output, environment={"MPLBACKEND": "Agg"})
    fasta = rt.path("fasta")
    access = output / "access.bed"
    run("access", fasta, "-s", 5000, "-o", access)
    targets = ["--targets", rt.path("baits")] if wes else []
    run("batch", tumor, "--normal", normal, "--method", "hybrid" if wes else "wgs", *targets,
        "--fasta", fasta, "--annotate", rt.path("gtf"), "--access", access, "-p", rt.threads,
        "--output-reference", output / "reference.cnn", "--output-dir", output)
    cns, cnr = (output / f"{tumor.stem}.{suffix}" for suffix in ("cns", "cnr"))
    run("segmetrics", "-s", cns, cnr, "--ci", "--pi", "-o", cns)
    gender = ["--sample-sex", sex] if sex in {"female", "male"} else []
    run("call", cns, "--filter", "ci", "-m", "clonal", "--purity", value,
        *gender, "-o", output / f"{tumor.stem}.call.cns")
    run("scatter", cnr, "-s", cns, "-o", output / f"{tumor.stem}_scatter.png")
    run("diagram", cnr, "-s", cns, *gender, "-o", output / f"{tumor.stem}_diagram.pdf")
    run("breaks", cnr, cns, "-o", output / f"{tumor.stem}_breaks.tsv")
    run("genemetrics", cnr, cns, *gender, "-t", 0.2, "-m", 5, "-o", output / f"{tumor.stem}_gainloss.tsv")
