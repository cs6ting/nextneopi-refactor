"""Optional Control-FREEC and class-II prediction adapters."""

import gzip
import json
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory

from .hla_order import configured_order, order_record, replay_order
from .mixmhc_inputs import mixmhc_alleles, write_mixmhc_queries
from .mixmhc_proteins import write_mixmhc_proteins
from .mixmhc_reports import write_mixmhc_reports
from .mpileup import pileup_engine, write_mpileup
from .native_runtime import Runtime
from .task_graph import write_status


def control_freec(rt: Runtime, case: str, sex: str, tumor: Path, normal: Path, output: Path, regions: Path,
                  paired: bool, wes: bool) -> None:
    engine = rt.options.get("control_freec_engine", "python")
    if engine == "python":
        from .freec_native import write_freec
        from .bqsr_estimate import stage_known_sites

        manifest = regions / "reference.json"
        sites = json.loads(manifest.read_text()).get("bqsr_known_sites", ()) if manifest.is_file() else ()
        dbsnp = Path(sites[0]) if sites else rt.path("dbsnp")
        depth_mode = rt.options.get("control_freec_depth_mode", "pileup")
        fraction = rt.options.get("control_freec_minimum_subclone_fraction")
        output.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix="freec-sites-", dir=output) as temporary:
            if depth_mode == "pileup" and not sites:
                dbsnp, = stage_known_sites((dbsnp,), Path(temporary))
            write_freec(tumor, normal, rt.path("fasta"), rt.path("chrom_sizes"), dbsnp, output, case=case, sex=sex,
                        paired=paired, targets=rt.path("targets") if wes else None,
                        reports=bool(rt.options.get("control_freec_reports", True)), depth_mode=depth_mode,
                        workers=int(rt.options.get("control_freec_workers", min(4, rt.threads))),
                        minimum_subclone_fraction=float(fraction) if fraction is not None else None)
        return
    if engine != "freec":
        raise ValueError(f"Unknown Control-FREEC engine: {engine}")
    with TemporaryDirectory(prefix="pileups-", dir=output) as scratch:
        work = Path(scratch)
        tumor_pileup, normal_pileup = work / f"{case}.pileup.gz", work / "normal.pileup.gz"
        bed = regions / "regions.bed" if wes else None
        engine = pileup_engine(rt.options, "freec", default="python")
        for bam, product in ((tumor, tumor_pileup), (normal, normal_pileup)):
            plain = work / "raw.pileup"
            if engine == "python":
                write_mpileup((bam,), rt.path("fasta"), plain, min_mapq=1, bed=bed)
            else:
                limits = ("-l", bed) if bed is not None else ()
                rt.run("dna", "samtools", "mpileup", "-q", 1, "-f", rt.path("fasta"), *limits,
                       bam, cwd=output, output=plain)
            with plain.open("rb") as source, gzip.open(product, "wb") as packed:
                copyfileobj(source, packed)
            plain.unlink()
        general = {
            "BedGraphOutput": "TRUE", "chrFiles": rt.path("chromosomes"), "chrLenFile": rt.path("chrom_sizes"),
            "outputDir": output, "coefficientOfVariation": 0.05, "contaminationAdjustment": "TRUE",
            "forceGCcontentNormalization": 0, "maxThreads": rt.threads, "minimalSubclonePresence": 30 if wes else 20,
            "ploidy": "2,3,4", "degree": 1 if wes else 4, "noisyData": "TRUE" if wes else "FALSE",
            "sex": "XX" if sex == "female" else "XY", "window": 0 if wes else 50000,
            "breakPointType": 4 if wes else 2, "breakPointThreshold": 1.2 if wes else 0.8,
            "printNA": "FALSE" if wes else "TRUE", "readCountThreshold": 50 if wes else 10,
        }
        settings = {"general": general}
        for role, path in (("control", normal_pileup), ("sample", tumor_pileup)):
            settings[role] = {"inputFormat": "pileup", "mateFile": path, "mateOrientation": "FR" if paired else 0}
        settings["BAF"] = {"SNPfile": rt.path("dbsnp"), "minimalCoveragePerPosition": 5 if wes else 0}
        if wes:
            settings["target"] = {"captureRegions": rt.path("targets")}
        config = output / f"{case}_tumor_vs_normal.config.txt"
        with config.open("w") as stream:
            for group, options in settings.items():
                stream.write(f"[{group}]\n")
                stream.writelines(f"{name} = {value}\n" for name, value in options.items())
                stream.write("\n")
        rt.run("freec", "freec", "-conf", config, cwd=output)
    if "freec_scripts" in rt.paths:
        script = rt.path("freec_scripts")
        cnv, ratio, baf = (output / f"{case}.pileup.gz_{suffix}" for suffix in ("CNVs", "ratio.txt", "BAF.txt"))
        rt.run("dna", "R", "--slave", "--args", cnv, ratio, cwd=output, stdin=script / "assess_significance.R")
        rt.run("dna", "R", "--slave", "--args", 2, ratio, baf, cwd=output, stdin=script / "makeGraph.R")
        for suffix in ("bed", "circos"):
            rt.run("dna", "perl", script / f"freec2{suffix}.pl", "-f", ratio, cwd=output, output=output / f"{case}.{suffix}")


def mix_mhc(rt: Runtime, case: str, hla: Path, annotated: Path, phased: Path | None,
            junctions: Path | None, receipt: Path, work: Path) -> None:
    work.mkdir(parents=True, exist_ok=True)
    # Different full-resolution calls can map to one two-field model.
    alleles = list(dict.fromkeys(mixmhc_alleles(hla, rt.path("mixmhc_alleles"))))
    order = configured_order(rt.options, case, "mixmhc")
    if order is not None:
        # Let the scorer break exact ties on unrounded ranks. Printed ranks
        # are too coarse to reconstruct the winning allele afterwards.
        alleles = replay_order(alleles, order, case, "mixmhc")
    (work / "alleles.txt").write_text("\n".join(alleles), encoding="utf-8")
    if not alleles:
        write_status(receipt, {"files": [], "reason": "No compatible HLA class II alleles"})
        return

    protein = work / "long-peptides.fa"
    write_mixmhc_proteins(
        annotated, phased, f"{case}_tumor", protein, junctions=junctions,
        reference=rt.path("fasta") if junctions else None, gtf=rt.path("gtf") if junctions else None,
        splice_flags=rt.options.get("pvacsplice_protein_flags"),
    )

    query, peptides = work / "peptides.tsv", work / "peptides.fa"
    configured_lengths = rt.options.get("mhcii_lengths", "15,16,17,18,19,20,21,22,23,24,25")
    lengths = tuple(int(value) for value in configured_lengths.split(","))
    write_mixmhc_queries(protein, peptides, query, lengths, splicing=junctions is not None)
    if not query.stat().st_size:
        write_status(receipt, {"files": [], "reason": "No peptide queries"})
        return
    scores = work / "scores.tsv"
    ties = {}
    if parameters := rt.paths.get("mixmhc_parameters"):
        from .mixmhc_native import score_file

        score_file(parameters, query, scores, alleles, ties=ties)
    else:
        from .mixmhc_ties import audit_ties

        def score(source, target, names):
            rt.run("mixmhc", rt.path("mixmhc"), "-i", source, "-o", target, "-a", *names, cwd=work)

        score(query, scores, alleles)
        ties = audit_ties(scores, alleles, score)
    branch = "splicing" if junctions else "canonical"
    all_scores, filtered = (receipt.parent / f"{case}_{branch}_mixMHC2pred_{kind}.tsv" for kind in ("all", "filtered"))
    tie_path = receipt.parent / f"{case}_{branch}_mixMHC2pred.hla-ties.json"
    write_mixmhc_reports(scores, peptides, all_scores, filtered, annotated=annotated, tumor=f"{case}_tumor",
                         normal=f"{case}_normal", junctions=junctions, ties=ties, ties_output=tie_path)
    write_status(receipt, {"files": [str(all_scores), str(filtered), str(tie_path)],
                           "hla_model_order": order_record(alleles, case, "mixmhc"),
                           "hla_ties_by_query_1based": ties})
