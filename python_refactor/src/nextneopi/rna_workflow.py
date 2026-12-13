"""Build the RNA evidence VCF using the nextNEOpi author tool chain."""

import argparse
from pathlib import Path
import re
from shutil import which
import subprocess
from typing import Callable

from .bam_readcounts import write_readcounts
from .rna_readcounts import annotate_rna_readcounts, rna_count_sites
from .table_steps import annotate_expression, map_expression
from .task_graph import ArtifactTask, execute_artifacts, file_stamp, write_status


def pack_vcf(source: Path, target: Path) -> None:
    from pysam import tabix_compress, tabix_index

    tabix_compress(str(source), str(target), force=True)
    tabix_index(str(target), preset="vcf", force=True)


def build_steps(
    case: str, vcf: Path, tpm: Path, output: Path, *, gtf: Path | None = None,
    reference: Path | None = None, bam: Path | None = None, tumor_sample: str | None = None,
    readcount_engine: str = "python", expression_id_mode: str = "original",
) -> dict[str, ArtifactTask]:
    sample = tumor_sample or f"{case}_tumor"
    if not all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value) for value in (case, sample)):
        raise ValueError("Invalid case identifier")
    if (reference is None) != (bam is None):
        raise ValueError("RNA read counts need both the reference FASTA and the RNA BAM")
    if readcount_engine not in ("python", "vatools"):
        raise ValueError(f"Unknown RNA read-count annotation engine: {readcount_engine}")
    if expression_id_mode not in ("original", "normalized"):
        raise ValueError(f"Unknown RNA expression gene identifier mode: {expression_id_mode}")
    prefix = f"{case}_vep_somatic_gx"
    mapped = output / (tpm.name.removesuffix("tpm.txt") + "tpm_final.txt") if gtf else tpm
    if gtf and (not tpm.name.endswith("tpm.txt") or mapped == tpm):
        raise ValueError("The original NeoFuse TPM file must end in tpm.txt")
    intermediate = output / f"{prefix}_tmp.vcf"
    evidence = output / "expression-evidence.json"
    compressed = intermediate.with_suffix(".vcf.gz")
    decomposed = output / f"{prefix}_dec_tmp.vcf.gz"
    snv_counts, indel_counts = (output / f"{sample}_bam_readcount_{kind}.tsv" for kind in ("snv", "indel"))
    snv_annotated = output / f"{prefix}_dec_snv_rc_tmp.vcf"
    final = output / f"{prefix}.vcf"
    final_gz = final.with_suffix(".vcf.gz")

    def command(*args: Path | str) -> Callable[[], None]:
        def run():
            try:
                subprocess.run([str(arg) for arg in args], cwd=output, check=True)
            except subprocess.CalledProcessError as error:
                raise RuntimeError(f"{args[0]} exited with {error.returncode}") from error
        return run

    def index_step(parent: str, source: Path, destination: Path) -> ArtifactTask:
        return ArtifactTask((parent,), (destination, destination.with_suffix(".gz.tbi")), lambda: pack_vcf(source, destination))

    def annotate_counts(kind, source, counts, target):
        if readcount_engine == "vatools":
            return command("vcf-readcount-annotator", "-s", sample, "-t", kind, "-o", target, source, counts, "RNA")
        return lambda: annotate_rna_readcounts(source, counts, sample, kind, target)

    def split_variants():
        from .vcf_decompose import decompose_vcf

        decompose_vcf(compressed, decomposed)

    def collect_counts():
        sites = rna_count_sites(decomposed, sample)
        for kind, destination in (("snv", snv_counts), ("indel", indel_counts)):
            regions = ((contig, pos, pos) for contig, positions in sites[kind].items() for pos in sorted(positions))
            write_readcounts(bam, reference, regions, destination, insertion_centric=kind == "indel")

    def expression():
        populated, total = annotate_expression(vcf, mapped, sample, intermediate,
                                               normalize_gene_ids=expression_id_mode == "normalized",
                                               reference=reference)
        write_status(evidence, {"case": case, "sample": sample, "variant_records": total, "with_gene_expression": populated})
        print(f"Gene expression mapped to {populated}/{total} variant records for {sample}", flush=True)

    steps = {}
    if gtf is not None:
        steps["expression_ids"] = ArtifactTask((), (mapped,), lambda: map_expression(tpm, gtf, output))
    steps["expression_vcf"] = ArtifactTask(("expression_ids",) if gtf else (), (intermediate, evidence), expression)
    steps["index_expression_vcf"] = index_step("expression_vcf", intermediate, compressed)
    if reference is not None and bam is not None:
        steps.update({
            "split_variants": ArtifactTask(("index_expression_vcf",),
                                           (decomposed, Path(f"{decomposed}.tbi")), split_variants),
            "rna_read_counts": ArtifactTask(("split_variants",), (snv_counts, indel_counts), collect_counts),
            "snv_read_counts": ArtifactTask(("rna_read_counts",), (snv_annotated,), annotate_counts(
                "snv", decomposed, snv_counts, snv_annotated,
            )),
            "indel_read_counts": ArtifactTask(("snv_read_counts",), (final,), annotate_counts(
                "indel", snv_annotated, indel_counts, final,
            )),
            "index_evidence_vcf": index_step("indel_read_counts", final, final_gz),
        })
    inputs = {path.resolve() for path in (vcf, tpm, gtf, reference, bam) if path is not None}
    if inputs.intersection(path.resolve() for step in steps.values() for path in step.outputs):
        raise ValueError("RNA evidence inputs and outputs must be in separate files")
    return steps


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--case", required=True)
    parser.add_argument("--tumor-sample")
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--tpm", type=Path, required=True)
    parser.add_argument("--gtf", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--rna-bam", type=Path)
    parser.add_argument("--readcount-engine", choices=("python", "vatools"), default="python")
    parser.add_argument("--expression-id-mode", choices=("original", "normalized"), default="original")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--refresh-inputs", action="store_true", help=argparse.SUPPRESS)


def launch(args) -> dict:
    paths = {key: value.absolute() if value is not None else None for key, value in {
        "vcf": args.vcf, "tpm": args.tpm, "gtf": args.gtf, "reference": args.reference, "bam": args.rna_bam,
    }.items()}
    output = args.output.resolve()
    engine = getattr(args, "readcount_engine", "python")
    expression_id_mode = getattr(args, "expression_id_mode", "original")
    steps = build_steps(args.case, output=output, tumor_sample=args.tumor_sample, readcount_engine=engine,
                        expression_id_mode=expression_id_mode, **paths)
    inputs = {name: {"path": str(path), "stamp": file_stamp(path)} for name, path in paths.items() if path is not None}
    if paths["bam"] is not None:
        bam = paths["bam"]
        bam_index = next((index for index in (bam.with_suffix(".bam.bai"), bam.with_suffix(".bai"),
                                              bam.with_suffix(".bam.csi")) if index.is_file()), None)
        fasta_index = Path(str(paths["reference"]) + ".fai")
        if bam_index is None or not fasta_index.is_file():
            raise ValueError("RNA read counts need indexes for the BAM and reference FASTA")
        for name, path in {"bam_index": bam_index, "fasta_index": fasta_index}.items():
            inputs[name] = {"path": str(path), "stamp": file_stamp(path)}
        tools = ("vcf-readcount-annotator",) if engine == "vatools" else ()
        for name in tools:
            executable = which(name)
            if executable is None:
                raise ValueError(f"Missing author tool: {name}")
            inputs[name] = {"path": executable, "stamp": file_stamp(Path(executable))}
    recipe_files = tuple(Path(__file__).with_name(name) for name in
                         ("rna_workflow.py", "table_steps.py", "task_graph.py", "rna_readcounts.py",
                          "vcf_decompose.py", "vcf_shards.py", "bam_readcounts.py"))
    identity = {"case": args.case, "tumor_sample": args.tumor_sample, "readcount_engine": engine,
                "expression_id_mode": expression_id_mode, "inputs": inputs,
                "implementation": {path.name: file_stamp(path) for path in recipe_files}}
    return execute_artifacts(steps, output / "rna-evidence.json", identity=identity,
                             refresh_inputs=getattr(args, "refresh_inputs", False))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    launch(parser.parse_args())


if __name__ == "__main__":
    main()
