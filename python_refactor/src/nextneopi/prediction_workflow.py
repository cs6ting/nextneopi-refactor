"""Schedule peptide predictions per HLA allele and merge the completed tables per case."""

import argparse
from functools import partial
import json
import os
from pathlib import Path
import re
import shlex
from shutil import copyfile
import subprocess
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory

from .hla_order import order_record, replay_order
from .splice_inputs import annotated_keys, junction_keys
from .table_steps import merge_candidate_tables
from .task_graph import ArtifactTask, execute_artifacts, file_stamp, write_status


PREDICTION_HASH_SEED = "0"
MHC_CLASSES = ("MHC_Class_I", "MHC_Class_II")
TABLES = ("filtered", "all_epitopes")
SUMMARY = "prediction-summary.json"
SPLICE_SUMMARY = "splice-prediction-summary.json"
NO_SUPPORTED_JUNCTIONS = b"The RegTools junctions TSV file doesn't contain any splice sites supported by pVACsplice. Aborting."
NO_MATCHING_SPLICE_TRANSCRIPTS = b"Combined dataset is empty. Aborting."


class PredictionFailed(RuntimeError):
    def __init__(self, returncode: int, log: str):
        self.returncode = returncode
        super().__init__(f"pVACseq exited with {returncode}. See {log}")


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--case", required=True)
    parser.add_argument("--tumor-sample-name", help="Tumor sample column in the input VCF, defaults to CASE_tumor")
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--phased-vcf", type=Path)
    parser.add_argument("--splice-junctions", type=Path)
    parser.add_argument("--splice-peptide-engine", choices=("pvactools", "python"), default="python")
    parser.add_argument("--deepimmuno-assets", type=Path)
    parser.add_argument("--mhcflurry-assets", type=Path)
    parser.add_argument("--mhcnuggets-assets", type=Path)
    parser.add_argument("--bigmhc-assets", type=Path)
    parser.add_argument("--bigmhc-reference-fasta", type=Path)
    parser.add_argument("--netmhcstabpan-assets", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--gtf", type=Path)
    parser.add_argument("--hla-file", required=True, type=Path)
    parser.add_argument("--algorithms", required=True)
    parser.add_argument("--hla-merge-order", type=json.loads, help="Validated HLA order record for pVACseq")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--refresh-inputs", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("pvacseq_options", nargs=argparse.REMAINDER)


def identity_files(paths: tuple[Path, ...]) -> dict:
    files = {}
    for path in paths:
        files[str(path.absolute())] = file_stamp(path)
        for suffix in (".tbi", ".csi"):
            index = path.with_name(path.name + suffix)
            if index.is_file():
                files[str(index.absolute())] = file_stamp(index)
    return files


def run_allele(
    command: list[str], tail: list[str], sample: str, directory: Path, tables: dict[str, dict[str, Path]], receipt: Path,
    splice_preparation: Path | None = None,
) -> None:
    if splice_preparation is not None:
        reason = json.loads(splice_preparation.read_text(encoding="utf-8"))["empty_reason"]
        if reason:
            (directory / "prediction.log").write_text(reason + "\n", encoding="utf-8")
            for paths in tables.values():
                for path in paths.values():
                    path.write_bytes(b"")
            write_status(receipt, {"classes": [], "exit_code": 0, "no_supported_junctions": True})
            return

    emitted = []
    unsupported_junctions = False
    with TemporaryDirectory(prefix="prediction-", dir=directory) as temporary, (directory / "prediction.log").open("wb") as log:
        root = Path(temporary)
        # The pVACtools model adapters deduplicate peptide batches with sets.
        # Stable iteration order prevents batch-dependent score drift.
        env = dict(os.environ, PYTHONHASHSEED=PREDICTION_HASH_SEED)
        result = subprocess.run([*command, str(root), *tail], stdout=log, stderr=subprocess.STDOUT,
                                check=False, env=env)
        # The author workflow allows pVACsplice to finish without emitting a
        # pair of tables. Record tool errors separately from empty success.
        if result.returncode and not tail:
            raise PredictionFailed(result.returncode, log.name)
        if tail and result.returncode == 1:
            log.flush()
            with Path(log.name).open("rb") as recorded:
                recorded.seek(max(recorded.seek(0, 2) - 4096, 0))
                last_line = recorded.read().rstrip().splitlines()[-1:]
                unsupported_junctions = last_line in ([NO_SUPPORTED_JUNCTIONS], [NO_MATCHING_SPLICE_TRANSCRIPTS])
        for mhc, by_kind in tables.items():
            sources = {kind: root / mhc / f"{sample}.{kind}.tsv" for kind in by_kind}
            present = [path.is_file() for path in sources.values()]
            if not result.returncode and any(present) and not all(present):
                raise RuntimeError(f"pVACseq produced an incomplete pair of {mhc} tables. See {log.name}")
            if all(present):
                emitted.append(mhc)
                for kind, path in by_kind.items():
                    copyfile(sources[kind], path)
            else:
                for path in by_kind.values():
                    path.touch()
    write_status(receipt, {"classes": emitted, "exit_code": result.returncode,
                           "no_supported_junctions": unsupported_junctions and not emitted})


def prepare_splice_inputs(junctions: Path, vcf: Path, gtf: Path, sample: str, options: list[str], receipt: Path) -> None:
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument("-j", "--junction-score", type=int, default=10)
    parser.add_argument("-v", "--variant-distance", type=int, default=100)
    parser.add_argument("--biotypes", default="protein_coding")
    parser.add_argument("--pass-only", action="store_true")
    parser.add_argument("-g", "--save-gtf", action="store_true")
    settings, _ = parser.parse_known_args(options)
    if settings.save_gtf:
        write_status(receipt, {"empty_reason": None})
        return

    variants = annotated_keys(vcf, sample, pass_only=settings.pass_only)
    candidate_junctions = junction_keys(junctions, gtf, score=settings.junction_score, distance=settings.variant_distance,
                                       biotypes=tuple(settings.biotypes.split(",")))
    eligible_variants = set(variants)
    matches = sum(key in eligible_variants for _, key in candidate_junctions)
    reason = None
    if not candidate_junctions:
        reason = NO_SUPPORTED_JUNCTIONS.decode()
    elif not matches:
        reason = NO_MATCHING_SPLICE_TRANSCRIPTS.decode()
    write_status(receipt, {"empty_reason": reason, "junction_keys": len(candidate_junctions),
                           "variant_keys": len(variants), "matched_junction_keys": matches})


def merge_alleles(case: str, tables: dict, receipts: dict[str, Path], merged: dict, summary: Path,
                  *, order: dict | None = None) -> None:
    results = {allele: json.loads(path.read_text(encoding="utf-8")) for allele, path in receipts.items()}
    emitted = {allele: record["classes"] for allele, record in results.items()}
    unsupported_junctions = [allele for allele, record in results.items() if record.get("no_supported_junctions")]
    errors = {allele: record["exit_code"] for allele, record in results.items()
              if record["exit_code"] and allele not in unsupported_junctions}
    # The first tied row wins. Never let scheduler completion or JSON key
    # iteration decide the order, including after a partial cache restore.
    names = sorted(emitted) if order is None else replay_order(list(emitted), order, case, "pvacseq")
    classes = {}
    for mhc, by_kind in merged.items():
        contributing = [allele for allele in names if mhc in emitted[allele]]
        if contributing:
            classes[mhc] = contributing
        for kind, path in by_kind.items():
            if contributing:
                merge_candidate_tables([tables[allele][mhc][kind] for allele in contributing], path)
            else:
                path.touch()
    report = {"case": case, "state": "REVIEW_REQUIRED" if errors else "SUCCEEDED",
              "alleles": emitted, "classes": classes, "tool_errors": errors}
    report["hla_merge_order"] = order_record(names, case, "pvacseq")
    if unsupported_junctions:
        report["no_supported_junctions"] = unsupported_junctions
    write_status(summary, report)


def table_paths(root: Path, sample: str, *, per_allele: bool = False) -> dict[str, dict[str, Path]]:
    tables = {}
    for mhc in MHC_CLASSES:
        prefix = f"{sample}." if per_allele else f"{sample}_{mhc}_"
        tables[mhc] = {kind: root / mhc / f"{prefix}{kind}.tsv" for kind in TABLES}
    return tables


def launch(args: argparse.Namespace) -> dict:
    output = args.output.resolve()
    case = args.case
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", case):
        raise ValueError(f"Invalid case: {case!r}")
    alleles = sorted({line.strip() for line in args.hla_file.read_text(encoding="utf-8").splitlines() if line.strip()})
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9*:+_.-]*", allele) for allele in alleles):
        raise ValueError(f"Invalid HLA allele in {args.hla_file}")
    order = getattr(args, "hla_merge_order", None)
    if order is not None:
        replay_order(alleles, order, case, "pvacseq")  # reject stale records before running predictors
    algorithms = shlex.split(args.algorithms)
    if not algorithms:
        raise ValueError("Provide at least one pVACseq prediction algorithm")
    options = list(args.pvacseq_options)
    if options and options[0] == "--":
        options.pop(0)
    inputs = [args.vcf, args.hla_file]
    if (deepimmuno_assets := getattr(args, "deepimmuno_assets", None)) is not None:
        from .deepimmuno import asset_files

        inputs.extend(asset_files(deepimmuno_assets))
        options.extend(("--deepimmuno-assets", str(deepimmuno_assets.absolute())))
    if (mhcflurry_assets := getattr(args, "mhcflurry_assets", None)) is not None:
        from .mhcflurry_native import asset_files as flurry_assets

        inputs.extend(flurry_assets(mhcflurry_assets))
        options.extend(("--mhcflurry-assets", str(mhcflurry_assets.absolute())))
    if (mhcnuggets_assets := getattr(args, "mhcnuggets_assets", None)) is not None:
        from .mhcnuggets_native import asset_files as nuggets_assets

        inputs.extend(nuggets_assets(mhcnuggets_assets))
        options.extend(("--mhcnuggets-assets", str(mhcnuggets_assets.absolute())))
    if (bigmhc_assets := getattr(args, "bigmhc_assets", None)) is not None:
        from .bigmhc_native import asset_files as bigmhc_files

        inputs.extend(bigmhc_files(bigmhc_assets))
        options.extend(("--bigmhc-assets", str(bigmhc_assets.absolute())))
        if (reference_fasta := getattr(args, "bigmhc_reference_fasta", None)) is not None:
            inputs.append(reference_fasta)
            options.extend(("--bigmhc-reference-fasta", str(reference_fasta.absolute())))
    if (netmhcstabpan_assets := getattr(args, "netmhcstabpan_assets", None)) is not None:
        from .netmhcstabpan import asset_files as stability_assets

        inputs.extend(stability_assets(netmhcstabpan_assets))
        options.extend(("--netmhcstabpan-assets", str(netmhcstabpan_assets.absolute())))
    splice_inputs = (args.splice_junctions, args.reference, args.gtf)
    splice = any(path is not None for path in splice_inputs)
    if splice and (not all(splice_inputs) or args.phased_vcf is not None):
        raise ValueError("pVACsplice requires --splice-junctions, --reference and --gtf together")
    if splice:
        inputs.extend(splice_inputs)
        tail = [str(path.absolute()) for path in (args.vcf, args.reference, args.gtf)]
        splice_engine = getattr(args, "splice_peptide_engine", "python")
        if deepimmuno_assets is not None and splice_engine != "python":
            raise ValueError("Local DeepImmuno scoring requires the Python splice workflow")
        if mhcflurry_assets is not None and splice_engine != "python":
            raise ValueError("Local MHCflurry scoring requires the Python splice workflow")
        if mhcnuggets_assets is not None and splice_engine != "python":
            raise ValueError("Local MHCnuggets scoring requires the Python splice workflow")
        if bigmhc_assets is not None and splice_engine != "python":
            raise ValueError("Local BigMHC scoring requires the Python splice workflow")
        if netmhcstabpan_assets is not None and splice_engine != "python":
            raise ValueError("Local NetMHCstabpan scoring requires the Python splice workflow")
        predictor = ([sys.executable, "-m", "nextneopi.pvac_runtime", "splice", "run"]
                     if splice_engine == "python" else ["pvacsplice", "run"])
        variants = args.splice_junctions
    else:
        tail = []
        predictor = [sys.executable, "-m", "nextneopi.pvac_runtime", "run"]
        variants = args.vcf
    if args.phased_vcf is not None:
        inputs.append(args.phased_vcf)
        options.extend(("-p", str(args.phased_vcf.absolute())))
    sample = args.tumor_sample_name if args.tumor_sample_name is not None else case + "_tumor"
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample):
        raise ValueError(f"Invalid tumor sample name: {sample!r}")
    work = output / ("splice-prediction-work" if splice else "prediction-work")
    summary_name = SPLICE_SUMMARY if splice else SUMMARY
    tables, receipts, tasks = {}, {}, {}
    preparation = work / "splice-inputs.json" if splice and alleles else None
    if preparation is not None:
        tasks["splice-inputs"] = ArtifactTask(
            (), (preparation,), partial(prepare_splice_inputs, args.splice_junctions, args.vcf, args.gtf,
                                        sample, options, preparation),
        )
    for index, allele in enumerate(alleles, start=1):
        name = f"allele-{index:03}"
        directory = work / name
        by_class = tables[allele] = table_paths(directory, sample, per_allele=True)
        receipt = receipts[allele] = directory / "outputs.json"
        command = [*predictor, *options, str(variants.absolute()), sample, allele, *algorithms]
        tasks[name] = ArtifactTask(
            ("splice-inputs",) if preparation else (),
            (receipt, *(path for by_kind in by_class.values() for path in by_kind.values())),
            partial(run_allele, command, tail, sample, directory, by_class, receipt, preparation),
        )
    merged = table_paths(work / "merged", case)
    receipt = work / "merged" / summary_name
    tasks["merge"] = ArtifactTask(
        tuple(tasks), (receipt, *(path for by_kind in merged.values() for path in by_kind.values())),
        partial(merge_alleles, case, tables, receipts, merged, receipt, order=order),
    )
    execute_artifacts(tasks, work / "prediction-execution.json", workers=args.workers, refresh_inputs=args.refresh_inputs, identity={
        "case": case, "inputs": identity_files(tuple(inputs)), "alleles": alleles,
        "hla_merge_order": order,
        **({"tumor_sample_name": sample} if args.tumor_sample_name is not None else {}),
        "algorithms": algorithms, "options": options, "prediction_hash_seed": PREDICTION_HASH_SEED,
        **({"splice_peptide_engine": splice_engine} if splice else {}),
        "implementation": {module: file_stamp(Path(__file__).with_name(module)) for module in (
            "prediction_workflow.py", "hla_order.py", "pvac_runtime.py", "pvac_scheduler.py", "pvac_models.py", "deepimmuno.py",
            "mhcflurry_native.py", "mhcnuggets_native.py", "bigmhc_native.py", "bigmhc_assets.py", "bigmhc_release.py",
            "netmhcstabpan.py", "pvac_reference.py",
            "protein_search.py", "candidate_filter.py", "peptide_fasta.py", "peptide_properties.py",
            "aggregate_candidates.py", "pvac_inputs.py", "pvac_scores.py", "pvac_reports.py", "table_steps.py",
            "splice_inputs.py", "cis_splice.py", "splice_peptides.py", "coding_sequence.py",
        )},
    })
    summary = json.loads(receipt.read_text(encoding="utf-8"))
    for mhc, by_kind in merged.items():
        for source in by_kind.values():
            destination = output / mhc / source.name
            if mhc not in summary["classes"]:
                destination.unlink(missing_ok=True)
                continue
            destination.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(dir=destination.parent, delete=False) as stream:
                temporary = Path(stream.name)
                try:
                    stream.close()
                    copyfile(source, temporary)
                    temporary.replace(destination)
                finally:
                    temporary.unlink(missing_ok=True)
    write_status(output / summary_name, summary)
    for allele in summary["tool_errors"]:
        receipts[allele].unlink()
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    try:
        launch(parser.parse_args())
    except PredictionFailed as error:
        print(error, file=sys.stderr)
        sys.exit(error.returncode if error.returncode > 0 else 128 - error.returncode)
