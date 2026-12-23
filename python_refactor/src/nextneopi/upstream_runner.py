"""Dispatch a prepared input batch to a configured upstream Nextflow installation."""

import fcntl
import os
from pathlib import Path
import re
from shutil import copyfile, which
import subprocess

from .application import ExecutionError, encode_json, read_json, time_now, write_atomic
from .config import sha256_file
from .dna_workflow import BWA_SOURCES, MARK_SOURCES
from .upstream_inputs import InputBatch
from .upstream_ports import patch_process, port_additional_steps, port_dna_workflow, port_prediction_workflow, PVAC_PROCESS, PYTHON


NEXTFLOW_VERSION = "22.10.8"
PVAC_MODULES = (
    "__init__.py", "aggregate_candidates.py", "candidate_filter.py", "coding_sequence.py", "peptide_fasta.py",
    "peptide_properties.py", "pvac_runtime.py", "pvac_scheduler.py", "pvac_models.py", "pvac_inputs.py", "pvac_scores.py",
    "pvac_reports.py", "pvac_reference.py", "protein_search.py", "splice_peptides.py", "splice_inputs.py", "cis_splice.py",
    "splice_junctions.py",
)
WORKFLOW_V1_MODULES = (*PVAC_MODULES, "table_steps.py")
WORKFLOW_V2_MODULES = (*WORKFLOW_V1_MODULES, "dna_steps.py", "decision_steps.py", "scientific_steps.py")
WORKFLOW_V3_MODULES = (*WORKFLOW_V2_MODULES, "task_graph.py", "rna_workflow.py", "protein_evidence.py", "mutational_burden.py")
WORKFLOW_V4_MODULES = (*WORKFLOW_V3_MODULES, "prediction_workflow.py")
WORKFLOW_V5_MODULES = (*WORKFLOW_V4_MODULES, "dna_workflow.py")
WORKFLOW_MODULES = (*WORKFLOW_V5_MODULES, "genome_intervals.py", "bqsr.py", "bqsr_estimate.py", "bqsr_gather.py",
                    "unaligned_bam.py", "alignment_tags.py", "duplicate_marking.py", "sambamba_order.py", *MARK_SOURCES,
                    "alignment_merge.py", "alignment_order.py", "alignment_coverage.py", "alignment_flagstat.py",
                    "coordinate_order.py", *BWA_SOURCES)
WORKFLOW_PROFILE = "workflow-v6"
STAGED_PROFILES = {
    "pvacseq": PVAC_MODULES, "workflow": WORKFLOW_V1_MODULES,
    "workflow-v2": WORKFLOW_V2_MODULES, "workflow-v3": WORKFLOW_V3_MODULES,
    "workflow-v4": WORKFLOW_V4_MODULES, "workflow-v5": WORKFLOW_V5_MODULES, WORKFLOW_PROFILE: WORKFLOW_MODULES,
}
EXPRESSION_PROCESS = "process add_geneID {"


def stage_python(pipeline: Path, output: Path, *, workflow: bool) -> tuple[Path, dict]:
    runtime = output / "python_pvacseq"
    prefix = "    " + PYTHON
    script = pipeline.read_text(encoding="utf-8")
    if workflow:
        script = port_dna_workflow(script, runtime)
        script = port_prediction_workflow(script, runtime)
        script = port_prediction_workflow(script, runtime, splice=True)
        script = patch_process(script, EXPRESSION_PROCESS, runtime, {
            "    NameToID.py -i ${tpm} -a ${AnnoFile} -o .":
                prefix + 'table_steps map-expression --tpm "${tpm}" --annotation "${AnnoFile}"',
        })
        script = port_additional_steps(script, runtime)
    else:
        script = patch_process(script, PVAC_PROCESS, runtime, {
            "    pvacseq run ": prefix + "pvac_runtime run ",
        })
    package = runtime / "nextneopi"
    package.mkdir(parents=True)
    hashes = {}
    for filename in WORKFLOW_MODULES if workflow else PVAC_MODULES:
        copyfile(Path(__file__).with_name(filename), package / filename)
        hashes[filename] = sha256_file(package / filename)

    staged = output / "nextneopi_source"
    staged.mkdir()
    for sibling in pipeline.parent.iterdir():
        if sibling.name != pipeline.name and not sibling.name.startswith(".") and not output.is_relative_to(sibling):
            (staged / sibling.name).symlink_to(sibling)
    destination = staged / pipeline.name
    destination.write_text(script, encoding="utf-8")
    return destination, {
        "profile": WORKFLOW_PROFILE if workflow else "pvacseq",
        "source_sha256": sha256_file(pipeline),
        "staged_script_sha256": sha256_file(destination),
        "modules_sha256": hashes,
    }


def launch(
    batch: InputBatch, output: Path, pipeline: Path, config: Path, nextflow: str,
    profile: str, accepted_license: bool, disable_tcr: bool, *, python_pvacseq: bool = False,
    python_workflow: bool = False, disable_cnvkit: bool = False, full_output: bool = False,
) -> int:
    pipeline, config, output = pipeline.resolve(), config.resolve(), output.resolve()
    if not accepted_license:
        raise ValueError("请在确认上游许可证后传入 --accept-license。")
    if not pipeline.is_file() or not config.is_file():
        raise ValueError("需要存在的上游 nextNEOpi 脚本和 Nextflow 配置。")
    if not re.fullmatch(r"[A-Za-z0-9_-]+(?:,[A-Za-z0-9_-]+)*", profile):
        raise ValueError("--profile 需要逗号分隔的 Nextflow 配置名称。")
    executable = which(nextflow)
    if executable is None:
        raise ValueError("找不到 Nextflow，请用 --nextflow 指定已配置的启动程序。")

    output.mkdir(parents=True, exist_ok=False)
    batch.write(output)
    extension = None
    if python_pvacseq or python_workflow:
        pipeline, extension = stage_python(pipeline, output, workflow=python_workflow)
    command = [
        str(Path(executable).resolve()), "run", str(pipeline), "-config", str(config), "-profile", profile,
        "-params-file", str(output / "params.json"), "-w", str(output / "work"),
        "--outputDir", str(output / "results"), "--accept_license",
    ]
    if disable_tcr:
        command.extend(["--TCR", "false"])
    if disable_cnvkit:
        command.extend(["--CNVkit", "false"])
    if full_output:
        command.extend(["--fullOutput", "true"])
    document = {"mode": "upstream-nextflow", "version": NEXTFLOW_VERSION, "command": command, "started_at": time_now()}
    if extension is not None:
        document["python_pvacseq"] = extension
    with (output / ".nextflow-run.lock").open("ab") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        return execute(output, document, output / "nextflow.log")


def execute(output: Path, document: dict, log: Path) -> int:
    marker = output / "execution.json"
    document = {**document, "log": str(log)}
    write_atomic(marker, encode_json({**document, "state": "RUNNING"}))
    try:
        with log.open("xb") as stream:
            result = subprocess.run(document["command"], cwd=output, env={**os.environ, "NXF_VER": NEXTFLOW_VERSION},
                                    stdout=stream, stderr=subprocess.STDOUT)
        exit_code = result.returncode
        if exit_code in {-2, -15, 130, 143}:
            exit_code, state = 130, "INTERRUPTED"
        else:
            state = "SUCCEEDED" if exit_code == 0 else "FAILED"
    except KeyboardInterrupt:
        exit_code, state = 130, "INTERRUPTED"
    except OSError as exc:
        write_atomic(marker, encode_json({**document, "state": "FAILED", "finished_at": time_now(), "error": str(exc)}))
        raise
    write_atomic(marker, encode_json({**document, "state": state, "finished_at": time_now(), "exit_code": exit_code}))
    return exit_code


def resume(output: Path) -> int:
    output = output.resolve()
    with (output / ".nextflow-run.lock").open("ab") as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ExecutionError(f"{output.name} 已在运行") from exc
        previous = read_json(output / "execution.json")
        if previous.get("mode") != "upstream-nextflow" or previous.get("version") != NEXTFLOW_VERSION:
            raise ValueError("目录没有兼容的上游运行记录")
        if previous.get("state") not in {"FAILED", "INTERRUPTED"}:
            raise ValueError("仅可续跑已中断或失败的上游运行")
        command = previous["command"]
        if (len(command) < 3 or command[1] != "run" or "--outputDir" not in command
                or command[command.index("--outputDir") + 1:][:1] != [str(output / "results")]):
            raise ValueError("运行记录中的输出目录或启动命令不匹配")
        if extension := previous.get("python_pvacseq"):
            package = output / "python_pvacseq/nextneopi"
            expected = extension["modules_sha256"]
            staged_digest = extension.get("staged_script_sha256")
            modules = STAGED_PROFILES.get(extension.get("profile", "pvacseq"))
            if (modules is None or set(expected) != set(modules)
                    or any(sha256_file(package / filename) != digest for filename, digest in expected.items())
                    or (staged_digest and staged_digest != sha256_file(Path(command[2])))):
                raise ValueError("本次运行的 Python pVACseq 模块或上游副本已变更")
        command = command.copy()
        if "-resume" not in command:
            command.insert(3, "-resume")
        attempt = previous.get("attempt", 1) + 1
        current = {key: previous[key] for key in ("mode", "version", "python_pvacseq") if key in previous}
        current.update(command=command, started_at=time_now(), attempt=attempt)
        return execute(output, current, output / f"nextflow.resume-{attempt:02}.log")
