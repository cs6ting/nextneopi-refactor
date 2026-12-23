"""Run the real tool graph from a trusted, completed Nextflow reference case.

This mode validates a fixed input and the Python scheduler's file handoffs. It
uses the recorded command expansions for the reference case and cannot plan a
new patient. Only reference resources and raw FASTQ enter the new graph.
"""

from collections import Counter, defaultdict
import csv
from dataclasses import asdict, dataclass
import fcntl
from graphlib import TopologicalSorter
from hashlib import sha256
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess

import yaml

from .application import ExecutionError, encode_json, read_json, time_now, write_atomic
from .config import IDENTIFIER, load_manifest, sha256_file
from .scientific_steps import choose_purity
from .task_graph import execute_graph


MODE = "reference-replay"
HLA = re.compile(r"(?<= )HLA-[ABC]\*\d{2,3}:\d{2,3}(?= )")
KEY_COLUMNS = (
    "Chromosome", "Start", "Stop", "Reference", "Variant", "Transcript",
    "HLA Allele", "Sub-peptide Position", "MT Epitope Seq", "WT Epitope Seq",
)
BINDING_COLUMN = "Median MT IC50 Score"


@dataclass
class Task:
    key: str
    name: str
    command: str
    wrapper: str
    parents: set[str]
    allele: str | None = None


@dataclass
class Plan:
    document: dict
    tasks: dict[str, Task]
    reads: dict[str, str]
    expected: dict[str, set[Path]]
    runtime: Path
    upstream: Path
    baseline: Path
    marker: Path
    output: Path
    workers: int
    case: str
    anchors: dict[str, str]


def config_document(config: Path) -> dict:
    result = yaml.safe_load(config.read_text(encoding="utf-8"))
    if not isinstance(result, dict):
        raise ValueError("配置必须是键值表")
    return result


def read_pairs(path: Path):
    case, = load_manifest(path)
    reads = {}
    for role in ("tumor", "normal"):
        lane, = getattr(case, role)
        if lane.read2 is None:
            raise ValueError("固定参考病例需要双端配对 DNA")
        for end, read in ((1, lane.read1), (2, lane.read2)):
            reads[role, end] = read
    return case, reads


def build_plan(config: Path) -> Plan:
    config = config.resolve()
    data = config_document(config)
    required = {"mode", "workflow", "case_manifest", "baseline", "reference_work", "runtime", "output", "workers"}
    if data.keys() != required or data["mode"] != MODE or data["workflow"] != "wes_dna_canonical":
        raise ValueError("参考复跑配置字段或工作流不匹配")
    workers = data["workers"]
    if type(workers) is not int or not 1 <= workers <= 16:
        raise ValueError("workers 必须是 1 至 16 的整数")

    def locate(field):
        value = data[field]
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{field} 必须是路径")
        result = (config.parent / value).resolve()
        if not re.fullmatch(r"/[A-Za-z0-9_./-]+", str(result)):
            raise ValueError(f"原版工作文件不支持此路径：{result}")
        return result

    baseline, upstream, runtime, output, manifest = (
        locate(key) for key in ("baseline", "reference_work", "runtime", "output", "case_manifest")
    )
    case, new_reads = read_pairs(manifest)
    ref_case, ref_reads = read_pairs(baseline / "dna_manifest.csv")
    if case.case_id != ref_case.case_id or any(
        new_reads[key].sha256 != read.sha256 for key, read in ref_reads.items()
    ):
        raise ValueError("该模式只接受参考病例 ID 及内容一致的四份 FASTQ")
    reads = {ref_reads[key].path: read.path for key, read in new_reads.items()}
    for path in [runtime / "bin/singularity", baseline / "MANIFEST.txt"]:
        if not path.is_file():
            raise ValueError(f"缺少参考运行资源：{path}")
    marker = runtime / "references/nextNEOpi_1.5/databases/iedb/.iedb_install_ok.chck"
    if not marker.is_file() or not marker.stat().st_size:
        raise ValueError("IEDB 工具尚未准备完成")

    upstream_key = re.compile(re.escape(str(upstream)) + r"/([a-f0-9]{2}/[a-f0-9]{30})(?![a-f0-9])")
    trace = baseline / "data/pipeline_info/icbi/nextNEOpi_trace.txt"
    tasks = {}
    with trace.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["status"] not in {"COMPLETED", "CACHED"} or row["exit"] != "0":
                raise ValueError("参考运行包含未完成的任务")
            if not re.fullmatch(r"[0-9a-f]{2}/[0-9a-f]{6}", row["hash"]):
                raise ValueError(f"无效的参考工作目录：{row['hash']}")
            source, = upstream.glob(row["hash"] + "*")
            key = source.relative_to(upstream).as_posix()
            command = (source / ".command.sh").read_text()
            wrapper = (source / ".command.run").read_text()
            name = row["name"].partition(" (")[0]
            allele = HLA.search(command).group() if name == "pVACseq" else None
            tasks[key] = Task(key, name, command, wrapper, set(upstream_key.findall(command + wrapper)) - {key}, allele)

    anchors = {}
    for name in ("get_vhla", "Ascat3", "Sequenza", "install_IEDB", "concat_pVACseq_files"):
        key, = (task.key for task in tasks.values() if task.name == name)
        anchors[name] = key
    value_parents = {anchors[name] for name in ("get_vhla", "Ascat3", "Sequenza")}
    for task in tasks.values():
        if task.allele:
            task.parents.update(value_parents)

    needed = set()
    pending = [anchors["concat_pVACseq_files"]]
    while pending:
        key = pending.pop()
        if key not in needed:
            if key not in tasks:
                raise ValueError(f"原版输入缺少生成它的任务：{key}")
            needed.add(key)
            pending.extend(tasks[key].parents)
    tasks = {key: task for key, task in tasks.items() if key in needed}
    tuple(TopologicalSorter({key: task.parents for key, task in tasks.items()}).static_order())
    expected = defaultdict(set)
    for task in tasks.values():
        for line in task.wrapper.splitlines():
            if line.lstrip().startswith("ln -s "):
                _, _, source, _ = shlex.split(line)
                match = upstream_key.match(source)
                if match:
                    artifact = source[match.end():].removeprefix("/")
                    if artifact:
                        expected[match.group(1)].add(Path(artifact))
    expected[anchors["get_vhla"]].add(Path(f"{case.case_id}_hlas.txt"))
    expected[anchors["Ascat3"]].add(Path(f"{case.case_id}_tumor.purityploidy.txt"))
    expected[anchors["Sequenza"]].add(Path(f"{case.case_id}_confints_CP.txt"))
    expected[anchors["concat_pVACseq_files"]].update(candidate_tables(case.case_id))
    document = {
        "mode": MODE,
        "workflow": data["workflow"],
        "config": str(config),
        "case": asdict(case),
        "baseline": str(baseline),
        "trace_sha256": sha256_file(trace),
        "iedb_marker_sha256": sha256_file(marker),
        "tasks": [
            {"key": t.key, "name": t.name, "parents": sorted(t.parents), "allele": t.allele,
             "template_sha256": sha256((t.command + "\0" + t.wrapper).encode()).hexdigest()}
            for t in sorted(tasks.values(), key=lambda task: task.key)
        ],
        "runtime": str(runtime),
        "reference_work": str(upstream),
        "workers": workers,
        "output": str(output),
    }
    return Plan(document, tasks, reads, expected, runtime, upstream, baseline, marker, output, workers, case.case_id, anchors)


def candidate_tables(case: str) -> tuple[Path, Path]:
    return tuple(Path(f"{case}_MHC_Class_I_{suffix}.tsv") for suffix in ("all_epitopes", "filtered"))


def prediction_inputs(plan: Plan, work: Path, allele: str) -> dict:
    hla_file = work / plan.anchors["get_vhla"] / f"{plan.case}_hlas.txt"
    raw_alleles = [line.strip() for line in hla_file.read_text().splitlines() if line.strip()]
    expected_alleles = {task.allele for task in plan.tasks.values() if task.allele}
    if set(raw_alleles) != expected_alleles:
        raise ValueError(f"实算 HLA 与固定样例任务的型别不同：{', '.join(raw_alleles)}")
    actual = next(item for item in raw_alleles if item == allele)

    purity, source = choose_purity(
        work / plan.anchors["Ascat3"] / f"{plan.case}_tumor.purityploidy.txt",
        work / plan.anchors["Sequenza"] / f"{plan.case}_confints_CP.txt",
    )
    return {"allele": actual, "purity": purity, "purity_source": source}


def check_outputs(plan: Plan, directory: Path, key: str) -> None:
    for relative in plan.expected.get(key, ()):
        if not (directory / relative).exists():
            raise ExecutionError(f"任务 {plan.tasks[key].name} 缺少产物 {relative}，目录 {directory}")


def do_task(plan: Plan, task: Task, run_dir: Path, attempt: int) -> str:
    work = run_dir / "work"
    directory = work / task.key
    checkpoint = directory / ".python-complete"
    if checkpoint.is_file() and all(
        (parent_checkpoint := work / parent / checkpoint.name).is_file()
        and parent_checkpoint.stat().st_mtime_ns <= checkpoint.stat().st_mtime_ns
        for parent in task.parents
    ):
        try:
            check_outputs(plan, directory, task.key)
        except ExecutionError:
            pass
        else:
            return "CACHED"
    if directory.exists():
        archived = run_dir / "attempts" / f"{attempt:04}" / "previous-work" / task.key
        archived.parent.mkdir(parents=True, exist_ok=True)
        directory.rename(archived)
    directory.mkdir(parents=True)
    if task.name == "install_IEDB":
        (directory / ".iedb_install_ok.chck").symlink_to(plan.marker)
    else:
        temporary = run_dir / "tmp"
        substitutions = {
            str(plan.upstream): str(work),
            str(plan.baseline): str(run_dir),
            str(plan.runtime / "runtime/pipeline-tmp"): str(temporary),
            **plan.reads,
        }

        def render(text):
            # Rebind paths in one pass so new paths cannot be remapped again.
            tokens = re.compile("|".join(re.escape(old) for old in sorted(substitutions, key=len, reverse=True)))
            return tokens.sub(lambda match: substitutions[match.group()], text)

        command, wrapper = render(task.command), render(task.wrapper)
        if task.allele:
            values = prediction_inputs(plan, work, task.allele)
            command = HLA.sub(values["allele"], command, count=1)
            command, count = re.subn(r"(?<=--tumor-purity )[^\s]+", values["purity"], command, count=1)
            if count != 1:
                raise ExecutionError("候选预测命令缺少纯度参数")
            write_atomic(directory / "prediction_inputs.json", encode_json(values))
        if "singularity exec " in wrapper:
            wrapper = wrapper.replace("singularity exec ", f"singularity exec -B {run_dir} ", 1)
        (directory / ".command.sh").write_text(command)
        (directory / ".command.run").write_text(wrapper)
        env = {**os.environ, "PATH": f"{plan.runtime / 'bin'}:{os.environ['PATH']}",
               "APPTAINER_TMPDIR": str(temporary)}
        with (directory / "python-launch.log").open("wb") as log:
            result = subprocess.run(["bash", ".command.run"], cwd=directory, env=env, stdout=log,
                                    stderr=subprocess.STDOUT, check=False)
        if result.returncode:
            raise ExecutionError(f"{task.name} 退出码 {result.returncode}，日志目录 {directory}")
    check_outputs(plan, directory, task.key)
    checkpoint.touch()
    return "SUCCEEDED"


def canonical_tsv(path: Path, required=()):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if not header or "" in header or len(set(header)) != len(header):
            raise ValueError(f"{path} 表头缺失或重复")
        if not set(required) <= set(header):
            raise ValueError(f"候选表缺少关键字段：{path}")
        order = sorted(range(len(header)), key=header.__getitem__)
        rows = []
        for row in reader:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"{path} 第 {reader.line_num} 行列数与表头不符")
            rows.append(tuple(row[i] for i in order))
        return sorted(header), rows


def compare_tsv(reference: Path, actual: Path) -> dict:
    original_cols, original_rows = canonical_tsv(reference, (*KEY_COLUMNS, BINDING_COLUMN))
    current_cols, current_rows = canonical_tsv(actual, (*KEY_COLUMNS, BINDING_COLUMN))

    def select(columns, rows, selected):
        indices = [columns.index(name) for name in selected]
        return (tuple(row[i] for i in indices) for row in rows)

    original_identity = list(select(original_cols, original_rows, KEY_COLUMNS))
    current_identity = list(select(current_cols, current_rows, KEY_COLUMNS))
    original_keys, new_keys = Counter(original_identity), Counter(current_identity)
    binding_fields = (*KEY_COLUMNS, BINDING_COLUMN)
    old_binding = Counter(select(original_cols, original_rows, binding_fields))
    new_binding = Counter(select(current_cols, current_rows, binding_fields))
    difference = {}
    if original_cols == current_cols:
        old, new = Counter(original_rows), Counter(current_rows)
        old_extra, new_extra = old - new, new - old
        difference["full_rows_only_reference"] = old_extra.total()
        difference["full_rows_only_python"] = new_extra.total()
        if original_keys == new_keys:
            grouped = []
            for remainder in (old_extra, new_extra):
                by_key = defaultdict(list)
                for row in remainder.elements():
                    key = tuple(row[original_cols.index(name)] for name in KEY_COLUMNS)
                    by_key[key].append(row)
                grouped.append(by_key)
            differing = Counter()
            numeric_difference = {}
            for key, old_rows in grouped[0].items():
                for lhs, rhs in zip(sorted(old_rows), sorted(grouped[1][key]), strict=True):
                    for name, a, b in zip(original_cols, lhs, rhs):
                        if a == b:
                            continue
                        differing[name] += 1
                        try:
                            delta = abs(float(a) - float(b))
                        except (TypeError, ValueError):
                            continue
                        if math.isfinite(delta):
                            numeric_difference[name] = max(numeric_difference.get(name, 0), delta)
            difference["differing_columns"] = dict(differing)
            difference["maximum_numeric_absolute_difference"] = numeric_difference

    return {
        "reference_rows": len(original_rows), "python_rows": len(current_rows),
        "identity_only_reference": (original_keys - new_keys).total(),
        "identity_only_python": (new_keys - original_keys).total(),
        "identity_order_exact": original_identity == current_identity,
        "binding_ic50_exact": old_binding == new_binding,
        "same_columns": original_cols == current_cols,
        **difference,
    }


def publish(plan: Plan, run_dir: Path, attempt_dir: Path) -> dict:
    directory = attempt_dir / "neoantigens" / plan.case
    directory.mkdir(parents=True)
    reference = plan.baseline / "data/analyses" / plan.case / "12_pVACseq/MHC_Class_I"
    source = run_dir / "work" / plan.anchors["concat_pVACseq_files"]
    comparison = {}
    for name, table in zip(("all", "filtered"), candidate_tables(plan.case)):
        actual = directory / table
        shutil.copyfile(source / table, actual)
        comparison[name] = compare_tsv(reference / table, actual)
    write_atomic(attempt_dir / "comparison.json", encode_json(comparison))
    return comparison


def execute(plan: Plan, run_dir: Path) -> dict:
    with (run_dir / ".lock").open("ab") as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ExecutionError(f"{run_dir.name} 已在执行") from exc
        history = run_dir / "attempts"
        history.mkdir(exist_ok=True)
        attempt = 1 + max((int(item.name) for item in history.iterdir() if item.name.isdecimal()), default=0)
        attempt_dir = history / f"{attempt:04}"
        attempt_dir.mkdir()
        (run_dir / "tmp").mkdir(exist_ok=True)
        status = {"run_id": run_dir.name, "attempt": attempt, "attempt_dir": str(attempt_dir),
                  "mode": MODE, "started_at": time_now(), "state": "RUNNING"}
        counts = Counter()
        completed = {}

        def report():
            status["cases"] = [{"case_id": plan.case, "state": status["state"], "task_counts": dict(counts)}]
            write_atomic(run_dir / "status.json", encode_json(status))
        report()

        def finished(key, result):
            completed[key] = {"name": plan.tasks[key].name}
            try:
                state = result.result()
            except Exception:
                counts["FAILED"] += 1
                completed[key]["state"] = "FAILED"
                raise
            counts[state] += 1
            completed[key]["state"] = state
            report()

        try:
            execute_graph({key: task.parents for key, task in plan.tasks.items()},
                          lambda key: do_task(plan, plan.tasks[key], run_dir, attempt), finished, plan.workers)
            results = publish(plan, run_dir, attempt_dir)
            status["comparison"] = results
            status["state"] = "SUCCEEDED" if all(
                r["same_columns"] and r["identity_only_reference"] == r["identity_only_python"] == 0
                and r["binding_ic50_exact"] for r in results.values()
            ) else "FAILED"
            status["acceptance"] = (
                "PARTIAL" if status["state"] == "SUCCEEDED" and any(
                    r.get("full_rows_only_python") or r.get("full_rows_only_reference") for r in results.values()
                ) else "PASS" if status["state"] == "SUCCEEDED" else "DIFFERENCE"
            )
        except (Exception, KeyboardInterrupt) as exc:
            status.update(state="INTERRUPTED" if isinstance(exc, KeyboardInterrupt) else "FAILED", error=str(exc))
            if isinstance(exc, KeyboardInterrupt):
                raise
        finally:
            write_atomic(attempt_dir / "tasks.json", encode_json(completed))
            status["finished_at"] = time_now()
            report()
            write_atomic(attempt_dir / "summary.json", encode_json(status))
        return status


def start(plan: Plan, run_id: str) -> dict:
    if not IDENTIFIER.fullmatch(run_id):
        raise ValueError("不合法的运行名称")
    run_dir = plan.output / run_id
    run_dir.mkdir(parents=True)
    content = encode_json(plan.document)
    write_atomic(run_dir / "plan.json", content)
    write_atomic(run_dir / "run.json", encode_json({
        "mode": MODE, "config": plan.document["config"], "plan_sha256": sha256(content).hexdigest(),
    }))
    return execute(plan, run_dir)


def resume(run_dir: Path, metadata: dict) -> dict:
    plan = build_plan(Path(metadata["config"]))
    current = sha256(encode_json(plan.document)).hexdigest()
    if current != metadata["plan_sha256"] or sha256_file(run_dir / "plan.json") != current:
        raise ValueError("参考任务、配置或输入已变更")
    return execute(plan, run_dir)
