"""Run lifecycle and publishing, independent of the scheduling engine."""

from collections import Counter
from dataclasses import asdict
from datetime import datetime, timezone
import fcntl
from hashlib import sha256
import json
from pathlib import Path
from uuid import uuid4

from .backends import ExecutionBackend, Fault
from .config import IDENTIFIER, load_config
from .models import ExecutionPlan, TaskResult
from .workflows import build_plan


class ExecutionError(RuntimeError):
    """The backend could not complete an execution attempt."""


def encode_json(value: dict) -> bytes:
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, default=str) + "\n").encode()


def plan_document(plan: ExecutionPlan) -> dict:
    config = plan.config
    simulation = {"purity": config.simulated_purity, "empty_candidate_cases": config.empty_candidate_cases}
    if config.candidate_profiles:
        simulation["candidate_profiles"] = {case: asdict(profile) for case, profile in config.candidate_profiles.items()}
    return {
        "workflow": config.workflow,
        "recipe_version": plan.recipe_version,
        "mode": "demo",
        "backend": "pydra-local",
        "workers": config.workers,
        "max_attempts": config.max_attempts,
        "config": str(config.source),
        "case_manifest": str(config.manifest),
        "output": str(config.output),
        "reference_id": config.reference_id,
        "simulation": simulation,
        "cases": [asdict(case) for case in config.cases],
        "tasks": [dict(asdict(step), implementation="demo") for step in plan.steps],
    }


def write_atomic(path: Path, content: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid4().hex}.tmp")
    try:
        temporary.write_bytes(content)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def time_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def publish_attempt(
    attempt_dir: Path, results: list[TaskResult], previous: dict, header: dict,
) -> dict:
    previous_tasks = {
        (case["case_id"], task["task"]): task
        for case in previous.get("cases", []) for task in case["tasks"]
        if task["state"] in {"SUCCEEDED", "CACHED"}
    }
    tasks_by_case = {}
    for result in results:
        case_id = result.case_id
        task_dir = attempt_dir / "tasks" / case_id
        path = task_dir / f"{result.task}.json"
        record = {"mode": "demo", **asdict(result)}
        write_atomic(path, encode_json(record))

        prior = previous_tasks.get((case_id, result.task))
        cached = result.state == "SUCCEEDED" and prior and prior["execution_id"] == result.execution_id
        tasks_by_case.setdefault(case_id, []).append({
            "task": result.task,
            "state": "CACHED" if cached else result.state,
            "execution_id": result.execution_id,
            "artifact_status": result.artifact_status,
            "artifact": str(path.relative_to(attempt_dir)),
            "attempts": [] if cached else result.attempts,
            "message": result.message,
        })
        if result.task == "predict" and result.state == "SUCCEEDED":
            candidate_dir = attempt_dir / "neoantigens" / case_id
            for label in ("all", "filtered"):
                rows = ["synthetic_candidate_id", *result.payload[f"{label}_ids"]]
                write_atomic(candidate_dir / f"demo_canonical_{label}.tsv", ("\n".join(rows) + "\n").encode())
        if result.task == "report" and result.state == "SUCCEEDED":
            write_atomic(attempt_dir / "reports" / case_id / "demo_summary.json", encode_json(result.payload))

    cases = []
    for case_id, tasks in tasks_by_case.items():
        counts = Counter(task["state"] for task in tasks)
        state = "FAILED" if counts["FAILED"] or counts["SKIPPED"] else "SUCCEEDED"
        cases.append({"case_id": case_id, "state": state, "task_counts": dict(counts), "tasks": tasks})

    failures = sum(case["state"] == "FAILED" for case in cases)
    if failures == 0:
        state = "SUCCEEDED"
    elif failures == len(cases):
        state = "FAILED"
    else:
        state = "PARTIAL_SUCCESS"
    return {**header, "state": state, "finished_at": time_now(), "cases": cases}


def execute_attempt(
    backend: ExecutionBackend, plan: ExecutionPlan, run_dir: Path, plan_id: str, fault: Fault | None,
) -> dict:
    with (run_dir / ".lock").open("a+b") as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ExecutionError(f"{run_dir.name} 已在执行") from exc
        history = run_dir / "attempts"
        history.mkdir(exist_ok=True)
        attempts = sorted(
            (entry for entry in history.iterdir() if entry.is_dir() and entry.name.isdecimal()),
            key=lambda entry: int(entry.name),
        )
        index = int(attempts[-1].name) + 1 if attempts else 1
        previous = {}
        for older in reversed(attempts):
            status_path = older / "summary.json"
            if status_path.is_file():
                previous = read_json(status_path)
                if previous.get("cases"):
                    break
        attempt_dir = history / f"{index:04d}"
        attempt_dir.mkdir()

        header = {
            "run_id": run_dir.name, "plan_sha256": plan_id, "attempt": index,
            "attempt_dir": str(attempt_dir), "mode": "demo", "started_at": time_now(),
            "fault": fault,
        }
        write_atomic(run_dir / "status.json", encode_json({**header, "state": "RUNNING", "cases": []}))
        error = None
        try:
            results = backend.execute(plan, run_dir / ".pydra-cache", plan_id, fault)
            summary = publish_attempt(attempt_dir, results, previous, header)
        except (Exception, KeyboardInterrupt) as exc:
            error = exc
            state = "INTERRUPTED" if isinstance(exc, KeyboardInterrupt) else "BACKEND_ERROR"
            summary = {**header, "state": state, "finished_at": time_now(), "error": str(exc), "cases": []}
        write_atomic(attempt_dir / "summary.json", encode_json(summary))
        write_atomic(run_dir / "status.json", encode_json(summary))
        if isinstance(error, KeyboardInterrupt):
            raise error
        if error is not None:
            raise ExecutionError(f"运行记录已保存到 {run_dir}。{error}") from error
        return summary


def start_run(backend: ExecutionBackend, plan: ExecutionPlan, run_id: str, fault: Fault | None) -> dict:
    if not IDENTIFIER.fullmatch(run_id):
        raise ValueError("--run-id 应以字母或数字开头，最多 64 位，可含连字符和下划线")
    run_dir = plan.config.output / run_id
    try:
        run_dir.mkdir(parents=True, exist_ok=False)
    except FileExistsError as exc:
        raise ValueError(f"运行目录已存在：{run_dir}。续跑请用 resume。") from exc
    content = encode_json(plan_document(plan))
    write_atomic(run_dir / "plan.json", content)
    plan_id = sha256(content).hexdigest()
    write_atomic(run_dir / "run.json", encode_json({"config": str(plan.config.source), "plan_sha256": plan_id}))
    return execute_attempt(backend, plan, run_dir, plan_id, fault)


def resume_run(backend: ExecutionBackend, run_dir: Path) -> dict:
    metadata = read_json(run_dir / "run.json")
    if sha256((run_dir / "plan.json").read_bytes()).hexdigest() != metadata["plan_sha256"]:
        raise ValueError("原运行的 plan.json 校验失败")
    plan = build_plan(load_config(Path(metadata["config"])))
    plan_id = sha256(encode_json(plan_document(plan))).hexdigest()
    if plan_id != metadata["plan_sha256"]:
        raise ValueError("配置、输入或工作流已变更，请使用新 run ID 重新执行")
    return execute_attempt(backend, plan, run_dir, plan_id, None)
