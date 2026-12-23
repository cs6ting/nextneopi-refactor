"""Loopback web console and JSON API for a server-selected workflow config."""

import argparse
import csv
import fcntl
import json
import sqlite3
from collections import Counter
from concurrent.futures import Future, ProcessPoolExecutor
from dataclasses import dataclass
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from multiprocessing import get_context
from pathlib import Path
from shutil import copyfileobj
from signal import SIG_IGN, SIGINT, signal
from tempfile import TemporaryDirectory
from threading import Lock
from urllib.parse import parse_qs, urlsplit
from uuid import uuid4

from yaml import YAMLError

from .agent_effect import agent_effect
from .application import encode_json, read_json, resume_run, start_run, time_now
from .backends import PydraLocalBackend
from .blind_review import blind_csv, blind_review
from .config import IDENTIFIER, load_config
from .evidence_assistant import MAX_QUESTION, answer
from .evidence_tables import revision
from .mlx_agent import MLXModel
from .models import ExecutionPlan
from .orchestration import Orchestration, RevisionConflict
from .orchestration import available as orchestration_available
from .original_report import OriginalReport
from .pdf_report import analysis_pdf
from .research import DATA as RESEARCH_DATA, research, research_csv
from .upstream_upload import prepare_upload
from .web_evidence import demo_evidence, published_evidence
from .web_inputs import UploadError, receive_upload, stage_example
from .web_trace import case_trace
from .workbench import library, preview
from .web_site import canonical as site_url, display_library, trial_records
from .workbench_sessions import ReviewDesk
from .workflows import build_plan

UI = Path(__file__).with_name("web_ui")
USER_PAGE = ("analysis.html", "text/html; charset=utf-8")
ASSETS = {
    "/": USER_PAGE,
    "/reports": USER_PAGE,
    "/workbench": ("workbench.html", "text/html; charset=utf-8"),
    "/workbench-entry.js": ("workbench-entry.js", "text/javascript; charset=utf-8"),
    "/workbench.js": ("workbench.js", "text/javascript; charset=utf-8"),
    "/workbench-results.js": ("workbench-results.js", "text/javascript; charset=utf-8"),
    "/review-panels.js": ("review-panels.js", "text/javascript; charset=utf-8"),
    "/workbench.css": ("workbench.css", "text/css; charset=utf-8"),
    "/single": USER_PAGE,
    "/paired": USER_PAGE,
    "/orchestration": ("orchestration.html", "text/html; charset=utf-8"),
    "/orchestration.js": ("orchestration.js", "text/javascript; charset=utf-8"),
    "/workflow-map.js": ("workflow-map.js", "text/javascript; charset=utf-8"),
    "/orchestration.css": ("orchestration.css", "text/css; charset=utf-8"),
    "/inputs": ("inputs.html", "text/html; charset=utf-8"),
    "/inputs.js": ("inputs.js", "text/javascript; charset=utf-8"),
    "/original.js": ("original.js", "text/javascript; charset=utf-8"),
    "/evidence.js": ("evidence.js", "text/javascript; charset=utf-8"),
    "/evidence.css": ("evidence.css", "text/css; charset=utf-8"),
    "/analysis.css": ("analysis.css", "text/css; charset=utf-8"),
    "/analysis.js": ("analysis.js", "text/javascript; charset=utf-8"),
    "/analysis-report.js": ("analysis-report.js", "text/javascript; charset=utf-8"),
    "/admin": ("index.html", "text/html; charset=utf-8"),
    "/admin/": ("index.html", "text/html; charset=utf-8"),
    "/styles.css": ("styles.css", "text/css; charset=utf-8"),
    "/app.js": ("app.js", "text/javascript; charset=utf-8"),
}
ARTIFACTS = {
    "all": ("neoantigens/{case}/demo_canonical_all.tsv", "text/tab-separated-values"),
    "filtered": ("neoantigens/{case}/demo_canonical_filtered.tsv", "text/tab-separated-values"),
    "report": ("reports/{case}/demo_summary.json", "application/json"),
}
RESUMABLE = {"FAILED", "PARTIAL_SUCCESS", "INTERRUPTED", "BACKEND_ERROR"}
GIB = 1024 ** 3
UPLOAD_PATHS = {"/api/runs/upload": None, "/api/runs/upload/single": "single", "/api/runs/upload/paired": "paired"}
UPSTREAM_PREPARE = "/api/upstream/prepare"
UPSTREAM_FILES = {"batch.csv": "text/csv", "params.json": "application/json", "summary.json": "application/json"}
ACTIVE = {"QUEUED", "RUNNING"}


class APIError(Exception):
    def __init__(self, status: HTTPStatus, message: str):
        super().__init__(message)
        self.status = status


def execute(plan: ExecutionPlan, run_id: str, resume: bool, uploaded_config: Path | None) -> None:
    backend = PydraLocalBackend()
    if resume:
        resume_run(backend, plan.config.output / run_id)
        return
    if uploaded_config is not None:
        plan = build_plan(load_config(uploaded_config))
    elif load_config(plan.config.source) != plan.config:
        raise ValueError("配置或测序输入已变更，请重启 Web 服务。")
    start_run(backend, plan, run_id, None)


def candidate_result(files: dict[str, Path]) -> dict | None:
    if "all" not in files or "filtered" not in files:
        return None
    with files["filtered"].open(encoding="utf-8", newline="") as stream:
        passed = {row["synthetic_candidate_id"] for row in csv.DictReader(stream, delimiter="\t")}
    with files["all"].open(encoding="utf-8", newline="") as stream:
        ids = [row["synthetic_candidate_id"] for row in csv.DictReader(stream, delimiter="\t")]
    return {
        "all_count": len(ids), "filtered_count": len(passed),
        "candidates": [{"id": candidate, "passed": candidate in passed} for candidate in ids],
    }


@dataclass
class PendingRun:
    run_id: str
    submitted_at: str
    previous_attempt: int
    future: Future
    submission: dict

    def snapshot(self) -> dict:
        return {
            "run_id": self.run_id, "state": "QUEUED", "mode": "demo",
            "started_at": self.submitted_at, "cases": [], "submission": self.submission,
        }


class RunService:
    def __init__(self, plan: ExecutionPlan, executor: ProcessPoolExecutor, max_upload_gib: int = 8,
                 showcase: ExecutionPlan | None = None, original: OriginalReport | None = None,
                 *, reports: tuple[OriginalReport, ...] = (), comparisons: tuple[OriginalReport, ...] = (),
                 ollama_model: str | None = None, preview_only: bool = False, mlx_model: MLXModel | None = None,
                 codex_review: bool = False):
        self.plan = plan
        self.examples = {"basic": plan}
        if showcase is not None:
            self.examples["showcase"] = showcase
        self.example_sources = {str(example.config.source) for example in self.examples.values()}
        self.task_names = {step.name for step in plan.steps}
        self.executor = executor
        self.max_upload_gib = max_upload_gib
        if original is not None:
            reports = (original, *reports)
        self.reports = {report.case: report for report in reports}
        self.comparisons = {report.case: report for report in comparisons}
        if len(reports) != len(self.reports) or not self.comparisons.keys() <= self.reports.keys():
            raise ValueError("病例编号重复或对照病例未登记。")
        self.preview_only = preview_only
        self.ollama_model = None if preview_only else ollama_model
        # Keep preview IDs and writes separate, including attempts to close a non-demo plan.
        root = self.output / ".preview" if preview_only else self.output
        self.orchestration = Orchestration(root, mlx_model or self.ollama_model)
        self.desk = ReviewDesk(self.output / ".preview", live=preview_only and codex_review)
        self.lock = Lock()
        self.pending: PendingRun | None = None
        self.errors: dict[str, dict] = {}

    @property
    def output(self) -> Path:
        return self.plan.config.output

    @property
    def uploads(self) -> Path:
        return self.output / ".uploads"

    def workflow(self) -> dict:
        config = self.plan.config
        examples = []
        titles = {"basic": "基础示例", "showcase": "扩展示例"}
        for name, plan in self.examples.items():
            cases = []
            for case in plan.config.cases:
                profile = plan.config.candidates_for(case.case_id)
                files = (read for lane in (*case.tumor, *case.normal) for read in (lane.read1, lane.read2) if read)
                cases.append({
                    "id": case.case_id, "layout": "paired" if case.tumor[0].read2 else "single",
                    "gzip": any(read.path.lower().endswith(".gz") for read in files),
                    "total": profile.total, "kept": profile.kept,
                })
            examples.append({"id": name, "title": titles[name], "cases": cases})
        reports = [{"case": item.case, "url": item.url, "comparison": item.case in self.comparisons}
                   for item in self.reports.values()]
        return {
            "workflow": config.workflow, "mode": "demo", "backend": "pydra-local",
            "preview_only": self.preview_only,
            "agent_model": str(self.orchestration.model) if self.orchestration.model else None,
            "config": config.source.name, "manifest": config.manifest.name,
            "recipe_version": self.plan.recipe_version, "workers": config.workers,
            "tasks_per_case": len(self.plan.steps),
            "cases": [case.case_id for case in config.cases], "examples": examples, "max_upload_gib": self.max_upload_gib,
            "original_report": reports[0] if reports else None, "original_reports": reports,
        }

    def run_dir(self, run_id: str) -> Path:
        path = self.output / run_id
        if IDENTIFIER.fullmatch(run_id) and path.is_dir() and not path.is_symlink():
            metadata = path / "run.json"
            allowed = self.example_sources | {str(self.uploads / run_id / "run.yaml")}
            if metadata.is_file() and read_json(metadata).get("config") in allowed:
                return path
        raise APIError(HTTPStatus.NOT_FOUND, "找不到该运行。")

    def persisted_status(self, run_id: str) -> dict | None:
        try:
            run_dir = self.run_dir(run_id)
        except APIError:
            return None
        path = run_dir / "status.json"
        if not path.is_file():
            return None
        status = read_json(path)
        if status["state"] == "RUNNING":
            with (run_dir / ".lock").open("a+b") as stream:
                try:
                    fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    return status
                status = read_json(path)
                if status["state"] == "RUNNING":
                    status.update(state="INTERRUPTED", error="执行已中断，可以续跑。")
        return status

    def collect(self) -> None:
        job = self.pending
        if job is None or not job.future.done():
            return
        self.pending = None
        error = job.future.exception()
        if error is None:
            return
        status = self.persisted_status(job.run_id)
        if status is not None and status["attempt"] > job.previous_attempt:
            return  # The workflow already published the error for this attempt.
        self.errors[job.run_id] = {
            **(status or job.snapshot()),
            "state": status["state"] if status else "INPUT_ERROR",
            "error": str(error) or type(error).__name__,
        }

    def status(self, run_id: str) -> dict:
        job = self.pending
        status = self.persisted_status(run_id)
        if job and job.run_id == run_id and (not status or status["attempt"] <= job.previous_attempt):
            return job.snapshot()
        error = self.errors.get(run_id)
        if error and (status is None or error.get("attempt") == status["attempt"]):
            status = error
        if status is None:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该运行。")
        return status

    def detail(self, run_id: str, attempt: str | None = None) -> dict:
        if attempt is None:
            with self.lock:
                self.collect()
                status = self.status(run_id)
        else:
            status = read_json(self.attempt_directory(run_id, attempt) / "summary.json")
        cases = []
        for case in status["cases"]:
            case_id = case["case_id"]
            files = {}
            paths = {}
            for kind in ARTIFACTS:
                try:
                    paths[kind], _ = self.artifact(run_id, str(status["attempt"]), case_id, kind)
                except APIError:
                    continue
                files[kind] = f"/api/runs/{run_id}/artifacts/{status['attempt']}/{case_id}/{kind}"
            process_url = f"/api/runs/{run_id}/process/{status['attempt']}/{case_id}"
            report_url = f"/api/runs/{run_id}/reports/{case_id}"
            query = f"?attempt={status['attempt']}"
            cases.append({**case, "files": files, "result": candidate_result(paths), "process_url": process_url,
                          "report_url": report_url + query, "report_pdf": f"{report_url}/pdf{query}"})
        report = f"/api/runs/{run_id}/report.pdf?attempt={status['attempt']}" if cases else None
        versions = self.attempt_versions(run_id) if attempt is not None or status.get("attempt", 0) > 1 else []
        return {**status, "cases": cases, "report_pdf": report, "versions": versions, "submission": self.submission_for(status)}

    def attempt_versions(self, run_id: str) -> list[dict]:
        run_dir = self.run_dir(run_id)
        versions = []
        for entry in (run_dir / "attempts").iterdir():
            manifest = entry / "summary.json"
            if entry.name.isascii() and entry.name.isdecimal() and not entry.is_symlink() and manifest.is_file():
                status = read_json(manifest)
                versions.append({
                    "attempt": status["attempt"], "state": status["state"], "started_at": status["started_at"],
                    "finished_at": status.get("finished_at"), "cases": [item["case_id"] for item in status["cases"]],
                })
        return sorted(versions, key=lambda item: item["attempt"], reverse=True)

    def report(self, run_id: str, case_id: str | None = None, attempt: str | None = None) -> dict:
        run = self.detail(run_id, attempt)
        if case_id is not None and run["state"] not in ACTIVE:
            case = next((item for item in run["cases"] if item["case_id"] == case_id), None)
            if case is None:
                raise APIError(HTTPStatus.NOT_FOUND, "找不到该病例报告。")
            run.update(cases=[case], state=case["state"], report_pdf=case["report_pdf"])
            plan = read_json(self.run_dir(run_id) / "plan.json")
            planned = next((item for item in plan["cases"] if item["case_id"] == case_id), None)
            if planned is not None:
                run["input_layout"] = "paired" if planned["tumor"][0]["read2"] else "single"
        if not run["cases"]:
            return run
        published = str(run["attempt"])
        attempt_dir = self.attempt_directory(run_id, published)
        for case in run["cases"]:
            base = f"/api/runs/{run_id}/tasks/{published}/{case['case_id']}"
            case["stages"] = case_trace(case, attempt_dir, base)
            if case["result"] is not None:
                try:
                    path = self.published_file(attempt_dir, f"tasks/{case['case_id']}/predict.json")
                except APIError:
                    continue
                predictors = read_json(path).get("payload", {}).get("candidates", [])
                sources = {row["id"]: row for row in predictors}
                for number, row in enumerate(case["result"]["candidates"], 1):
                    row["evidence_url"] = f"/api/runs/{run_id}/evidence/{published}/{case['case_id']}/{number}"
                    source = sources.get(row["id"])
                    if source:
                        row.update(variant_id=source["variant_id"], phase_group=source["phase_group"], rank=source["rank"])
        return run

    def evidence(self, path: str) -> dict:
        parts = path.split("/")
        missing = APIError(HTTPStatus.NOT_FOUND, "找不到该候选记录。")
        if len(parts) not in (8, 9) or parts[:2] != ["", "api"] or parts[4] != "evidence":
            raise missing
        if not parts[-1].isascii() or not parts[-1].isdecimal() or len(parts[-1]) > 10 or int(parts[-1]) < 1:
            raise missing
        number = int(parts[-1])
        if parts[2] == "original" and len(parts) == 9:
            report = self.reports.get(parts[3])
            branch, kind, token = parts[5:8]
            if report is None or kind not in report.tables.get(branch, {}):
                raise missing
            other = self.comparisons.get(report.case)
            stale = APIError(HTTPStatus.CONFLICT, "报告表格已更新，请刷新页面后重新选择候选。")
            if token != revision(branch, report, other):
                raise stale
            try:
                data = published_evidence(report, branch, kind, number, other)
            except IndexError:
                raise missing from None
            if token != revision(branch, report, other):
                raise stale
        elif parts[2] == "runs" and len(parts) == 8:
            run_id, _, attempt, case = parts[3:7]
            if not IDENTIFIER.fullmatch(case):
                raise missing
            run = self.report(run_id, case, attempt)
            result = run["cases"][0]["result"] if run["cases"] else None
            if not result or number > len(result["candidates"]):
                raise missing
            tasks = {}
            for name in ("mutect2", "varscan2", "consensus", "annotate", "phase"):
                try:
                    record = self.task_artifact(run_id, attempt, case, name)
                except APIError:
                    continue
                tasks[name] = read_json(record).get("payload", {})
            data = demo_evidence(case, str(run["attempt"]), result["candidates"][number - 1], tasks,
                                 result["filtered_count"])
        else:
            raise missing
        return {**data, "assistant": "llm" if self.ollama_model else "rules"}

    def submission_for(self, status: dict) -> dict:
        if "submission" in status:
            return status["submission"]
        name = status["run_id"]
        run_dir = self.output / name
        staged = self.uploads / name
        entry = staged / "submission.json"
        if entry.is_file():
            return read_json(entry)
        if not name.startswith("web-"):
            return {"entry": "cli"}
        if read_json(run_dir / "run.json")["config"] == str(staged / "run.yaml"):
            case = read_json(run_dir / "plan.json")["cases"][0]
            layout = "paired" if case["tumor"][0]["read2"] else "single"
            return {"entry": f"upload_{layout}", "case_id": case["case_id"]}
        return {"entry": "example_batch"}

    def candidate_counts(self, status: dict) -> tuple[int, int]:
        if not status["cases"]:
            return 0, 0
        try:
            attempt_dir = self.attempt_directory(status["run_id"], str(status["attempt"]))
        except APIError:
            return 0, 0
        total = kept = 0
        for case in status["cases"]:
            try:
                path = self.published_file(attempt_dir, f"tasks/{case['case_id']}/predict.json")
            except APIError:
                continue
            prediction = read_json(path).get("payload", {})
            total += len(prediction.get("all_ids", []))
            kept += len(prediction.get("filtered_ids", []))
        return total, kept

    def history(self, include_statistics: bool = False) -> dict:
        with self.lock:
            self.collect()
            names = set(self.errors)
            if self.output.is_dir():
                names.update(path.name for path in self.output.iterdir() if (path / "status.json").is_file())
            if self.pending:
                names.add(self.pending.run_id)
            runs = []
            groups: dict[str, Counter] = {}
            totals: Counter = Counter()
            for name in names:
                try:
                    status = self.status(name)
                except APIError:
                    continue
                submission = self.submission_for(status)
                run = {
                    "run_id": name, "state": status["state"], "attempt": status.get("attempt"),
                    "started_at": status["started_at"], "finished_at": status.get("finished_at"),
                    "case_count": len(status["cases"]), "case_ids": [case["case_id"] for case in status["cases"]],
                    "submission": submission,
                }
                if include_statistics:
                    candidates, kept = self.candidate_counts(status)
                    counts = {
                        "runs": 1, "succeeded": int(status["state"] == "SUCCEEDED"),
                        "active": int(status["state"] in ACTIVE),
                        "attention": int(status["state"] not in ACTIVE and status["state"] != "SUCCEEDED"),
                        "reports": len(status["cases"]), "candidates": candidates, "kept": kept,
                    }
                    group = groups.setdefault(submission["entry"], Counter())
                    group.update(counts)
                    totals.update(counts)
                    run.update(candidates=candidates, kept=kept)
                runs.append(run)
            runs.sort(key=lambda run: (run["started_at"], run["run_id"]), reverse=True)
            result = {"runs": runs, "busy": self.pending is not None}
            if include_statistics:
                result.update(totals=dict(totals), by_entry=[{"entry": entry, **groups[entry]} for entry in sorted(groups)])
            return result

    def submit_example(self, group: str, case_id: str) -> dict:
        plan = self.examples.get(group)
        case = next((value for value in plan.config.cases if value.case_id == case_id), None) if plan else None
        if case is None:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该示例病例。")
        self.uploads.mkdir(mode=0o700, parents=True, exist_ok=True)
        with TemporaryDirectory(prefix="example-", dir=self.uploads) as directory:
            folder = Path(directory)
            stage_example(folder, plan.config, case)
            submission = {"entry": "example", "group": group, "case_id": case_id}
            return self.submit(prepared=folder, example=group, submission=submission)

    def submit(
        self, run_id: str | None = None, prepared: Path | None = None, example: str = "basic", submission: dict | None = None,
    ) -> dict:
        if example not in self.examples:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该组示例。")
        with self.lock:
            self.collect()
            if self.pending:
                raise APIError(HTTPStatus.CONFLICT, "已有运行正在执行，请稍后再试。")
            previous_attempt = 0
            is_resume = run_id is not None
            if is_resume:
                self.run_dir(run_id)
                status = self.status(run_id)
                if status["state"] not in RESUMABLE:
                    raise APIError(HTTPStatus.CONFLICT, "当前状态不支持续跑。")
                previous_attempt = status["attempt"]
                submission = self.submission_for(status)
            else:
                run_id = f"web-{uuid4().hex[:12]}"
                submission = submission or {"entry": "example_batch", "group": example}
            uploaded_config = None
            if prepared is not None:
                destination = self.uploads / run_id
                (prepared / "submission.json").write_bytes(encode_json(submission))
                prepared.rename(destination)
                uploaded_config = destination / "run.yaml"
            try:
                future = self.executor.submit(execute, self.examples[example], run_id, is_resume, uploaded_config)
            except RuntimeError:
                if prepared is not None:
                    destination.rename(prepared)
                raise
            self.errors.pop(run_id, None)
            self.pending = PendingRun(run_id, time_now(), previous_attempt, future, submission)
            return self.pending.snapshot()

    def artifact(self, run_id: str, attempt: str, case: str, kind: str) -> tuple[Path, str]:
        if not IDENTIFIER.fullmatch(case) or kind not in ARTIFACTS:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该结果文件。")
        relative, mime = ARTIFACTS[kind]
        attempt_dir = self.attempt_directory(run_id, attempt)
        return self.published_file(attempt_dir, relative.format(case=case)), mime

    def attempt_directory(self, run_id: str, attempt: str) -> Path:
        if not attempt.isascii() or not attempt.isdecimal() or len(attempt) > 8:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该轮运行。")
        run_dir = self.run_dir(run_id)
        path = (run_dir / "attempts" / f"{int(attempt):04d}").resolve()
        if not path.is_relative_to(run_dir) or not (path / "summary.json").is_file():
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该轮运行。")
        return path

    @staticmethod
    def published_file(attempt_dir: Path, relative: str) -> Path:
        path = (attempt_dir / relative).resolve()
        if not path.is_relative_to(attempt_dir) or not path.is_file():
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该结果文件。")
        return path

    def process(self, run_id: str, attempt: str, case_id: str) -> dict:
        attempt_dir = self.attempt_directory(run_id, attempt)
        summary = read_json(attempt_dir / "summary.json")
        case = next((value for value in summary["cases"] if value["case_id"] == case_id), None)
        if case is None:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该病例。")
        base = f"/api/runs/{run_id}/tasks/{attempt}/{case_id}"
        return {"case_id": case_id, "stages": case_trace(case, attempt_dir, base)}

    def task_artifact(self, run_id: str, attempt: str, case_id: str, task: str) -> Path:
        if not IDENTIFIER.fullmatch(case_id) or task not in self.task_names:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该任务记录。")
        return self.published_file(self.attempt_directory(run_id, attempt), f"tasks/{case_id}/{task}.json")


class WebServer(ThreadingHTTPServer):
    def __init__(self, port: int, service: RunService):
        self.service = service
        super().__init__(("127.0.0.1", port), WebHandler)
        loopback = {"127.0.0.1", "localhost"}
        self.allowed_hosts = {f"{host}:{self.server_port}" for host in loopback}
        if self.server_port == 80:
            self.allowed_hosts.update(loopback)


class WebHandler(BaseHTTPRequestHandler):
    server: WebServer
    timeout = 60

    def log_request(self, code: int | str = "-", size: int | str = "-") -> None:
        if self.command != "GET" or code != HTTPStatus.OK:
            super().log_request(code, size)

    def send_content_headers(self, status: HTTPStatus, size: int, mime: str, **headers: str) -> None:
        self.send_response(status)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(size))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Security-Policy", "default-src 'self'; frame-ancestors 'none'")
        for key, value in headers.items():
            self.send_header(key, value)
        self.end_headers()

    def send_content(self, status: HTTPStatus, content: bytes, mime: str, **headers: str) -> None:
        self.send_content_headers(status, len(content), mime, **headers)
        self.wfile.write(content)

    def send_json(self, body: dict, status: HTTPStatus = HTTPStatus.OK, **headers: str) -> None:
        self.send_content(status, encode_json(body), "application/json; charset=utf-8", **headers)

    def do_GET(self) -> None:
        self.dispatch()

    def do_POST(self) -> None:
        self.dispatch()

    def dispatch(self) -> None:
        try:
            host = self.headers.get("Host")
            if host not in self.server.allowed_hosts:
                raise APIError(HTTPStatus.FORBIDDEN, "请通过本机地址访问服务。")
            address = urlsplit(self.path)
            path = address.path
            if self.command == "POST":
                origin = self.headers.get("Origin")
                if origin is not None and origin != f"http://{host}":
                    raise APIError(HTTPStatus.FORBIDDEN, "请求来源与本机服务不一致。")
                upload = path in UPLOAD_PATHS or path == UPSTREAM_PREPARE
                if self.headers.get("Transfer-Encoding"):
                    raise APIError(HTTPStatus.BAD_REQUEST, "请求必须提供确定的内容长度。")
                if path == "/api/desk" or path.startswith("/api/desk/"):
                    self.desk_request(path)
                    return
                if path == "/api/orchestration" or path.startswith("/api/orchestration/"):
                    self.orchestration_request(path)
                    return
                if path.startswith("/api/") and "/evidence/" in path and path.endswith("/ask"):
                    question = self.question()
                    service = self.server.service
                    data = service.evidence(path.removesuffix("/ask"))
                    self.send_json(answer(data, question, service.ollama_model))
                    return
                if self.server.service.preview_only:
                    raise APIError(HTTPStatus.FORBIDDEN, "当前为预览模式，已关闭任务提交、上传和续跑。")
                if not upload and self.headers.get("Content-Length", "0") != "0":
                    raise APIError(HTTPStatus.BAD_REQUEST, "此接口只接受空请求体。")
                self.post(path)
            else:
                self.get(path, address.query)
        except APIError as exc:
            self.send_json({"error": str(exc)}, exc.status)
        except (OSError, ValueError, RuntimeError, csv.Error, sqlite3.Error) as exc:
            self.log_error("%s", exc)
            self.send_json({"error": "服务暂时无法读取或执行该运行。"}, HTTPStatus.INTERNAL_SERVER_ERROR)

    def desk_request(self, path: str) -> None:
        desk = self.server.service.desk
        segments = path.split("/")[3:]
        try:
            if self.command == "GET":
                if not segments:
                    return self.send_json({"live": desk.live, "recent": desk.recent(),
                                           "available": orchestration_available()})
                if segments == ["library"]:
                    snapshot = RESEARCH_DATA / "module_benchmarks.json"
                    data = library()
                    if snapshot.is_file():
                        data = {**data, "benchmarks": json.loads(snapshot.read_bytes())}
                    return self.send_json(display_library(data))
                if len(segments) == 1:
                    return self.send_json(desk.read(segments[0]))
            elif self.headers.get("X-Review-Desk") == "1":
                if not orchestration_available():
                    raise APIError(HTTPStatus.SERVICE_UNAVAILABLE, "本机未安装 LangGraph 扩展。")
                body = self.orchestration_body()
                if segments == ["preview"] and set(body) == {"goal", "scope"}:
                    return self.send_json(preview(body["goal"], body["scope"]))
                if not segments:
                    return self.send_json(desk.create(body), HTTPStatus.ACCEPTED)
                if len(segments) == 2 and not body and segments[1] in {"pause", "resume"}:
                    return self.send_json(desk.act(*segments))
        except FileNotFoundError:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到这条本地任务。") from None
        except ValueError as error:
            raise APIError(HTTPStatus.BAD_REQUEST, str(error)) from None
        raise APIError(HTTPStatus.NOT_FOUND, "无效的复核操作。")

    def orchestration_request(self, path: str) -> None:
        service = self.server.service.orchestration
        parts = path.split("/")[3:]
        if self.command == "GET" and not parts:
            self.send_json({**service.catalog(), "preview_only": self.server.service.preview_only})
            return
        if not orchestration_available():
            raise APIError(HTTPStatus.SERVICE_UNAVAILABLE, "尚未安装本地 orchestration 扩展。")
        try:
            if self.command == "GET" and len(parts) == 1:
                self.send_json(service.detail(parts[0]))
            elif self.command == "POST" and not parts:
                self.send_json(service.create(self.orchestration_body()), HTTPStatus.CREATED)
            elif self.command == "POST" and len(parts) == 2:
                self.send_json(service.advance(parts[0], parts[1], self.orchestration_body()))
            else:
                raise APIError(HTTPStatus.NOT_FOUND, "找不到该编排接口。")
        except RevisionConflict as exc:
            raise APIError(HTTPStatus.CONFLICT, str(exc)) from None
        except LookupError:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该编排记录或操作。") from None
        except ValueError as exc:
            raise APIError(HTTPStatus.BAD_REQUEST, str(exc)) from None

    def orchestration_body(self) -> dict:
        if self.headers.get_content_type() != "application/json":
            raise APIError(HTTPStatus.UNSUPPORTED_MEDIA_TYPE, "请提交 JSON 格式的编排请求。")
        lengths = self.headers.get_all("Content-Length", [])
        if (len(lengths) != 1 or not lengths[0].isascii() or not lengths[0].isdecimal()
                or len(lengths[0]) > 7 or not 0 < int(lengths[0]) <= 512 * 1024 + 1024):
            raise APIError(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, "请提交不超过 512 KiB 的证据文件。")

        def unique_keys(items):
            result = dict(items)
            if len(result) != len(items):
                raise ValueError("重复字段")
            return result

        try:
            body = json.loads(self.rfile.read(int(lengths[0])).decode("utf-8"), object_pairs_hook=unique_keys)
            if type(body) is not dict:
                raise ValueError
            if self.server.service.preview_only and (body.get("demo") is False or "evidence" in body):
                raise APIError(HTTPStatus.FORBIDDEN, "预览模式仅允许使用内置演示证据。")
            json.dumps(body, allow_nan=False, ensure_ascii=False).encode("utf-8")
            return body
        except (ValueError, RecursionError):
            raise APIError(HTTPStatus.BAD_REQUEST, "无效的 JSON，请检查字段是否重复、数值和编码是否正确。") from None

    def question(self) -> str:
        lengths = self.headers.get_all("Content-Length", [])
        if self.headers.get_content_type() != "application/json":
            raise APIError(HTTPStatus.UNSUPPORTED_MEDIA_TYPE, "请输入 JSON 格式的问题。")
        if (len(lengths) != 1 or not lengths[0].isascii() or not lengths[0].isdecimal()
                or len(lengths[0]) > 6 or not 0 < int(lengths[0]) <= 4096):
            raise APIError(HTTPStatus.BAD_REQUEST, "问题请求长度无效。")
        try:
            body = json.loads(self.rfile.read(int(lengths[0])).decode("utf-8"))
            text = body.get("question") if type(body) is dict and len(body) == 1 else None
            if not isinstance(text, str) or not 1 <= len(text.strip()) <= MAX_QUESTION:
                raise ValueError
            text.encode("utf-8")
            return text.strip()
        except (ValueError, RecursionError):
            raise APIError(HTTPStatus.BAD_REQUEST, f"请输入 1 至 {MAX_QUESTION} 个字符的问题。") from None

    def get(self, path: str, query: str = "") -> None:
        service = self.server.service
        local_review = (RESEARCH_DATA / "validation.json").is_file()
        if local_review and service.preview_only:
            target = None if path == "/" and not query else site_url(path, parse_qs(query, keep_blank_values=True), live=service.desk.live)
            if target:
                return self.send_content(HTTPStatus.FOUND, b"", "text/plain", Location=target)
            if path == "/":
                path = "/workbench"
            if path in ASSETS and not (path.startswith("/workbench") or path == "/review-panels.js"):
                raise APIError(HTTPStatus.NOT_FOUND, "此页面已停用，请进入新版工作台。")
        elif path.rstrip("/") == "/orchestration" and parse_qs(query).get("view", [""])[0] in {"acceptance", "blind", "research", "effect"}:
            return self.send_content(HTTPStatus.FOUND, b"", "text/plain",
                                     Location=site_url(path, parse_qs(query)))
        if not local_review and (path == "/workbench" or path.startswith(("/api/desk", "/api/research"))):
            raise APIError(HTTPStatus.NOT_FOUND, "当前安装未包含本地验收档案。")
        segments = path.split("/")
        attempts = parse_qs(query, keep_blank_values=True).get("attempt", [])
        attempt = attempts[0] if attempts else None
        if path in ASSETS:
            name, mime = ASSETS[path]
            self.send_content(HTTPStatus.OK, (UI / name).read_bytes(), mime)
        elif segments[:3] == ["", "api", "desk"]:
            self.desk_request(path)
        elif segments[:3] == ["", "api", "orchestration"]:
            self.orchestration_request(path)
        elif path == "/favicon.ico":
            self.send_response(HTTPStatus.NO_CONTENT)
            self.end_headers()
        elif len(segments) == 3 and segments[1] == "original" and segments[2] in service.reports:
            self.send_content(HTTPStatus.OK, (UI / "original.html").read_bytes(), "text/html; charset=utf-8")
        elif len(segments) > 4 and segments[4] == "evidence":
            self.send_json(service.evidence(path))
        elif len(segments) >= 4 and segments[1:3] == ["api", "original"] and segments[3] in service.reports:
            report = service.reports[segments[3]]
            if len(segments) == 4:
                self.send_json({**report.summary, "comparison": report.case in service.comparisons})
            elif segments[4] == "tables":
                self.original_table(report, segments[5:], query)
            else:
                raise APIError(HTTPStatus.NOT_FOUND, "找不到该病例接口。")
        elif len(segments) == 4 and segments[1] == "examples" and all(IDENTIFIER.fullmatch(value) for value in segments[2:]):
            name, mime = USER_PAGE
            self.send_content(HTTPStatus.OK, (UI / name).read_bytes(), mime)
        elif path == "/api/current/trials" and local_review:
            self.send_json(trial_records(library()))
        elif path == "/api/blind-review":
            self.send_json(blind_review())
        elif path == "/api/agent-effect":
            self.send_json(agent_effect())
        elif path == "/api/blind-review/export.csv":
            self.send_content(HTTPStatus.OK, blind_csv(), "text/csv; charset=utf-8", **{
                "Content-Disposition": 'attachment; filename="blind-review-67.csv"',
            })
        elif path == "/api/research":
            self.send_json(research())
        elif path == "/api/research/export.csv":
            self.send_content(HTTPStatus.OK, research_csv(), "text/csv; charset=utf-8", **{
                "Content-Disposition": 'attachment; filename="research-67.csv"',
            })
        elif path == "/api/workflow":
            self.send_json(service.workflow())
        elif path == "/api/runs":
            self.send_json(service.history())
        elif path == "/api/admin/statistics":
            self.send_json(service.history(include_statistics=True))
        elif len(segments) == 6 and segments[:4] == ["", "api", "upstream", "inputs"]:
            identifier, filename = segments[4:]
            root = service.output / ".upstream-inputs"
            if not IDENTIFIER.fullmatch(identifier) or not identifier.startswith("inputs-") or filename not in UPSTREAM_FILES:
                raise APIError(HTTPStatus.NOT_FOUND, "找不到该输入清单。")
            file = service.published_file(root, f"{identifier}/{filename}")
            self.send_content(HTTPStatus.OK, file.read_bytes(), UPSTREAM_FILES[filename], **{
                "Content-Disposition": f'attachment; filename="{filename}"',
            })
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 4:
            self.send_json(service.detail(segments[3], attempt))
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 5 and segments[4] == "report":
            self.send_json(service.report(segments[3], attempt=attempt))
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 5 and segments[4] == "report.pdf":
            self.send_report_pdf(segments[3], attempt=attempt)
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 6 and segments[4] == "reports":
            self.send_json(service.report(segments[3], segments[5], attempt))
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 7 and segments[4] == "reports" and segments[6] == "pdf":
            self.send_report_pdf(segments[3], segments[5], attempt)
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 7 and segments[4] == "process":
            run_id, _, attempt, case = segments[3:]
            self.send_json(service.process(run_id, attempt, case))
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 8 and segments[4] == "tasks":
            run_id, _, attempt, case, task = segments[3:]
            file = service.task_artifact(run_id, attempt, case, task)
            self.send_content(HTTPStatus.OK, file.read_bytes(), "application/json; charset=utf-8", **{
                "Content-Disposition": f'attachment; filename="{case}-{task}.json"',
            })
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 8 and segments[4] == "artifacts":
            run_id, _, attempt, case, kind = segments[3:]
            file, mime = service.artifact(run_id, attempt, case, kind)
            extension = "json" if kind == "report" else "tsv"
            name = f"{run_id}-{case}-{kind}.{extension}"
            self.send_content(HTTPStatus.OK, file.read_bytes(), mime, **{
                "Content-Disposition": f'attachment; filename="{name}"',
            })
        else:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该页面或接口。")

    def original_table(self, original: OriginalReport, segments: list[str], query: str) -> None:
        if len(segments) not in {2, 3} or (len(segments) == 3 and segments[2] != "tsv"):
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该候选表。")
        branch, kind = segments[:2]
        file = original.tables.get(branch, {}).get(kind)
        if file is None:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该候选表。")
        if len(segments) == 3:
            with file.open("rb") as stream:
                self.send_content_headers(HTTPStatus.OK, file.stat().st_size, "text/tab-separated-values; charset=utf-8", **{
                    "Content-Disposition": f'attachment; filename="{file.name}"',
                })
                copyfileobj(stream, self.wfile)
            return
        options = parse_qs(query)
        term = options.get("q", [""])[0].strip()
        number = options.get("page", ["1"])[0]
        if len(term) > 100 or not number.isascii() or not number.isdecimal() or len(number) > 7 or int(number) == 0:
            raise APIError(HTTPStatus.BAD_REQUEST, "搜索词或页码无效。")
        token = revision(branch, original, self.server.service.comparisons.get(original.case))
        prefix = f"/api{original.url}/evidence/{branch}/{kind}/{token}"
        self.send_json(original.page(file, term, int(number), evidence_prefix=prefix))

    def post(self, path: str) -> None:
        segments = path.split("/")
        service = self.server.service
        if path == UPSTREAM_PREPARE:
            self.send_json(self.prepare_inputs(), HTTPStatus.CREATED)
            return
        if path == "/api/runs":
            run = service.submit()
        elif path in UPLOAD_PATHS:
            run = self.upload(UPLOAD_PATHS[path])
        elif segments[:4] == ["", "api", "runs", "examples"] and len(segments) == 5:
            run = service.submit(example=segments[4])
        elif segments[:4] == ["", "api", "runs", "examples"] and len(segments) == 6:
            run = service.submit_example(segments[4], segments[5])
        elif segments[:3] == ["", "api", "runs"] and len(segments) == 5 and segments[4] == "resume":
            run = service.submit(segments[3])
        else:
            raise APIError(HTTPStatus.NOT_FOUND, "找不到该接口。")
        self.send_json(run, HTTPStatus.ACCEPTED, Location=f"/api/runs/{run['run_id']}")

    def send_report_pdf(self, run_id: str, case_id: str | None = None, attempt: str | None = None) -> None:
        run = self.server.service.report(run_id, case_id, attempt)
        if run["report_pdf"] is None:
            raise APIError(HTTPStatus.NOT_FOUND, "该运行尚未生成报告。")
        parts = [run_id]
        if case_id:
            parts.append(case_id)
        if attempt is not None:
            parts.append(f"attempt-{run['attempt']}")
        name = "-".join([*parts, "report.pdf"])
        self.send_content(HTTPStatus.OK, analysis_pdf(run), "application/pdf", **{
            "Content-Disposition": f'attachment; filename="{name}"',
        })

    def multipart(self) -> tuple[int, str]:
        limit = self.server.service.max_upload_gib
        length = self.headers.get("Content-Length", "")
        if not length.isascii() or not length.isdecimal() or len(length) > 20 or int(length) == 0:
            raise APIError(HTTPStatus.BAD_REQUEST, "请求必须包含待上传的文件。")
        if int(length) > limit * GIB:
            raise APIError(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, f"单次上传上限为 {limit} GiB。")
        boundary = self.headers.get_param("boundary")
        if self.headers.get_content_type() != "multipart/form-data" or not isinstance(boundary, str) or not 1 <= len(boundary) <= 70 or not boundary.isascii():
            raise APIError(HTTPStatus.BAD_REQUEST, "请使用上传表单提交样本文件。")
        return int(length), boundary

    def prepare_inputs(self) -> dict:
        length, boundary = self.multipart()
        root = self.server.service.output / ".upstream-inputs"
        root.mkdir(mode=0o700, parents=True, exist_ok=True)
        identifier = f"inputs-{uuid4().hex[:12]}"
        destination = root / identifier
        with TemporaryDirectory(prefix="incoming-", dir=root) as directory:
            staging = Path(directory).resolve()
            try:
                batch = prepare_upload(self.rfile, boundary, length, staging)
                summary = batch.write(staging, destination)
            except (UploadError, csv.Error, EOFError) as exc:
                raise APIError(HTTPStatus.BAD_REQUEST, str(exc)) from exc
            staging.rename(destination)
        files = {name: f"/api/upstream/inputs/{identifier}/{name}" for name in UPSTREAM_FILES}
        return {**summary, "id": identifier, "directory": str(destination), "downloads": files}

    def upload(self, expected_layout: str | None = None) -> dict:
        service = self.server.service
        length, boundary = self.multipart()
        service.uploads.mkdir(mode=0o700, parents=True, exist_ok=True)
        with TemporaryDirectory(prefix="incoming-", dir=service.uploads) as directory:
            path = Path(directory)
            try:
                case_id, layout = receive_upload(self.rfile, boundary, length, path, service.plan.config, expected_layout)
            except UploadError as exc:
                raise APIError(HTTPStatus.BAD_REQUEST, str(exc)) from exc
            submission = {"entry": f"upload_{layout}", "case_id": case_id}
            return service.submit(prepared=path, submission=submission)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="启动 nextNEOpi 本地 Web 控制台")
    parser.add_argument("--config", type=Path, default=Path("examples/demo.yaml"))
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--codex-review", action="store_true", help="预览模式允许主动发起 Codex 匿名历史复评")
    parser.add_argument("--preview-only", action="store_true", help="关闭计算、上传、Ollama 和外部证据导入，可显式启用本地 MLX")
    parser.add_argument("--max-upload-gib", type=int, default=8)
    parser.add_argument("--original-results", type=Path, help="nextNEOpi 已发布结果根目录")
    parser.add_argument("--original-case", action="append", default=[], help="展示的病例编号，可重复指定")
    parser.add_argument("--compare-results", type=Path, help="相同病例的另一版结果根目录")
    parser.add_argument("--ollama-model", help="用本机 Ollama 模型辅助编排、复核和证据问答，默认走本地规则")
    parser.add_argument("--mlx-model", type=Path, help="用本机 MLX 模型目录辅助编排与复核")
    parser.add_argument("--mlx-python", type=Path, help="已安装 mlx-lm 的本地 Python 解释器")
    args = parser.parse_args(argv)
    if args.codex_review and (not args.preview_only or args.mlx_model or args.ollama_model):
        parser.error("Codex 历史复核仅允许在未启用其他模型的预览模式下使用。")
    if not 0 <= args.port <= 65535:
        parser.error("--port 应为 0 至 65535 的整数")
    if args.max_upload_gib < 1:
        parser.error("--max-upload-gib 必须为正整数")
    if bool(args.original_results) != bool(args.original_case):
        parser.error("--original-results 和 --original-case 需要同时指定")
    if args.compare_results and not args.original_results:
        parser.error("--compare-results 需要同时指定已发布结果")
    if args.compare_results and args.compare_results.resolve() == args.original_results.resolve():
        parser.error("对照目录与当前目录相同")
    if args.ollama_model is not None and (not args.ollama_model.strip() or "cloud" in args.ollama_model.casefold()):
        parser.error("请指定本机安装的非云端模型")
    if args.mlx_model and args.ollama_model:
        parser.error("请选择一个本地模型后端。")
    if bool(args.mlx_python) != bool(args.mlx_model):
        parser.error("--mlx-model 与 --mlx-python 需同时指定")
    try:
        mlx = MLXModel.from_local(args.mlx_model, args.mlx_python) if args.mlx_model else None
        plan = build_plan(load_config(args.config))
        reports = tuple(OriginalReport(args.original_results.resolve(), case) for case in args.original_case)
        comparisons = tuple(OriginalReport(args.compare_results.resolve(), case)
                            for case in args.original_case if args.compare_results)
        showcase = None
        showcase_path = plan.config.source.with_name("showcase.yaml")
        if plan.config.source.name == "demo.yaml" and showcase_path.is_file():
            showcase_config = load_config(showcase_path)
            if showcase_config.output == plan.config.output:
                showcase = build_plan(showcase_config)
        # The parent handles Ctrl-C and waits for the current run to publish its status.
        with ProcessPoolExecutor(
            max_workers=1, mp_context=get_context("spawn"), initializer=signal, initargs=(SIGINT, SIG_IGN),
        ) as executor:
            service = RunService(plan, executor, args.max_upload_gib, showcase, reports=reports,
                                 comparisons=comparisons, ollama_model=args.ollama_model, preview_only=args.preview_only,
                                 mlx_model=mlx, codex_review=args.codex_review)
            with WebServer(args.port, service) as server:
                print(f"nextNEOpi 控制台 http://127.0.0.1:{server.server_port}", flush=True)
                server.serve_forever()
    except KeyboardInterrupt:
        return 0
    except (OSError, ValueError, csv.Error, YAMLError) as exc:
        parser.exit(2, f"无法启动 Web 服务。{exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
