"""Run published test suites through the project's Python workflow."""

from pathlib import Path
import os
import re
import subprocess

from .acceptance import config_document
from .application import encode_json, time_now, write_atomic
from .config import IDENTIFIER, sha256_file


def run_suite(checkout: str, command: list[str], log: str) -> int:
    with Path(log).open("wb") as output:
        try:
            result = subprocess.run(command, cwd=checkout, stdout=output, stderr=subprocess.STDOUT, check=False)
        except OSError as exc:
            output.write((str(exc) + "\n").encode())
            return 127
    return result.returncode


def verify(config: Path, output: Path) -> dict:
    os.environ.setdefault("NO_ET", "1")
    from pydra import Workflow, mark

    config = config.resolve()
    output = output.resolve()
    document = config_document(config)
    if document.keys() != {"checks"} or not isinstance(document["checks"], list) or not document["checks"]:
        raise ValueError("验收配置需要非空 checks 列表")

    checks = {}
    for entry in document["checks"]:
        required = {"name", "source", "revision", "command", "metric"}
        if not isinstance(entry, dict) or not required <= entry.keys() <= required | {"checkout", "artifacts"}:
            raise ValueError("每项验收需要 name、source、revision、command 和 metric")
        if not all(isinstance(entry[key], str) and entry[key].strip() for key in required - {"command"}):
            raise ValueError("验收名称、来源、版本和指标不能为空")
        name = entry["name"]
        if not IDENTIFIER.fullmatch(name) or name in checks:
            raise ValueError(f"验收名称不合法或重复：{name}")
        command = entry["command"]
        if not isinstance(command, list) or not command or any(not isinstance(arg, str) or not arg for arg in command):
            raise ValueError(f"{name} 的命令必须是非空参数列表")
        artifacts = entry.get("artifacts", {})
        if not isinstance(artifacts, dict) or not ("checkout" in entry or artifacts):
            raise ValueError(f"{name} 需要固定版本的代码目录或带 SHA-256 的作者发行文件")
        for item, digest in artifacts.items():
            if not isinstance(item, str) or not isinstance(digest, str) or not re.fullmatch(r"[a-f0-9]{64}", digest):
                raise ValueError(f"{name} 的发行文件需要文件名和 SHA-256")
            path = (config.parent / item).resolve()
            if not path.is_file() or sha256_file(path) != digest:
                raise ValueError(f"{name} 的发行文件校验失败：{path}")

        cwd = output / name
        if "checkout" in entry:
            if not isinstance(entry["checkout"], str) or not entry["checkout"].strip():
                raise ValueError(f"{name} 的 checkout 需要填写上游代码目录")
            cwd = (config.parent / entry["checkout"]).resolve()
            revision = subprocess.run(
                ["git", "-C", str(cwd), "rev-parse", "HEAD"], capture_output=True, text=True, check=False,
            )
            if not re.fullmatch(r"[a-f0-9]{40}", entry["revision"]) or revision.stdout.strip() != entry["revision"]:
                raise ValueError(f"{name} 的上游代码版本不匹配：{cwd}")
            clean = subprocess.run(
                ["git", "-C", str(cwd), "status", "--porcelain", "--untracked-files=no"],
                capture_output=True, text=True, check=False,
            )
            if clean.returncode or clean.stdout:
                raise ValueError(f"{name} 的上游代码存在本地修改：{cwd}")
        checks[name] = {**entry, "working_directory": str(cwd), "log": str(output / f"{name}.log")}

    output.mkdir(parents=True)
    started_at = time_now()
    flow = Workflow(name="upstream_checks", cache_dir=output / "pydra", input_spec={"run": str}, run=str(output))
    results = []
    task = mark.task(run_suite)
    for index, check in enumerate(checks.values()):
        cwd = Path(check["working_directory"])
        cwd.mkdir(exist_ok=True)
        node = task(name=f"suite_{index}", checkout=str(cwd), command=check["command"], log=check["log"])
        flow.add(node)
        results.append((node.name, node.lzout.out))
    flow.set_output(results)
    outcome = flow(plugin="serial").output
    for (node, _), check in zip(results, checks.values(), strict=True):
        check["exit_code"] = getattr(outcome, node)
    report = {"started_at": started_at, "finished_at": time_now(), "checks": list(checks.values())}
    write_atomic(output / "summary.json", encode_json(report))
    return report
