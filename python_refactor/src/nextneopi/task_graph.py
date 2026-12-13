"""Run a dependency graph with Python and report when each task finishes."""

from collections import deque
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from dataclasses import dataclass
import fcntl
from graphlib import TopologicalSorter
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Callable, Iterable, Mapping, TypeVar


Result = TypeVar("Result")


@dataclass(frozen=True)
class ArtifactTask:
    parents: tuple[str, ...]
    outputs: tuple[Path, ...]
    run: Callable[[], None]
    discover: Callable[[], Iterable[Path]] | None = None


def execute_graph(
    dependencies: Mapping[str, Iterable[str]],
    run: Callable[[str], Result],
    finished: Callable[[str, Future[Result]], None],
    workers: int = 1,
) -> None:
    """Dispatch ready tasks and stop dispatching if a task or its observer fails."""
    if workers < 1:
        raise ValueError("The workflow needs at least one worker")
    graph = {key: tuple(parents) for key, parents in dependencies.items()}
    missing = {parent for parents in graph.values() for parent in parents if parent not in graph}
    if missing:
        raise ValueError(f"Unknown task dependencies: {', '.join(sorted(missing))}")
    order = TopologicalSorter(graph)
    order.prepare()
    ready = deque()
    active = {}
    failure = None
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while active or (failure is None and order.is_active()):
            if failure is None:
                ready.extend(sorted(order.get_ready()))
                while ready and len(active) < workers:
                    name = ready.popleft()
                    active[pool.submit(run, name)] = name
            done, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in sorted(done, key=active.__getitem__):
                name = active.pop(future)
                try:
                    finished(name, future)
                    future.result()
                except Exception as error:
                    if failure is None:
                        failure = error
                else:
                    order.done(name)
    if failure is not None:
        raise failure


def write_status(path: Path, report: dict) -> None:
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(report, stream, ensure_ascii=False, indent=2)
            stream.write("\n")
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def file_stamp(path: Path) -> list[int]:
    details = path.stat()
    return [details.st_dev, details.st_ino, details.st_mtime_ns, details.st_size]


def execute_artifacts(
    tasks: Mapping[str, ArtifactTask], status: Path, *, workers: int = 1, identity: dict | None = None,
    refresh_inputs: bool = False,
) -> dict:
    outputs = [path.resolve() for task in tasks.values() for path in task.outputs]
    if len(outputs) != len(set(outputs)) or status.resolve() in outputs or status.with_suffix(".lock").resolve() in outputs:
        raise ValueError("Each workflow artifact must be assigned to one task and separate from the status files")
    status.parent.mkdir(parents=True, exist_ok=True)
    with status.with_suffix(".lock").open("ab") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        previous = {}
        if identity is not None and status.is_file():
            previous = json.loads(status.read_text(encoding="utf-8"))
            if previous.get("identity") != identity:
                if not refresh_inputs:
                    raise ValueError("Inputs or settings changed. Use a new workflow output directory.")
                previous = {}
        checkpoints = previous.get("checkpoints", {})
        records = {}
        for name, task in tasks.items():
            records[name] = {"state": "PENDING", "outputs": [str(path) for path in task.outputs]}
        report = {"state": "RUNNING", "identity": identity, "tasks": records, "checkpoints": checkpoints}

        def run(name):
            task = tasks[name]
            old = checkpoints.get(name, {})
            parents = {parent: records[parent]["fingerprints"] for parent in task.parents}
            current = task.outputs
            if task.discover is not None and all(path.is_file() for path in current):
                try:
                    current = (*current, *task.discover())
                except (KeyError, OSError, TypeError, ValueError):
                    current = ()
            if current and old.get("parents") == parents and all(path.is_file() for path in current):
                fingerprints = [file_stamp(path) for path in current]
                if old.get("fingerprints") == fingerprints:
                    return "CACHED", fingerprints, parents
            for path in task.outputs:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.unlink(missing_ok=True)
            task.run()
            missing = [str(path) for path in task.outputs if not path.is_file()]
            if missing:
                raise RuntimeError(f"{name} did not produce: {', '.join(missing)}")
            current = task.outputs if task.discover is None else (*task.outputs, *task.discover())
            return "SUCCEEDED", [file_stamp(path) for path in current], parents

        def save():
            write_status(status, report)

        def finished(name, future):
            if error := future.exception():
                records[name].update(state="FAILED", error=str(error))
                checkpoints.pop(name, None)
            else:
                state, fingerprints, parents = future.result()
                records[name].update(state=state, fingerprints=fingerprints)
                checkpoints[name] = {"fingerprints": fingerprints, "parents": parents}
            save()

        try:
            save()
            execute_graph({name: task.parents for name, task in tasks.items()}, run, finished, workers)
            report["state"] = "SUCCEEDED"
        except (Exception, KeyboardInterrupt) as error:
            report.update(state="INTERRUPTED" if isinstance(error, KeyboardInterrupt) else "FAILED", error=str(error))
            raise
        finally:
            save()
        return report
