"""Run a dependency graph with Python and report when each task finishes."""

from collections import deque
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from dataclasses import asdict, dataclass
import fcntl
from graphlib import TopologicalSorter
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter
from typing import Callable, Iterable, Mapping, TypeVar
from uuid import uuid4


Result = TypeVar("Result")


@dataclass(frozen=True)
class ArtifactTask:
    parents: tuple[str, ...]
    outputs: tuple[Path, ...]
    run: Callable[[], None]
    discover: Callable[[], Iterable[Path]] | None = None
    # Files resolved while building native tasks, outside the manifest and
    # explicit config paths. The native runner fingerprints these exact files.
    resolved_inputs: tuple[Path, ...] = ()


@dataclass(frozen=True)
class TaskDemand:
    """Admission estimate, relative duration, and optional concurrency restrictions."""

    cpus: int
    weight: int = 1
    background: bool = False
    exclusive_group: str | None = None

    def __post_init__(self):
        if any(type(value) is not int or value < 1 for value in (self.cpus, self.weight)):
            raise ValueError("Task CPU demand and weight must be positive integers")


@dataclass(frozen=True)
class HostSample:
    ticks: tuple[int, int, int]
    available_kib: int
    total_kib: int
    swap_in: int
    swap_out: int
    memory_stall_us: int


@dataclass(frozen=True)
class IdleBackfill:
    """Reassess one foreground admission per fresh, pressure-free window."""

    capacity: int
    sample: Callable[[], HostSample | None]
    seconds: float = 15.0
    memory_gib: int = 64
    max_extra: int = 3

    def __post_init__(self):
        if min(self.capacity, self.memory_gib, self.max_extra) < 1 or not self.seconds > 0:
            raise ValueError("Idle backfill limits and wait time must be positive")

    def approve(self, before, budget: int, cpus: int, extra: int = 0) -> dict | None:
        after = self.sample()
        if not isinstance(before, HostSample) or not isinstance(after, HostSample) or extra >= self.max_extra:
            return None
        # MemAvailable already includes reclaimable pages. Keep host headroom
        # and reserve for recent admissions whose allocations may come later.
        available = min(before.available_kib, after.available_kib)
        reserve = max(16 << 20, after.total_kib // 10) + (extra + 1) * self.memory_gib * (1 << 20)
        if (before.total_kib != after.total_kib or available < reserve
                or max(before.available_kib, after.available_kib) > after.total_kib
                or before.swap_in != after.swap_in or before.swap_out != after.swap_out
                or before.memory_stall_us != after.memory_stall_us):
            return None
        total, idle, io = (b - a for a, b in zip(before.ticks, after.ticks, strict=True))
        # Leave room for at least one more such task, or the configured
        # headroom, whichever is larger. I/O wait never counts as idle.
        if (total <= 0 or min(idle, io) < 0 or idle + io > total or io * 10 > total
                or idle * self.capacity < (cpus + max(cpus, self.capacity - budget)) * total):
            return None
        return {"window_seconds": self.seconds, "idle_percent": round(100 * idle / total, 2),
                "min_available_gib": round(available / (1 << 20), 2), "required_gib": round(reserve / (1 << 20), 2),
                "swap_pages_delta": 0, "memory_stall_us_delta": 0, "extra_running_before": extra,
                "io_wait_percent": round(100 * io / total, 2)}


@dataclass(frozen=True)
class CriticalSchedule:
    cpu_budget: int
    demands: Mapping[str, TaskDemand]
    backfill: IdleBackfill | None = None

    def __post_init__(self):
        if type(self.cpu_budget) is not int or self.cpu_budget < 1:
            raise ValueError("CPU budget must be a positive integer")
        if self.backfill and self.cpu_budget > self.backfill.capacity:
            raise ValueError("CPU budget exceeds available CPU capacity")

    @property
    def burst_step(self) -> int:
        return min(self.cpu_budget, self.backfill.capacity // 6) if self.backfill else 0

    @property
    def burst_limit(self) -> int:
        # Nominal reservations may exceed the physical CPU count only after
        # measured idle time confirms that prior reservations are underused.
        return self.cpu_budget + self.burst_step * (self.backfill.max_extra if self.backfill else 0)

    def ranks(self, graph: Mapping[str, tuple[str, ...]]) -> dict[str, int]:
        """Longest weighted path through each node, counting a shared suffix once."""
        if graph.keys() != self.demands.keys():
            raise ValueError("CPU demands must cover exactly the scheduled tasks")
        ranks = {name: 0 for name in graph}
        for name in reversed(tuple(TopologicalSorter(graph).static_order())):
            ranks[name] += self.demands[name].weight
            for parent in graph[name]:
                if parent not in graph:
                    raise ValueError(f"Unknown task dependency: {parent}")
                ranks[parent] = max(ranks[parent], ranks[name])
        return ranks

    def describe(self, graph: Mapping[str, tuple[str, ...]]) -> dict:
        ranks = self.ranks(graph)
        return {"mode": "critical", "cpu_budget": self.cpu_budget, "burst_limit": self.burst_limit,
                "max_extra": self.backfill.max_extra if self.backfill else 0,
                "extra_memory_gib": self.backfill.memory_gib if self.backfill else None,
                "cpu_capacity": self.backfill.capacity if self.backfill else None,
                "idle_window_seconds": self.backfill.seconds if self.backfill else None,
                "tasks": {name: {**asdict(demand), "rank": ranks[name],
                                 "reserved_cpus": min(demand.cpus, self.cpu_budget)}
                          for name, demand in self.demands.items()}}

    def choose(self, ready, active, pending, ranks, workers, *, burst=False) -> str | None:
        """Backfill with fitting tasks. A single oversized job must run alone."""
        running = [self.demands[name] for name in active]
        if len(running) >= workers:
            return None
        free = self.cpu_budget - sum(item.cpus for item in running)
        groups = {item.exclusive_group for item in running if item.exclusive_group}
        foreground = [name for name in ready if not self.demands[name].background]
        if burst:
            if not foreground or any(item.cpus > self.cpu_budget for item in running):
                return None
            free += self.burst_limit - self.cpu_budget
        # Do not let a long non-preemptible background job block a ready chain.
        # While more work can be unlocked, extra background jobs must leave
        # one worker and enough CPU for the highest-ranked pending foreground.
        if not foreground and any(item.background for item in running):
            upcoming = (name for name in pending if not self.demands[name].background)
            next_task = min(upcoming, key=lambda name: (-ranks[name], name), default=None)
            if next_task is not None:
                if len(running) + 1 >= workers:
                    return None
                free -= self.demands[next_task].cpus
        for name in sorted(foreground or ready, key=lambda name: (-ranks[name], name)):
            demand = self.demands[name]
            if burst and (demand.exclusive_group or demand.cpus > self.burst_step):
                continue
            if demand.exclusive_group not in groups and (not running or demand.cpus <= free):
                return name
        return None


def execute_graph(
    dependencies: Mapping[str, Iterable[str]],
    run: Callable[[str], Result],
    finished: Callable[[str, Future[Result]], None],
    workers: int = 1,
    *, started: Callable[[str], None] | None = None, schedule: CriticalSchedule | None = None,
    backfilled: Callable[[str, dict], None] | None = None,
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
    ranks = schedule.ranks(graph) if schedule else {}
    pending = set(graph) if schedule else set()
    ready = deque()
    active = {}
    failure = None
    extra = set()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        def dispatch(name):
            if started is not None:
                started(name)
            active[pool.submit(run, name)] = name

        while active or (failure is None and order.is_active()):
            candidate = None
            if failure is None:
                # Absorb earlier extra admissions into the ordinary budget as
                # it frees up, even if those extra jobs are still running.
                if extra:
                    free = schedule.cpu_budget - sum(schedule.demands[n].cpus for n in active.values() if n not in extra)
                    for name in active.values():
                        if name in extra and schedule.demands[name].cpus <= free:
                            free -= schedule.demands[name].cpus
                            extra.remove(name)
                ready.extend(sorted(order.get_ready()))
                while ready and len(active) < workers:
                    if schedule is None:
                        name = ready.popleft()
                    else:
                        name = schedule.choose(ready, active.values(), pending, ranks, workers)
                        if name is None:
                            if schedule.backfill and len(extra) < schedule.backfill.max_extra:
                                candidate = schedule.choose(ready, active.values(), pending, ranks, workers, burst=True)
                            break
                        ready.remove(name)
                        pending.remove(name)
                    dispatch(name)
            if candidate is None:
                done, _ = wait(active, return_when=FIRST_COMPLETED)
            else:
                probe = schedule.backfill
                before = probe.sample()
                done, _ = wait(active, timeout=probe.seconds, return_when=FIRST_COMPLETED)
                if not done:
                    evidence = probe.approve(before, schedule.cpu_budget, schedule.demands[candidate].cpus, len(extra))
                    if evidence and not any(future.done() for future in active):
                        evidence["reserved_before"] = sum(schedule.demands[n].cpus for n in active.values())
                        evidence["reserved_after"] = evidence["reserved_before"] + schedule.demands[candidate].cpus
                        extra.add(candidate)
                        ready.remove(candidate)
                        pending.remove(candidate)
                        if backfilled is not None:
                            backfilled(candidate, evidence)
                        dispatch(candidate)
            for future in sorted(done, key=active.__getitem__):
                name = active.pop(future)
                extra.discard(name)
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
            stream.write(json.dumps(report, ensure_ascii=False, separators=(",", ":")))
            stream.write("\n")
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def file_stamp(path: Path) -> list[int]:
    details = path.stat()
    return [details.st_dev, details.st_ino, details.st_mtime_ns, details.st_size, details.st_ctime_ns]


def execute_artifacts(
    tasks: Mapping[str, ArtifactTask], status: Path, *, workers: int = 1, identity: dict | None = None,
    refresh_inputs: bool = False, preparation_seconds: float = 0.0, schedule: CriticalSchedule | None = None,
) -> dict:
    started = perf_counter()
    graph = {name: task.parents for name, task in tasks.items()}
    scheduler_info = schedule.describe(graph) if schedule else None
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
        checkpoints = {name: item for name, item in previous.get("checkpoints", {}).items() if name in tasks}
        records = {}
        for name, task in tasks.items():
            records[name] = {"state": "PENDING", "parents": list(task.parents), "outputs": [str(path) for path in task.outputs]}
        report = {"state": "RUNNING", "identity": identity, "tasks": records, "checkpoints": checkpoints,
                  "workers": workers, "preparation_seconds": preparation_seconds,
                  "attempt": previous.get("attempt", 0) + 1}
        if scheduler_info is not None:
            report["scheduler"] = scheduler_info
        timings = {}

        def evaluate(name):
            task = tasks[name]
            old = checkpoints.get(name, {})
            # A restored link may point to exactly the same inode after a rebuild.
            # Generation IDs also propagate invalidation across interrupted runs.
            parents = {parent: checkpoints[parent]["generation"] for parent in task.parents}
            current = task.outputs
            reusable = old.get("generation") and old.get("parents") == parents
            if reusable and task.discover is not None and all(path.is_file() for path in current):
                try:
                    current = (*current, *task.discover())
                except (KeyError, OSError, TypeError, ValueError):
                    current = ()
            if reusable and current and old.get("outputs") == list(map(str, current)) and all(path.is_file() for path in current):
                fingerprints = [file_stamp(path) for path in current]
                if old.get("fingerprints") == fingerprints:
                    return "CACHED", old
            for path in task.outputs:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.unlink(missing_ok=True)
            task.run()
            missing = [str(path) for path in task.outputs if not path.is_file()]
            if missing:
                raise RuntimeError(f"{name} did not produce: {', '.join(missing)}")
            current = task.outputs if task.discover is None else (*task.outputs, *task.discover())
            if any(not path.is_file() for path in current):
                raise RuntimeError(f"{name} reported a missing or non-file artifact")
            return "SUCCEEDED", {"generation": uuid4().hex, "parents": parents, "outputs": list(map(str, current)),
                                 "fingerprints": [file_stamp(path) for path in current]}

        def run(name):
            begin = perf_counter()
            try:
                return evaluate(name)
            finally:
                timings[name] = (begin - started, perf_counter() - begin)

        def save():
            report["elapsed_seconds"] = perf_counter() - started
            write_status(status, report)

        def dispatched(name):
            # Publish on the scheduler thread so status updates never race.
            records[name].update(state="RUNNING", start_offset_seconds=perf_counter() - started)
            save()

        def finished(name, future):
            offset, duration = timings.pop(name)
            records[name].update(start_offset_seconds=offset, elapsed_seconds=duration)
            if error := future.exception():
                records[name].update(state="FAILED", error=str(error))
                checkpoints.pop(name, None)
            else:
                state, checkpoint = future.result()
                records[name].update(state=state, fingerprints=checkpoint["fingerprints"], outputs=checkpoint["outputs"])
                checkpoints[name] = checkpoint
            save()

        def backfilled(name, evidence):
            records[name]["idle_backfill"] = evidence

        try:
            save()
            execute_graph(graph, run, finished, workers, started=dispatched, schedule=schedule, backfilled=backfilled)
            report["state"] = "SUCCEEDED"
        except (Exception, KeyboardInterrupt) as error:
            report.update(state="INTERRUPTED" if isinstance(error, KeyboardInterrupt) else "FAILED", error=str(error))
            raise
        finally:
            save()
        return report
