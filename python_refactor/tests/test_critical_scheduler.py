import argparse
from dataclasses import replace
from graphlib import CycleError
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Event
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from nextneopi import native_pipeline as pipeline
from nextneopi.task_graph import (ArtifactTask, CriticalSchedule, HostSample, IdleBackfill, TaskDemand,
                                  execute_artifacts, execute_graph)


def host(ticks=(0, 0, 0)):
    return HostSample(ticks, 286 << 20, 512 << 20, 10, 20, 30)


def policy(graph, budget=80, **overrides):
    return CriticalSchedule(budget, {name: overrides.get(name, TaskDemand(1)) for name in graph})


class CriticalDispatch(unittest.TestCase):
    def test_fifo_and_weighted_path_reconsider_newly_unlocked_tasks(self):
        graph = {"a": (), "b": (), "c": ("b",), "d": ("c",), "z": ("b",), "end": ("d", "z")}
        critical = policy(graph, z=TaskDemand(1, weight=3))
        self.assertEqual(critical.ranks(graph)["b"], 5)
        for mode, expected in [(None, "abczd"), (critical, "bzcda")]:
            order = []
            execute_graph(graph, order.append, lambda *_: None, workers=1, schedule=mode)
            self.assertEqual(order, list(expected) + ["end"])

    def test_fifo_unlocked_group_tie_break(self):
        graph = {"a": (), "b": (), "c": ("a",), "d": ("b",)}
        for names in (graph, dict(reversed(graph.items()))):
            order = []
            execute_graph(names, order.append, lambda *_: None, workers=1, schedule=policy(names))
            self.assertEqual(order, list("abcd"))

    def test_budget_bypasses_large_job_and_refills_after_completion(self):
        graph = {"a": (), "b": (), "c": (), "d": ()}
        schedule = policy(graph, 4, a=TaskDemand(3), b=TaskDemand(3), d=TaskDemand(6))
        order, active = [], set()
        filled = Event()

        def start(name):
            active.add(name)
            order.append(name)
            self.assertLessEqual(len(active), 2)
            self.assertLessEqual(sum(min(schedule.demands[n].cpus, 4) for n in active), 4)
            if name == "c":
                filled.set()

        def run(name):
            if name == "a":
                self.assertTrue(filled.wait(3))

        execute_graph(graph, run, lambda name, _: active.remove(name), workers=2, schedule=schedule, started=start)
        self.assertEqual(order, list("acbd"))

    def test_mixcr_yields_to_ready_work_reserves_next_slot_and_can_fill_tail(self):
        graph = {"dna": (), "realign": ("dna",), "m1": (), "m2": (), "m3": ()}
        mix = TaskDemand(16, background=True)
        sched = policy(graph, dna=TaskDemand(18), realign=TaskDemand(16), m1=mix, m2=mix, m3=mix)
        ranks = sched.ranks(graph)
        self.assertEqual(sched.choose(["m1", "realign"], [], graph, ranks, 3), "realign")
        self.assertIsNone(sched.choose(["m2"], ["dna", "m1"], ["realign", "m2"], ranks, 3))
        self.assertEqual(sched.choose(["m2"], ["dna", "m1"], ["realign", "m2"], ranks, 4), "m2")
        self.assertEqual(sched.choose(["m3"], ["m1", "m2"], ["m3"], ranks, 3), "m3")
        self.assertIsNone(sched.choose(["m3"], ["m1", "m2"], ["m3"], ranks, 2))

    def test_failure_does_not_release_child_or_dispatch_more(self):
        graph = {"a": (), "b": (), "c": ("a",)}
        order = []
        with self.assertRaisesRegex(RuntimeError, "failed"):
            execute_graph(graph, Mock(side_effect=RuntimeError("failed")), Mock(),
                          workers=1, schedule=policy(graph), started=order.append)
        self.assertEqual(order, ["a"])

    def test_invalid_limits_and_graph_fail_before_execution(self):
        run = Mock()
        with self.assertRaises(ValueError):
            TaskDemand(0)
        with self.assertRaises(ValueError):
            policy({}, 0)
        with self.assertRaises(ValueError):
            execute_graph({"a": ()}, run, Mock(), schedule=policy({}))
        with self.assertRaises(CycleError):
            execute_graph({"a": ("a",)}, run, Mock(), schedule=policy({"a": ()}))
        run.assert_not_called()


class IdleDispatch(unittest.TestCase):
    def test_idle_backfill_records_only_one_extra_and_preserves_cache(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            status = root / "execution.json"
            release, blocked = Event(), Event()
            calls = []

            def write(name):
                calls.append(name)
                if name == "a":
                    blocked.set()
                    self.assertTrue(release.wait(3))
                elif name == "b":
                    self.assertTrue(blocked.wait(3))
                    release.set()
                (root / name).touch()

            tasks = {n: ArtifactTask((), (root / n,), lambda n=n: write(n)) for n in "abc"}
            samples = iter([host(), host((1000, 644, 15))])
            sched = CriticalSchedule(80, {"a": TaskDemand(80), "b": TaskDemand(12), "c": TaskDemand(4)},
                                     IdleBackfill(96, lambda: next(samples, None), seconds=0.01))
            report = execute_artifacts(tasks, status, workers=8, identity={}, schedule=sched)
            self.assertEqual(report, json.loads(status.read_text()))
            self.assertEqual(report["scheduler"]["burst_limit"], 128)
            extra = report["tasks"]["b"]["idle_backfill"]
            self.assertEqual((extra["reserved_before"], extra["reserved_after"], extra["idle_percent"]), (80, 92, 64.4))
            self.assertNotIn("idle_backfill", report["tasks"]["c"])
            self.assertCountEqual(calls, "abc")
            cached = execute_artifacts(tasks, status, workers=1, identity={})
            self.assertEqual({r["state"] for r in cached["tasks"].values()}, {"CACHED"})
            self.assertNotIn("scheduler", cached)

    def test_bad_or_busy_samples_fail_closed(self):
        for sample in (None, (0, 0, 0), (100, 30, 0), (100, 70, 11), (100, 101, 0), (100, 60, -1)):
            with self.subTest(sample=sample):
                after = host(sample) if sample else None
                self.assertIsNone(IdleBackfill(96, lambda: after).approve(host(), 80, 16))

    def test_memory_swap_and_pressure_veto_even_with_idle_cpus(self):
        idle = host((1000, 980, 0))
        for sample in (None, idle.ticks, replace(idle, available_kib=100 << 20),
                       replace(idle, swap_in=11), replace(idle, swap_out=21), replace(idle, swap_in=0),
                       replace(idle, memory_stall_us=31), replace(idle, available_kib=513 << 20)):
            with self.subTest(sample=sample):
                self.assertIsNone(IdleBackfill(96, lambda: sample).approve(host(), 80, 16))
        probe = IdleBackfill(96, lambda: idle)
        self.assertIsNone(probe.approve(replace(host(), available_kib=100 << 20), 80, 16))
        self.assertIsNotNone(probe.approve(host(), 80, 16, 2))
        self.assertIsNone(probe.approve(host(), 80, 16, 3))
        self.assertIsNone(IdleBackfill(96, lambda: replace(idle, available_kib=200 << 20)).approve(host(), 80, 16, 2))

    def test_fresh_windows_admit_three_queued_jobs_without_waiting_for_completion(self):
        # Four long jobs already consume 64 nominal CPUs. A fifth fits normally.
        # No worker is released until the remaining three all enter.
        graph = {name: () for name in "abcdefghi"}
        samples = iter(host((i * 1000, i * 963, 0)) for i in range(7))
        probe = IdleBackfill(96, lambda: next(samples, None), seconds=0.005)
        schedule = CriticalSchedule(80, {n: TaskDemand(16) for n in graph}, probe)
        release = Event()
        entered, extra = [], []

        def run(name):
            if name == "h":
                release.set()
            self.assertTrue(release.wait(3))

        execute_graph(graph, run, lambda *_: None, workers=8, started=entered.append, schedule=schedule,
                      backfilled=lambda n, evidence: extra.append((n, evidence)))
        self.assertEqual(entered, list(graph))
        self.assertEqual([n for n, _ in extra], list("fgh"))
        self.assertEqual([e["reserved_after"] for _, e in extra], [96, 112, 128])
        self.assertEqual([e["extra_running_before"] for _, e in extra], [0, 1, 2])
        self.assertTrue(all(e["min_available_gib"] > e["required_gib"] for _, e in extra))

    def test_linux_memory_sample_requires_all_counters_and_units(self):
        files = {"meminfo": "MemTotal: 2000 kB\nMemFree: 3 kB\nMemAvailable: 1800 kB\n",
                 "vmstat": "pswpin 10\npswpout 20\n", "memory": "some avg10=0.00 total=30\nfull total=2\n"}
        with (patch.object(pipeline, "_cpu_ticks", return_value=(100, 95, 2)),
              patch.object(Path, "read_text", lambda path: files[path.name])):
            self.assertEqual(pipeline._host_sample(frozenset({0})), HostSample((100, 95, 2), 1800, 2000, 10, 20, 30))
            for key, value in (("memory", "full total=2"), ("vmstat", "pswpin 10"),
                               ("meminfo", "MemTotal: 2000 kB\nMemAvailable: 1800 MB")):
                with patch.dict(files, {key: value}):
                    self.assertIsNone(pipeline._host_sample(frozenset({0})))
            with patch.dict(files, {"meminfo": "", "vmstat": ""}):
                self.assertIsNone(pipeline._host_sample(frozenset({0})))

    def test_regular_completion_reopens_extra_slot_while_prior_admission_runs(self):
        graph = {n: () for n in "abcd"}
        samples = iter(host((i * 1000, i * 970, 0)) for i in range(8))
        probe = IdleBackfill(96, lambda: next(samples, None), seconds=0.005, max_extra=1)
        schedule = CriticalSchedule(80, {"a": TaskDemand(16), "b": TaskDemand(64),
                                         "c": TaskDemand(16), "d": TaskDemand(16)}, probe)
        first, second = Event(), Event()
        extra = []

        def run(name):
            if name == "c":
                first.set()
            if name == "d":
                second.set()
            self.assertTrue((first if name == "a" else second).wait(3))

        execute_graph(graph, run, lambda *_: None, workers=3, schedule=schedule,
                      backfilled=lambda n, _: extra.append(n))
        self.assertEqual(extra, ["c", "d"])

    def test_observer_failure_does_not_dispatch_waiting_or_burst_tasks(self):
        graph = {"a": (), "b": (), "c": ("a",)}
        sched = CriticalSchedule(80, {"a": TaskDemand(80), "b": TaskDemand(16), "c": TaskDemand(1)},
                                 IdleBackfill(96, lambda: None, seconds=0.005))
        started = []
        with self.assertRaisesRegex(RuntimeError, "observer"):
            execute_graph(graph, lambda name: name, Mock(side_effect=RuntimeError("observer")),
                          workers=8, started=started.append, schedule=sched)
        self.assertEqual(started, ["a"])

    def test_affinity_guest_ticks_and_missing_proc(self):
        cpus = frozenset((1, 3))
        raw = "cpu0 99 0 0 0 0\ncpu1 1 2 3 4 5 6 7 8 9 10\ncpu3 1 1 1 1 1 1 1 1\n"
        with patch.object(pipeline, "_available_cpus", return_value=cpus):
            with patch.object(Path, "read_text", return_value=raw):
                self.assertEqual(pipeline._cpu_ticks(cpus), (44, 5, 6))
                self.assertIsNone(pipeline._cpu_ticks(frozenset((1,))))
            with patch.object(Path, "read_text", side_effect=OSError):
                self.assertIsNone(pipeline._cpu_ticks(cpus))

    def test_no_burst_for_background_model_groups_oversize_or_full_slots(self):
        model = TaskDemand(12, exclusive_group="models")
        jobs = {"active": TaskDemand(80), "big": TaskDemand(96), "model": model, "other": model,
                "mix": TaskDemand(12, background=True), "small": TaskDemand(16)}
        sched = CriticalSchedule(80, jobs, IdleBackfill(96, Mock()))
        ranks = dict.fromkeys(jobs, 1)
        for running, ready, workers in [("active", "model", 8), ("active", "mix", 8),
                                        ("big", "small", 8), ("active", "small", 1)]:
            self.assertIsNone(sched.choose([ready], [running], jobs, ranks, workers, burst=True))
        self.assertIsNone(sched.choose(["other"], ["model"], jobs, ranks, 8))


class NativeSchedule(unittest.TestCase):
    def test_external_trim_and_licensed_mixcr_reservations(self):
        rt = SimpleNamespace(threads=16, options={"fastp_engine": "fastp", "fastp_threads": 8,
                                                 "mixcr_engine": "licensed_reference", "mixcr_read_workers": 10})
        self.assertEqual(pipeline._task_demand("case/tumor_DNA.trim", rt, "fastq"), TaskDemand(8))
        self.assertEqual(pipeline._task_demand("case/tumor_DNA.mixcr", rt, "fastq"), TaskDemand(10, background=True))

    def test_plan_and_replay_96_cpu_queue(self):
        parser = argparse.ArgumentParser()
        pipeline.add_arguments(parser)
        argv = ["--manifest", "manifest", "--config", "config", "--output", "out", "--plan-only", "--workers", "8"]
        rt = SimpleNamespace(threads=16, memory=64, options={"dna_shard_workers": 8, "variant_shard_workers": 12,
                                                 "fusion_intra_op_threads": 96, "mixcr_read_workers": 16})
        batch = SimpleNamespace(container="fastq")
        active = ["case/normal_DNA.realign", "case/germline", "case/normal_DNA.mixcr", "case/tumor_DNA.mixcr"]
        ready = ["case/tumor_DNA.alignment_qc", "case/manta", "case/mutect2", "case/hla_extract", "case/tumor_DNA.realign"]
        graph = {n: () for n in active + ready}
        graph.update({"case/varscan": (active[0], ready[-1]), "case/consensus": ("case/varscan", "case/mutect2"),
                      "case/fusion_reports": ("case/manta",), "case/normal_DNA.dna": ()})
        tasks = {n: ArtifactTask(parents, (), Mock()) for n, parents in graph.items()}
        self.assertIsNone(pipeline._schedule(parser.parse_args(argv), rt, batch, tasks))
        with self.assertRaises(ValueError):
            pipeline._schedule(parser.parse_args(argv + ["--idle-backfill"]), rt, batch, tasks)
        args = parser.parse_args(argv + ["--scheduler", "critical", "--idle-backfill"])
        with (patch.object(pipeline, "_available_cpus", return_value=frozenset(range(96))),
              patch.object(pipeline, "parse_batch", return_value=batch),
              patch.object(pipeline, "build_tasks", return_value=tasks),
              patch.object(pipeline, "load_runtime", return_value=rt),
              patch.object(Path, "read_text", return_value="fixture")):
            schedule = pipeline._schedule(args, rt, batch, tasks)
            plan = pipeline.launch(args)
        self.assertEqual(plan["scheduler"], schedule.describe(graph))
        self.assertEqual((plan["workers"], schedule.cpu_budget, schedule.burst_limit), (8, 80, 128))
        self.assertEqual(schedule.demands["case/fusion_reports"].cpus, 96)
        self.assertEqual(schedule.demands["case/normal_DNA.dna"].cpus, 18)
        ranks = schedule.ranks(graph)
        self.assertIsNone(schedule.choose(ready, active, graph, ranks, 8))
        self.assertEqual(schedule.choose(ready, active, graph, ranks, 8, burst=True), "case/tumor_DNA.realign")
        self.assertIsNone(schedule.choose(ready, active, graph, ranks, 4, burst=True))
        with patch.object(pipeline, "_available_cpus", return_value=frozenset(range(6))):
            args.cpu_budget = 80
            self.assertEqual(pipeline._schedule(args, rt, batch, tasks).cpu_budget, 6)
