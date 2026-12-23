"""Release selection, graph and resource isolation. All inputs here are synthetic."""
from argparse import Namespace
from dataclasses import replace
from functools import partial
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

from nextneopi import native_pipeline as pipeline, release_profiles as profiles
from nextneopi.native_runtime import Runtime
from nextneopi.task_graph import ArtifactTask
from nextneopi.upstream_inputs import CaseInputs, InputBatch, SampleLane


class ReleaseTests(TestCase):
    def setUp(self):
        lanes = tuple(SampleLane("demo", role, Path("r1"), Path("r2"), "paired", None, "female")
                      for role in profiles.ROLES)
        self.batch = InputBatch("fastq", "wes", "standard", "sureSelectV6",
                                (CaseInputs("demo", lanes, None, "female"),))
        self.runtime = Runtime(Path("resources"), {}, {}, {"mixcr_read_workers": 16}, 16, 64, 40)
        self.args = Namespace(profile="accelerated", workers=None, scheduler=None, idle_backfill=False,
                              cpu_budget=None, until="report")

    def test_shared_decisions_and_separate_queues(self):
        modes = [profiles.configure(self.runtime, self.batch, Namespace(**{**vars(self.args), "profile": name}))
                 for name in profiles.PROFILES]
        (serial_rt, serial), (fast_rt, fast) = modes
        self.assertEqual(serial_rt.options, fast_rt.options)
        self.assertTrue(serial_rt.options["mixcr_seeded_dna_validation"])
        self.assertEqual(serial_rt.options["mixcr_engine"], "python")
        self.assertFalse(serial_rt.options["mixcr_cuda"])
        self.assertEqual((serial["workers"], fast["workers"]), (1, 4))
        for role in profiles.ROLES:
            self.assertEqual(serial["tasks"][role+".mixcr"], fast["tasks"][role+".mixcr"])
            self.assertFalse(serial["tasks"][role+".trim"]["trim_bgzf"])
            self.assertTrue(fast["tasks"][role+".trim"]["trim_bgzf"])
        self.assertEqual(fast["tasks"]["strelka"]["variant_shard_workers"], 20)
        self.assertEqual(fast_rt.options["variant_shard_workers"], 12)
        self.assertEqual(self.runtime.options, {"mixcr_read_workers": 16})

    def test_large_read_loops_never_overlap_even_with_free_cores(self):
        rt, release = profiles.configure(self.runtime, self.batch, self.args)
        tasks = {}
        for name, options in release["tasks"].items():
            tasks[name] = ArtifactTask((), (), partial(str, profiles.for_task(rt, options)))
        fusion = "arriba_native_evidence"
        tasks[fusion] = ArtifactTask((), (), partial(str, "bam"))
        args = Namespace(scheduler="critical", workers=4, idle_backfill=False, cpu_budget=250)
        with patch.object(pipeline, "_available_cpus", return_value=range(256)):
            schedule = pipeline._schedule(args, rt, self.batch, tasks, release)
        expected = {"normal_DNA.mixcr": 90, "tumor_DNA.mixcr": 90, "tumor_RNA.mixcr": 86,
                    "hla_rna": 8, "strelka": 20, "normal_DNA.trim": 8}
        for job, cpus in expected.items():
            self.assertEqual(schedule.demands[job].cpus, cpus)
        for busy, ready in [(fusion, "normal_DNA.mixcr"), ("tumor_DNA.mixcr", fusion),
                            ("tumor_RNA.mixcr", "tumor_DNA.mixcr")]:
            self.assertIsNone(schedule.choose([ready], [busy], {ready}, {ready: 1}, 4))

    def test_reject_old_options_and_staged_outputs(self):
        for overrides in ({"mixcr_engine": "licensed_reference"}, {"mixcr_cuda": True},
                          {"mixcr_seeded_dna_validation": False}, {"mixcr_read_workers": 3},
                          {"hla_input_orders": ["legacy"]}, {"fastp_flags": ["-q", "10"]}):
            with self.subTest(overrides=overrides), self.assertRaises(ValueError):
                profiles.configure(replace(self.runtime, options=overrides), self.batch, self.args)
        with self.assertRaises(ValueError):
            profiles.configure(replace(self.runtime, paths={"arriba_chimeric_bam": Path("old")}),
                               self.batch, self.args)
        with patch.dict("os.environ", {"NEXTNEOPI_DNA_TRIM_STREAM": "gpu"}), self.assertRaises(ValueError):
            profiles.configure(self.runtime, self.batch, self.args)

    def test_no_partial_or_unknown_release(self):
        with self.assertRaises(ValueError):
            profiles.verify_graph({}, profiles.profile_settings("accuracy"))
        with self.assertRaises(ValueError):
            profiles.profile_settings("old")
        for k, value in (("workers", 1), ("until", "dna"), ("scheduler", "fifo"), ("idle_backfill", True)):
            with self.subTest(k=k), self.assertRaises(ValueError):
                profiles.configure(self.runtime, self.batch, Namespace(**{**vars(self.args), k: value}))
