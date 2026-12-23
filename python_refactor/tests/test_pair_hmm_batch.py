"""Synthetic release contract tests. No experimental resources required."""
from argparse import Namespace
from dataclasses import replace
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from nextneopi import pair_hmm_batch as batch, release_profiles
from nextneopi.native_runtime import Runtime
from nextneopi.pair_hmm import ReadLikelihoodInput
from nextneopi.upstream_inputs import CaseInputs, InputBatch, SampleLane


class DispatchTests(TestCase):
    def test_cpu_runtime_never_loads_cuda_for_tiny_or_long_batches(self):
        small = ReadLikelihoodInput(b"ACGT",bytes([35])*4)
        long = ReadLikelihoodInput(b"A"*161,bytes([30])*161)
        expected = (-4., -1.)
        with patch.object(batch, "_kernel", side_effect=AssertionError("unexpected GPU")), \
                patch.object(batch,"read_single_precision_likelihoods",return_value=expected) as cpu:
            for inputs in ([], [small], [long]*130):
                result = batch.run_cuda_shard(batch.score_batch, inputs, (b"A"*110,b"T"*110))
                self.assertEqual(result,[expected]*len(inputs))
                self.assertFalse(batch.enabled())
            self.assertEqual(cpu.call_count,131)
            self.assertTrue(cpu.call_args.kwargs["fused"])

    def test_no_implicit_gpu_and_no_state_leaks_after_failed_worker(self):
        self.assertFalse(batch.enabled())
        with self.assertRaises(RuntimeError):
            batch.score_batch([],())
        def fail():
            self.assertTrue(batch.enabled())
            raise ValueError("device unavailable")
        with self.assertRaisesRegex(ValueError,"device unavailable"):
            batch.run_cuda_shard(fail)
        self.assertFalse(batch.enabled())

    def test_batch_layout_and_underflow_are_preserved(self):
        example = ReadLikelihoodInput(b"ACGT"*25,bytes([33])*100)
        inputs = [example]*128
        candidates=(b"AC"*50,b"T"*101)
        class Fake:
            arch=89
            def launch(self, rows, haps, read_offsets, hap_offsets, stats):
                assert rows.shape==(len(inputs)*100,8)
                assert haps==b"".join(candidates)
                assert read_offsets[-1]==len(rows)
                assert hap_offsets.tolist()==[0,100,201]
                out=np.full((128,2),.25,dtype=np.float32)
                out[12,1]=np.float32(0)
                return out
        with patch.object(batch,"njit",True), patch.object(batch,"_kernel",return_value=Fake()), \
                patch.object(batch,"forward_likelihood",return_value=-901.) as fallback:
            result=batch.run_cuda_shard(batch.score_batch,inputs,candidates)
        self.assertEqual(len(result),128)
        self.assertEqual(result[12][0],result[0][0])
        self.assertEqual(result[12][1],-901.)
        self.assertEqual(fallback.call_count,1)
        self.assertEqual(fallback.call_args.args[1],candidates[1])

    def test_no_cross_configuration_between_consumers_or_nvscore(self):
        rt=Runtime(Path("."),{},{},{},16,64,40)
        lanes=tuple(SampleLane("demo",role,Path("r1"),Path("r2"),"paired",None,"female")
                    for role in release_profiles.ROLES)
        study=InputBatch("fastq","wes","standard","sureSelectV6",(CaseInputs("demo",lanes,None,"female"),))
        for profile in release_profiles.PROFILES:
            args=Namespace(profile=profile,workers=None,scheduler=None,idle_backfill=False,cpu_budget=None,until="report")
            base,settings=release_profiles.configure(rt,study,args)
            for step,key in (("germline","germline_pairhmm_device"),("mutect2","mutect_pairhmm_device")):
                actual,plan=release_profiles.configure(replace(rt,options={key:"cuda-fp32"}),study,args)
                self.assertEqual(base,actual)
                self.assertEqual(plan['tasks'].pop(step),{key:"cuda-fp32"})
                self.assertEqual(plan,settings)
                with self.assertRaises(ValueError):
                    release_profiles.configure(replace(rt,options={key:"fast-math"}),study,args)
            options={"germline_pairhmm_device":"cuda-fp32","nvscore_device":"cuda-fp32"}
            _,plan=release_profiles.configure(replace(rt,options=options),study,args)
            self.assertEqual(plan["tasks"]["germline"],{**options,"nvscore_reuse_model":True})
