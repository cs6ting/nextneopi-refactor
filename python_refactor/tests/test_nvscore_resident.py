"""Synthetic NVScore contract tests with no external models or accelerator required."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock, patch

import numpy as np
from nextneopi import nvscore, nvscore_gpu
from nextneopi.native_variants import _score_groups


class ReuseTests(TestCase):
    def test_groups_use_size_preserve_ties_and_keep_each_shard(self):
        with TemporaryDirectory() as root:
            shards = [Path(root) / f"{i}.gz" for i in range(5)]
            for path, size in zip(shards, (6, 10, 5, 5, 8), strict=True):
                path.write_bytes(b"x" * size)
            a, b, c, d, e = shards
            self.assertEqual(_score_groups(shards, 2), [[b, c], [e, a, d]])
            self.assertEqual(_score_groups([], 2), [])
            for value in (True, 0, -1, 0.5):
                with self.assertRaises(ValueError):
                    _score_groups(shards, value)

    def test_score_group_reuses_model_but_calls_each_encoder_independently(self):
        jobs = [(Path(str(n)), Path(f"out{n}")) for n in range(3)]
        with patch.object(nvscore, "load_read_model") as load, patch.object(nvscore, "score_variants") as score:
            nvscore.score_group("bam", "ref", "weights", jobs, batch_size=128, device="cpu")
            load.assert_called_once_with("weights", device="cpu")
            self.assertEqual([call.args[2:4] for call in score.call_args_list], jobs)
            self.assertEqual(len({id(call.kwargs["scorer"]) for call in score.call_args_list}), 1)

    def test_missing_gpu_dependencies_warn_and_keep_cpu(self):
        jobs = [(Path("raw"), Path("scored"))]
        with patch.object(nvscore, "load_read_model") as load, patch.object(nvscore, "score_variants") as run, \
                patch.object(nvscore_gpu, "_libraries", side_effect=ImportError("not installed")), \
                self.assertLogs(level="WARNING") as log:
            nvscore.score_group("bam", "ref", "weights", jobs, batch_size=128, device="cuda-fp32")
            self.assertIn("falling back to CPU", log.output[0])
            load.assert_called_once_with("weights", device="cpu")
            self.assertIs(run.call_args.kwargs['scorer'].func, nvscore.score_read_batch)

    def test_guard_applies_independent_of_label_positive_negative_and_signed_zero(self):
        scores = np.asarray([10.00150, -9.00149, 3.00158, -0.000002, 0.0, np.nan, -np.inf, 3.0001])
        np.testing.assert_array_equal(nvscore_gpu.rounding_boundary(scores),
                                      [True, True, False, True, True, True, True, False])

    def test_cpu_recheck_uses_corresponding_rows_only(self):
        hybrid = Mock()
        reads = np.arange(24).reshape(3, 8)
        annotations = np.arange(21).reshape(3, 7)
        kinds = np.asarray([0, 1, -1])
        first = np.array([3.01, -1.00150, 0.0])
        second = np.array([-1.001499, -0.000001])
        with patch.object(nvscore_gpu, "score_read_batch", side_effect=[first, second]) as call:
            actual = nvscore_gpu.GuardedModel.score(hybrid, reads, annotations, kinds)
        self.assertEqual(call.call_count, 2)
        self.assertIs(call.call_args.args[0], hybrid.cpu)
        for partial, original in zip(call.call_args.args[1:], (reads, annotations, kinds), strict=True):
            np.testing.assert_array_equal(partial, original[1:])
        np.testing.assert_array_equal(actual, np.r_[3.01, second])

    def test_reject_unexpected_library_versions(self):
        with patch.object(nvscore_gpu, "distribution", return_value=Mock(version="8.0")), \
                self.assertRaises(nvscore_gpu.BackendError):
            nvscore_gpu._library("cudnn", "8.9.4.25", "libcudnn.so.8")

    def test_cross_shard_paths_and_hardlinked_indexes_are_protected(self):
        with TemporaryDirectory() as root:
            paths = (Path(root) / name for name in ("a.bam", "ref.fa", "weights.npz", "a.vcf.gz",
                                                   "b.vcf.gz", "out.vcf.gz", "second.vcf.gz"))
            bam, fasta, weights, a, b, out, second = paths
            index = Path(str(b) + ".tbi")
            index.write_bytes(b"prior")
            linked, symlink = out.parent / "hard", out.parent / "soft"
            linked.hardlink_to(index)
            symlink.symlink_to(index)
            for dest in (a, b, linked, symlink, index, Path(str(b) + ".csi"), bam.with_suffix(".bai"),
                         Path(str(fasta) + ".fai"), weights, out, Path(str(out) + ".tbi")):
                with self.subTest(dest=dest), self.assertRaises(ValueError):
                    nvscore._validate_shard_outputs(bam, fasta, weights, [(a, out), (b, dest)])
            nvscore._validate_shard_outputs(bam, fasta, weights, [(a, out), (b, second)])
            self.assertEqual(index.read_bytes(), b"prior")

    def test_multi_shard_cli_request_and_empty_shard_order(self):
        import pysam
        from nextneopi.native_variants import _resident_nvscore

        with TemporaryDirectory() as root:
            shards = []
            for index in range(4):
                directory = Path(root) / str(index)
                directory.mkdir()
                raw = directory / "raw.vcf.gz"
                header = pysam.VariantHeader()
                header.contigs.add("chr1", length=10000)
                with pysam.VariantFile(raw, "wz", header=header) as stream:
                    if index != 1:
                        stream.write(stream.new_record(contig="chr1", start=index, stop=index + 1, alleles=("A", "G")))
                pysam.tabix_index(str(raw), preset="vcf", force=True)
                shards.append(raw)

            rt = Mock(options={"nvscore_device": "cuda-fp32", "nvscore_shard_workers": 1},
                      prefixes={"nvscore": ["inference"]})
            rt.path.side_effect = {"nvscore_weights": Path("weights"), "fasta": Path("fasta")}.__getitem__
            outputs = _resident_nvscore(rt, Path("normal.bam"), shards)
            self.assertEqual([o[1] for o in outputs], [True, False, True, True])
            self.assertEqual([o[0].parent for o in outputs], [s.parent for s in shards])
            rt.python.assert_called_once()
            args = rt.python.call_args.args
            self.assertEqual(args[:2], ("nvscore", "nvscore"))
            self.assertEqual(args.count("--shard"), 2)
            self.assertEqual(args[args.index("--threads") + 1], 16)
            self.assertEqual(args[args.index("--batch-size") + 1], 128)
            self.assertEqual(args[args.index("--device") + 1], "cuda-fp32")
            self.assertEqual(set(args).intersection(shards), {shards[0], shards[2], shards[3]})
