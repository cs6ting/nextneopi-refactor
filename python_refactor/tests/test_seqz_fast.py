"""Synthetic tests for the optional Sequenza acceleration path."""
from array import array
from random import Random
from unittest import TestCase
from unittest.mock import patch
from nextneopi import _seqz_batch as batch
from nextneopi._seqz_shards import _balance_parts
from nextneopi.base_alignment_quality import ERROR_PROBABILITY, GAP_OPEN, GAP_EXTEND


class SeqzBatchTest(TestCase):
    def test_no_compiler_is_a_scalar_fallback(self):
        with patch.object(batch.shutil, "which", return_value=None):
            self.assertIsNone(batch.kernel.__wrapped__())
        for n, rows in [(25, [b""] * 8), (25, [b""] * 9), (1, [b""] * 8), (1001, [b""] * 8)]:
            self.assertIsNone(batch.evaluate(None, n, rows))

    def test_vector_quality_is_identical_across_shapes(self):
        fn = batch.kernel()
        if fn is None:
            self.skipTest("requires AVX512F and a C++17 compiler")
        try:
            from nextneopi._baq_array import single_block_qualities
        except ImportError:
            self.skipTest("requires Numba")
        rng = Random(8379)
        for n in (8, 9, 25, 75, 100, 151, 250, 1000):
            expected = bytearray()
            packet = []
            for i in range(32):
                ref = "".join(rng.choices("ACGTN", k=n + 6))
                read = ref[3:-3] if i % 2 else "".join(rng.choices("ACGTN", k=n))
                q = array("B", rng.choices((0, 1, 5, 20, 30, 38, 90, 130, 200), k=n))
                packet.append((ref + read).encode() + bytes(q))
                expected.extend(single_block_qualities(ref, read, q, ERROR_PROBABILITY, GAP_OPEN, GAP_EXTEND, 3))
            self.assertEqual(batch.evaluate(fn, n, packet), expected)

    def test_balance_preserves_all_chromosomes_and_single_worker(self):
        weights = {"a": 54, "b": 50, "c": 31, "d": 5}
        self.assertEqual(_balance_parts(weights, 1), dict.fromkeys(weights, 1))
        self.assertEqual(_balance_parts({"a": 0, "b": 0}, 8), {"a": 1, "b": 1})
        for workers in (2, 8, 16):
            parts = _balance_parts(weights, workers)
            self.assertEqual(set(parts), set(weights))
            for k in weights:
                self.assertGreaterEqual(parts[k], 1)
                self.assertEqual(parts[k], int(parts[k]))
