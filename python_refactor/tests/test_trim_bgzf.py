"""Equivalence, transactional failure and opt-in checks for the BGZF fast path."""
from collections import Counter
import gzip
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import pysam
from nextneopi import native_pipeline, paired_read_trimming as trim, paired_read_qc as qc


class PairedBgzfTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.ins = tuple(self.root / f"in{n}.gz" for n in (1, 2))
        self.outs = tuple(self.root / f"out{n}.gz" for n in (1, 2))
        self.report = self.root / "report.json"

    def run_trim(self, **options):
        rt = SimpleNamespace(options=options, threads=16)
        native_pipeline.trim(rt, self.ins, self.outs, self.report, self.root)

    def require_tools(self):
        if not shutil.which("g++"):
            self.skipTest("g++ not present")
        probe = subprocess.run(["g++", "-std=c++17", "-x", "c++", "-", "-ldeflate",
                                "-o", str(self.root / "probe")],
                               input=b"#include <libdeflate.h>\nint main(){}\n", capture_output=True)
        if probe.returncode:
            self.skipTest("Requires C++17 and libdeflate development files")

    def test_opt_in_only(self):
        with patch.object(native_pipeline, "write_trimmed_pairs") as baseline:
            self.run_trim()
            baseline.assert_called_once()
        with self.assertRaises(ValueError):
            self.run_trim(trim_bgzf=True, fastp_flags=["-q", "10"])
        for threads in (True, -1, 0, 3, 17, 8.0):
            with self.subTest(threads=threads), self.assertRaises(ValueError):
                self.run_trim(trim_bgzf=True, trim_bgzf_threads=threads)

    def test_exact_output_and_sampling(self):
        self.require_tools()
        rows = []
        for i in range(qc.BATCH_SIZE + 11):
            head = f"read{i} mate".encode()
            q = b"!" if i % 97 == 0 else b"I"
            a = b"ACGT" * 10 if i % 7 else b"N" * 6 + b"ACT" * 8
            b = b"ACGT" * 10 if (i // 256) % 16 else b"A" * 39
            rows.append(((head, a, q * len(a)), (head, b, q * len(b))))
        for m, path in enumerate(self.ins):
            with pysam.BGZFile(str(path), "wb") as stream:
                for row in rows:
                    stream.write(trim._record(*row[m]))
        self.run_trim(trim_bgzf=True, trim_bgzf_threads=8)
        counts = Counter()
        expected = [bytearray(), bytearray()]
        state = qc.PairedReadQC(8)
        for start in range(0, len(rows), qc.BATCH_SIZE):
            part, stats, hashes, blocks = trim._trim_batch(
                rows[start:start+qc.BATCH_SIZE], start, False, 8, (False, False), trim.DEFAULT_TRIM)
            counts.update(part)
            state.merge_batch(stats, hashes)
            for data, block in zip(expected, blocks, strict=True):
                data.extend(block)
        for path, data in zip(self.outs, expected, strict=True):
            self.assertEqual(gzip.decompress(path.read_bytes()), bytes(data))
        report = json.loads(self.report.read_bytes())
        self.assertEqual(report, state.report(counts, report["command"]))

    def test_corrupt_input_preserves_old_files(self):
        self.require_tools()
        for p in (*self.outs, self.report):
            p.write_bytes(b"prior")
        for p in self.ins:
            with pysam.BGZFile(str(p), "wb") as out:
                out.write(b"@pair\nACGT\n+\nIIII\n")
        self.ins[1].write_bytes(self.ins[1].read_bytes()[:-30])
        with self.assertRaises(ValueError):
            self.run_trim(trim_bgzf=True)
        for p in (*self.outs, self.report):
            self.assertEqual(p.read_bytes(), b"prior")
