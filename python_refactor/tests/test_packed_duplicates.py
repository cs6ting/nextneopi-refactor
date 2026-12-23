"""Synthetic comparisons for packed duplicate storage and Phobos heap tie order."""
from hashlib import sha256
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch

import pysam

from nextneopi import dna_native, duplicate_marking
from nextneopi.native_duplicates import packed_mask
from nextneopi.sambamba_order import _compiled_block_permutation


class PackedDuplicateTests(TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.bam = self.root / "reads.bam"
        self.header = {"HD": {"VN": "1.6", "SO": "queryname"},
                       "SQ": [{"SN": "a", "LN": 100000}, {"SN": "b", "LN": 100000}],
                       "RG": [{"ID": "A", "LB": "x"}]}
        if _compiled_block_permutation is None:
            self.skipTest("No Numba block permutation")
        if dna_native.library("markdup") is None:
            self.skipTest(dna_native._load("markdup")[1])

    def compare(self, limit):
        with pysam.AlignmentFile(self.bam, "rb") as source:
            have = packed_mask(source, 2, limit)
            with patch.object(duplicate_marking, "_SAMBAMBA_BLOCK_BYTES", limit):
                want = duplicate_marking.queryname_duplicate_mask(source, self.root)
            self.assertIsNotNone(have)
            self.assertEqual(have, want)
            return have

    def test_dense_ties_sambamba_reference(self):
        rng = Random(813)
        with pysam.AlignmentFile(self.bam, "wb", header=self.header) as stream:
            for i in range(16000):
                start = 1000 + rng.randrange(180)
                end = start + 150 + rng.randrange(4) * 3
                for mate in (0, 1):
                    read = pysam.AlignedSegment(stream.header)
                    read.query_name = f"READ{i:06}"
                    read.flag = (99, 147)[mate]
                    read.reference_id = read.next_reference_id = 0
                    read.reference_start = (start, end)[mate]
                    read.next_reference_start = (end, start)[mate]
                    read.mapping_quality = 60
                    read.cigarstring = "40M"
                    read.template_length = (end + 40 - start) * (-1 if mate else 1)
                    read.query_sequence = "G" * 40
                    read.query_qualities = [35 + (i % 17 == 0)] * 40
                    read.set_tag("RG", "A")
                    stream.write(read)
        self.assertEqual(sha256(self.compare(1 << 18)).hexdigest(),
                         "080ea7cf1ebc7a4e1c359453bd0b564071194dcc11c1608b861aff4423b505eb")

    def test_interleaved_single_pair_mates_orphans_clipping(self):
        for empty in (False, True):
            rng = Random(853)
            if empty:
                self.header.pop("RG")
            with pysam.AlignmentFile(self.bam, "wb", header=self.header) as stream:
                for i in range(2800):
                    for _ in range(rng.randrange(1,6)):
                        read = pysam.AlignedSegment(stream.header)
                        read.query_name = f"q{i:06}"
                        read.flag = rng.choice([99,147,101,83,163,73,0,0,16,2048,256,1024,97])
                        read.reference_id = rng.randrange(2)
                        read.reference_start = rng.randrange(12)
                        read.cigarstring = rng.choice(["10M", "3H1S9M", "4M1I5M3H", "8M1D1M1S", "4M2N6M"])
                        read.query_sequence = "A"*10
                        if rng.randrange(10):
                            read.query_qualities = [rng.choice([14,15,35])]*10
                        if not empty:
                            read.set_tag("RG","A")
                        stream.write(read)
            for size in (440,2048,1<<20):
                with self.subTest(group=not empty, limit=size):
                    self.compare(size)

    def test_missing_rg_with_declared_group_falls_back(self):
        with pysam.AlignmentFile(self.bam,"wb",header=self.header) as stream:
            stream.write(pysam.AlignedSegment.fromstring("x\t0\ta\t2\t60\t1M\t*\t0\t0\tA\tI", stream.header))
        with pysam.AlignmentFile(self.bam, "rb") as source:
            self.assertIsNone(packed_mask(source, 2, 256))
            self.assertEqual(len(list(source)), 1)

    def test_multiple_groups_use_existing_implementation(self):
        self.header["RG"].append({"ID": "B", "LB": "other"})
        with pysam.AlignmentFile(self.bam, "wb", header=self.header) as out:
            for group in ("A", "B"):
                row = pysam.AlignedSegment.fromstring("p\t16\ta\t12\t50\t2H2M2S\t*\t0\t0\tGTCA\t*", out.header)
                row.set_tag("RG", group)
                out.write(row)
        with pysam.AlignmentFile(self.bam, "rb") as source:
            self.assertIsNone(packed_mask(source, 2, 128))
            self.assertEqual(list(duplicate_marking.queryname_duplicate_mask(source, self.root, packed_threads=2)), [0, 0])

    def test_truncated_bgzf_fails(self):
        with pysam.AlignmentFile(self.bam, "wb", header=self.header):
            pass
        with pysam.AlignmentFile(self.bam, "rb") as source:
            self.bam.write_bytes(self.bam.read_bytes()[:-15])
            with self.assertRaises(OSError):
                packed_mask(source, 2, 1024)

    def test_empty(self):
        with pysam.AlignmentFile(self.bam, "wb", header=self.header):
            pass
        self.assertFalse(self.compare(1024))


class PackedFallbackTests(TestCase):
    def test_missing_compiler_or_numba_preserves_stream_and_mask(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            path = root / "in.bam"
            header = {"HD": {"SO": "queryname"}, "SQ": [{"SN": "a", "LN": 5000}]}
            with pysam.AlignmentFile(path, "wb", header=header) as out:
                for i, quality in enumerate(("####", "IIII")):
                    out.write(pysam.AlignedSegment.fromstring(
                        f"r{i}\t0\ta\t25\t60\t4M\t*\t0\t0\tACGT\t{quality}", out.header))
            for permutation in (None, object()):
                with (self.subTest(have_numba=permutation is not None),
                      patch("nextneopi.native_duplicates._compiled_block_permutation", permutation),
                      patch("nextneopi.native_duplicates.library", return_value=None),
                      pysam.AlignmentFile(path, "rb") as source):
                    self.assertEqual(duplicate_marking.queryname_duplicate_mask(
                        source, root, packed_threads=2), bytearray([1, 0]))

    def test_missing_compression_library_keeps_standard_sort(self):
        from nextneopi.coordinate_order import sort_coordinate_bam

        with TemporaryDirectory() as folder:
            root = Path(folder)
            path = root / "in.bam"
            destination = root / "out.bam"
            with pysam.AlignmentFile(path, "wb", header={"SQ": [{"SN": "a", "LN": 5000}]}) as out:
                for i, pos in enumerate((5, 1, 1)):
                    out.write(pysam.AlignedSegment.fromstring(
                        f"r{i}\t0\ta\t{pos}\t60\t4M\t*\t0\t0\tACGT\tIIII", out.header))
            with patch("nextneopi.packed_spill.codec", return_value=None):
                sort_coordinate_bam((path,), destination, root, 2, compressed_spill=True,
                                    duplicate_mask=bytearray([0, 1, 0]), packed_bytes=64)
            with pysam.AlignmentFile(destination, "rb") as final:
                self.assertEqual([(r.query_name, r.is_duplicate) for r in final],
                                 [("r1", True), ("r2", False), ("r0", False)])


class PackedSortTests(TestCase):
    def test_disk_and_memory_sorted_records(self):
        from nextneopi.packed_spill import codec
        from nextneopi.coordinate_order import sort_coordinate_bam

        if not codec():
            self.skipTest("No libzstd")
        with TemporaryDirectory() as folder:
            root = Path(folder)
            header = {"SQ": [{"SN": "chr1", "LN": 8000}]}
            source = root / "in.bam"
            rng = Random(285)
            with pysam.AlignmentFile(source, "wb", header=header) as out:
                for i in range(2000):
                    flag = rng.choice((0, 16, 1024, 2048, 256, 3072))
                    pos = rng.choice((3, 5, 5, 200, 2000, 2012))
                    out.write(pysam.AlignedSegment.fromstring(
                        f"q{i}\t{flag}\tchr1\t{pos}\t60\t4M\t*\t0\t0\tATGC\tIIII", out.header))
            mask = bytearray(rng.randrange(2) for _ in range(2000))
            expected = None
            for cap in (0, 1, 4096, 4*1024*1024):
                result = root / f"out{cap}.bam"
                with patch("nextneopi.coordinate_order._MAX_PART_BYTES", 30000), patch("nextneopi.packed_spill._CHUNK", 40):
                    sort_coordinate_bam((source,), result, root, 2, compressed_spill=True,
                                        duplicate_mask=mask, packed_bytes=cap)
                with pysam.AlignmentFile(result, "rb") as bam:
                    rows = [r.to_string() for r in bam]
                if expected is None:
                    expected = rows
                else:
                    self.assertEqual(rows, expected)

if __name__ == "__main__":
    main(verbosity=2)
