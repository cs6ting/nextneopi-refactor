from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
import pysam
from nextneopi.mpileup import mpileup_base_counts


class TwoStreamTest(TestCase):
    def test_single_and_mixed_segments_unequal_streams_and_empty(self):
        with TemporaryDirectory() as work:
            root = Path(work)
            fa = root / "ref.fa"
            fa.write_text(">ref\n" + "ACGT" * 64 + "\n")
            pysam.faidx(str(fa))
            paths = [root / f"{i}.bam" for i in range(3)]
            rows = [[(0, "20M"), (56, "20="), (60, "20X"), (120, "4M1I15M"), (236, "20M")],
                    [(12, "20M"), (52, "20M"), (120, "2S18M"), (148, "13M1D7M")], []]
            for path, records in zip(paths, rows):
                with pysam.AlignmentFile(path, "wb", header={"SQ": [{"SN": "ref", "LN": 256}]}) as f:
                    for i, (start, cigar) in enumerate(records):
                        r = pysam.AlignedSegment(f.header)
                        r.query_name, r.query_sequence = str(i), "ACGT" * 5
                        r.reference_id, r.reference_start = 0, start
                        r.flag, r.mapping_quality = 0, 60
                        r.cigarstring = cigar
                        r.query_qualities = [32] * 20
                        if i == 1:
                            r.set_tag("BQ", "@" * 20)
                        elif i == 2:
                            r.set_tag("ZQ", "@" * 20)
                        f.write(r)
                pysam.index(str(path))
            for i, j in ((0, 1), (1, 0), (2, 0), (1, 2), (2, 2)):
                args = (paths[i], paths[j]), fa
                expected = list(mpileup_base_counts(*args))
                if (i, j) != (2, 2):
                    self.assertTrue(expected)
                self.assertEqual(list(mpileup_base_counts(*args, seqz=True)), expected)
