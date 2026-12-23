from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch
import pysam
from nextneopi import mpileup


class SparseCountsTest(TestCase):
    def test_near_matches_unknowns_overlap_and_masked_intervals(self):
        rng = Random(15023)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            fa = root / "ref.fa"
            seq = "".join(rng.choices("ACGTN", k=1400))
            fa.write_text(">chr1\n" + seq + "\n")
            pysam.faidx(str(fa))
            bams = [root / f"{i}.bam" for i in (1, 2)]
            for path in bams:
                with pysam.AlignmentFile(path, "wb", header={"SQ": [{"SN": "chr1", "LN": len(seq)}]}) as f:
                    for i in range(60):
                        for mate in range(2):
                            start = 20 * i + 7 * mate
                            r = pysam.AlignedSegment(f.header)
                            r.query_name = f"read{i}"
                            r.reference_id, r.reference_start = 0, start
                            r.next_reference_id = 0
                            r.next_reference_start = 20 * i + 7 * (1 - mate)
                            r.flag, r.mapping_quality = (147 if mate else 99), 60
                            r.template_length = -43 if mate else 43
                            s = list(seq[start:start + 36])
                            for _ in range(rng.choice([0, 1, 2, 3, 20])):
                                s[rng.randrange(36)] = rng.choice("ACGTN=")
                            r.query_sequence = "".join(s)
                            r.query_qualities = [rng.choice((0, 19, 20, 21, 35)) for _ in s]
                            r.cigarstring = rng.choice(["36M", "36M", "36=", "36X", "2S34M", "13M1I22M"])
                            r.set_tag("BQ", "@" * 36)
                            f.write(r)
            for path in bams:
                pysam.index(str(path))
            target = root / "mask.bed"
            target.write_text("chr1\t3\t1013\n")
            with patch.object(mpileup, "_substitutions", wraps=mpileup._substitutions) as counter:
                for bed in (None, target):
                    for q in (0, 20, 35):
                        options = dict(bed=bed, min_baseq=q)
                        actual = list(mpileup.mpileup_base_counts(bams, fa, seqz=True, **options))
                        regular = list(mpileup.mpileup_base_counts(bams, fa, **options))
                        self.assertEqual(actual, regular)
                self.assertGreater(counter.call_count, 0)
