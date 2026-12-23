from random import Random
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import Mock

from nextneopi.immune_clonotypes import Read, _read_evidence
from nextneopi.immune_reference import Segment
from nextneopi.immune_seeded_alignment import SeededDnaJunctionValidator
from nextneopi.coding_sequence import COMPLEMENT


class DisjointDnaTest(TestCase):
    def test_missing_variable_partial_and_support_on_other_mate(self):
        rng = Random(103)
        v = "".join(rng.choices("ACGT", k=135))
        j = "".join(rng.choices("ACGT", k=81))
        validator = SeededDnaJunctionValidator((
            Segment("IGHV1*00", "IGH", "V", v, 124),
            Segment("IGHJ1*00", "IGH", "J", j, 10),
        ))
        self.assertTrue(validator.supports_variable(v, "IGH"))
        self.assertTrue(validator.supports_variable(v.translate(COMPLEMENT)[::-1], "IGH"))
        self.assertFalse(validator.supports_variable(v, "TRA"))
        self.assertFalse(validator.supports_variable(j, "IGH"))

        def read(seq):
            return Read(seq, (35,) * len(seq))
        target = read(j)
        junction = SimpleNamespace(chain="IGH", rank=(1, 1), key=("IGH", j), read=target)
        panel = SimpleNamespace(preset=SimpleNamespace(align_constant=False, overlap_paired_reads=False),
                                seeded_validator=validator, junction=Mock(return_value=junction))
        self.assertIsNone(_read_evidence(panel, (target, read(j[1:]))))
        self.assertIs(_read_evidence(panel, (target, read(v))), junction)
