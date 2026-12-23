from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

from nextneopi.hla_alignment import CoverageReads, _paired_templates
from nextneopi import optitype_coverage as oc


class RetainedCoverageTest(TestCase):
    def test_repeated_name_even_if_unmapped_first_or_collision_requires_full_scan(self):
        a, b = ("n", b"A", b"C"), ("m", b"A", b"C")
        for first, second in ((a, a), (a, b)):
            with patch("nextneopi.hla_alignment.hash", return_value=13, create=True):
                subset = CoverageReads()
                subset.add([first], set())
                subset.add([second], {second[0]})
                self.assertIsNone(subset.finish())

    def test_empty_and_hard_limits(self):
        self.assertEqual(CoverageReads().finish(), [])
        for subset in (CoverageReads(max_pairs=1), CoverageReads(max_bytes=1)):
            subset.add([("x", b"A", b"C"), ("y", b"C", b"A")], {"y"})
            subset.add([("z", b"A", b"A")], {"z"})
            self.assertIsNone(subset.finish())

    def test_mate_rescue_does_not_mutate_cache_and_uses_original_batch(self):
        anchor = SimpleNamespace(start=0, edits=0, contig=0)
        calls = []
        class Panel:
            references = [b"AAAA"]
            def coverage_placements(self, seq, alleles):
                calls.append((seq, alleles))
                return {"a": anchor} if seq == b"AA" else {}

        with TemporaryDirectory() as work:
            reads = [Path(work, str(i)) for i in (1, 2)]
            for path, seq in zip(reads, ("AA", "AC")):
                path.write_text("".join(f"@{name}/{path.name}\n{seq}\n+\nII\n" for name in ("x", "y", "z")))
            block = list(_paired_templates(*reads))
            hits = (dict.fromkeys(("y", "z"), frozenset(["a"])),) * 2
            subset = CoverageReads()
            subset.add(block[:1], set())
            subset.add(block[1:], set(hits[0]))
            records = subset.finish()
            self.assertEqual([r[0] for r in records], [1, 2])
            def run(retained):
                calls.clear()
                with patch.object(oc, "YARA_LIBRARY_BATCH", 1), patch.object(
                    oc, "_coverage_profiles", lambda pairs, *a, **k: list(pairs)
                ), patch.object(oc, "recover_mate", side_effect=[anchor, None]) as recover:
                    result = oc.panel_coverage(Panel(), reads, hits, ["a"], None, None, rna=True,
                                               library_blocks=[1, 2, 3], retained=retained)
                    self.assertEqual([c.args[-1] for c in recover.call_args_list], [2, 3])
                    self.assertEqual(len(calls), 2)
                    return result
            expected = run(None)
            for path in reads:
                path.unlink()
            self.assertEqual(run(records), expected)
