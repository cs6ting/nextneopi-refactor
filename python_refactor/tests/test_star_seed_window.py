"""Differential STAR window tests on a tiny synthetic packed index."""
from functools import lru_cache
from random import Random
from unittest import TestCase, skipIf
from unittest.mock import patch

from nextneopi import star_alignment as star

try:
    import numpy as np
    from nextneopi._star_seed_window import restrict_to_windows
except ImportError:
    restrict_to_windows = None


def tiny_index(spec, numeric, bits=5):
    # Two real contigs with padding, then two annotated junctions with 16 nt arms.
    index = object.__new__(star.StarSuffixIndex)
    index.lengths = (3900, 4010)
    index.chromosome_offsets = (0, 4096, 8192)
    index.overhang = 16
    index.junctions = ((512, 2512), (4796, 7110))
    index.genome = bytes(8192 + len(index.junctions) * index.junction_length)
    index.strand_bit = 14
    index.strand_flag = 1 << index.strand_bit
    index.window_bits = bits
    buf = bytearray()
    rank = 0
    word = 0
    filled = 0
    seeds = []
    for start, width, backwards, placements in spec:
        first = rank
        for absolute, reverse in placements:
            packed = (index.strand_flag | (len(index.genome) - absolute - width)) if reverse else absolute
            word |= packed << filled
            filled += index.strand_bit + 1
            while filled >= 8:
                buf.append(word & 255)
                word >>= 8
                filled -= 8
            rank += 1
        seeds.append(star.StarSeed(start, width, first, rank, backwards))
    if filled:
        buf.append(word)
    packed = bytes(buf)
    index.suffixes = star._PackedArray(packed, index.strand_bit + 1)
    index._index_arrays = (None, np.frombuffer(packed, np.uint8)) if numeric else None
    unique = tuple(seeds)
    index.seed_pieces = lambda _: unique
    index.alignment_windows = lru_cache(maxsize=4)(index.alignment_windows)
    return index


def checked(index):
    reads = (b'A' * 150, b'T' * 150)
    windows, pieces = star._build_rescue_seed_windows(index, reads)
    assert windows is index.alignment_windows(reads)
    return (tuple((k, tuple(v.items())) for k, v in windows.items()), windows.overflow_bins,
            None if pieces is None else tuple(pieces.items()))


@skipIf(restrict_to_windows is None, "optional Numba backend unavailable")
class SeedWindowTests(TestCase):
    def same(self, spec, bits=5):
        fast, scalar = tiny_index(spec, True, bits), tiny_index(spec, False, bits)
        a, b = checked(fast), checked(scalar)
        self.assertEqual(a, b)
        self.assertEqual(checked(fast), b)
        return a

    def test_stable_compaction_checks_both_arms_and_strands(self):
        rows = np.array([[0, 10, 16, -1, 16, 0], [0, 10, 16, 64, 70, 0], [0, 64, 80, -1, 80, 0],
                         [0, 10, 16, 64, 70, 0], [0, 64, 80, -1, 80, 1], [1, 64, 80, -1, 80, 0],
                         [0, 96, 112, -1, 112, 0]], dtype=np.int64)
        bounds = np.array([[2, 3], [0, 0], [0, 0], [0, 0]], dtype=np.int64)
        for backwards, selected in ((True, [4]), (False, [1, 2, 3])):
            got = restrict_to_windows(rows.copy(), bounds, backwards, 5)
            self.assertEqual(got.tolist(), rows[selected].tolist())

    def test_second_arm_only_and_mixed_direction(self):
        # Non-anchor suffixes include a hit with an acceptor in the anchor window.
        for reverse in (True, False):
            spec = [(0, 12, False, [(2500, reverse)]),
                    (10, 12, not reverse, [(1000, False)] * 30 + [(8192 + 10, True)] + [(3500, True)] * 20)]
            pieces = self.same(spec)[2]
            self.assertTrue(any(piece[4] == (512, 2512) for _, group in pieces for piece in group))

    def test_limit_50_and_51_hits_and_full_anchor_slot(self):
        self.same([(0, 12, False, [(100, False)] * 50), (6, 12, False, [(200, False)] * 51)])
        spec = [(0, 12, False, [(100 + i, False) for i in range(50)]), (30, 12, False, [(200, False)])]
        self.assertIsNone(self.same(spec)[2])
        self.assertEqual(self.same([(0, 12, False, [(50, False)] * 51)])[2], ())

    @patch.object(star, "_WINDOWS_PER_READ", 2)
    def test_overflow_slot_preserved(self):
        spec = [(0, 12, False, [(100, False)]), (1, 12, False, [(2500, False), (160, False)]),
                (6, 12, False, [(2500, False)] * 51)]
        self.assertTrue(self.same(spec)[1])

    def test_first_event_wins_and_equal_start_longest_first(self):
        idx = tiny_index([], True)
        idx._index_arrays = (None, None, None, None)
        events = [(4, 16, 10, 11, 1), (0, 16, 5, 6, 1), (0, 16, 18, 19, 0), (0, 17, 3, 5, 0)]
        with patch.object(star, '_array_seed_events', return_value=events):
            result = star.StarSuffixIndex.seed_pieces(idx, (b'A' * 20, b'T' * 20))
        self.assertEqual(result, (star.StarSeed(0, 17, 3, 5, False), star.StarSeed(0, 16, 5, 6, True),
                                  star.StarSeed(4, 16, 10, 11, True)))

    def test_empty_and_padding_only(self):
        self.assertEqual(self.same([]), ((), frozenset(), ()))
        self.assertEqual(self.same([(0, 12, False, [(3920, False), (8130, True)])]), ((), frozenset(), ()))

    def test_reissued_equal_seeds_do_not_use_stale_window_cache(self):
        spec = [(0, 12, False, [(160, False)]), (12, 12, False, [(170, False)] * 51)]
        idx = tiny_index(spec, True)
        expected = checked(idx)
        original = idx.seed_pieces(None)
        idx.seed_pieces = lambda _: tuple(list(original))
        self.assertEqual(checked(idx), expected)

    def test_repeated_seed_cap_preserves_exception(self):
        idx = tiny_index([], True)
        idx._index_arrays = (None, None, None, None)
        reads = (b'A' * 20, b'T' * 20)
        duplicate = [(0, 12, 1, 5, 1), (0, 12, 10, 12, 0)]
        with patch.object(star, '_SEEDS_PER_READ', 1):
            with patch.object(star, '_array_seed_events', return_value=duplicate):
                self.assertEqual(star.StarSuffixIndex.seed_pieces(idx, reads), (star.StarSeed(0, 12, 1, 5, True),))
            with patch.object(star, '_array_seed_events', return_value=duplicate + [(1, 12, 2, 4, 0)]):
                with self.assertRaisesRegex(ValueError, 'seedPerReadNmax'):
                    star.StarSuffixIndex.seed_pieces(idx, reads)

    def test_silent_fallback_cannot_hide_a_projection_error(self):
        idx = tiny_index([(0, 12, False, [(160, False)])], True)
        with patch.object(star, '_project_anchors', side_effect=ValueError('invalid projection')):
            with self.assertRaisesRegex(ValueError, 'invalid projection'):
                checked(idx)

    def test_original_scalar_projection_still_used_without_arrays(self):
        spec = [(0, 12, False, [(2520, False)]), (12, 12, False, [(8192 + 10, False)] * 51)]
        target = checked(tiny_index(spec, True))
        with patch.object(star, '_project_anchors', side_effect=AssertionError), \
                patch.object(star, '_restrict_to_windows', side_effect=AssertionError):
            self.assertEqual(checked(tiny_index(spec, False)), target)

    def test_random_packed_intervals(self):
        rng = Random(23062026)
        for _ in range(450):
            spec = []
            for offset in range(rng.randint(1, 16)):
                width = rng.randint(6, 23)
                size = rng.choice((1, 1, 1, 2, 3, 4, 15, 49, 50, 51, 127, 240))
                locations = [(rng.choice((rng.randrange(8192), 8192 + rng.randrange(33) + 33 * rng.randrange(2))),
                              bool(rng.getrandbits(1))) for _ in range(size)]
                locations = [(pos, rev and pos + width <= 8258) for pos, rev in locations]
                spec.append((offset * 12, width, bool(rng.getrandbits(1)), locations))
            self.same(spec, rng.choice((0, 1, 2, 5, 9, 16)))
