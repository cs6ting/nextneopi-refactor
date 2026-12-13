"""Bound Mutect2 read and pileup memory while traversing long intervals."""

from array import array
from collections import deque
from copy import copy
from itertools import repeat

import numpy as np

from .mutect_activity import _read_evidence, activity_block, sparse_assembly_windows
from .mutect_downsample import _padded_target_groups, sample_target_tiles
from .mutect_orientation_counts import WindowPileup
from .mutect_orientation_traversal import OrientationTraversal


WGS_TILE_SIZE = 65_536
_MAX_ACTIVE_REGION_SIZE = 300


def _tiles(target, block_size):
    _, first, stop = target
    return tuple((left, min(left + block_size, stop)) for left in range(first - 1, stop, block_size))


def _orientation_tile(traversal, counts, tumor, reference, contig, start, stop, length, calls):
    pileup = WindowPileup(start, stop)
    _read_evidence(tumor, contig, start, stop, None, length, reference.fetch, pileup, count_activity=False)
    context = reference.fetch(contig, max(0, start - 1), min(length, stop + 1)).upper()
    context = ("N" if start == 0 else "") + context
    if traversal is None:
        counts.add_window(pileup, context)
    else:
        traversal.count_tile(tumor, reference.fetch, contig, pileup, context, calls)


def scan_wgs_contig(tumor, normal, reference, panel, contig, intervals, length, counts, *,
                    combined_downsampling, random, eligible, screening_length, padding, call_window,
                    block_size=WGS_TILE_SIZE):
    """Find and genotype full, unsplit activity regions with bounded read buffers.

    First traverse the reads to retain active coordinates and callable counts.
    Then replay sampling from the same initial state to assemble and collect
    orientation evidence one tile at a time.
    """
    if block_size < 1:
        raise ValueError("Mutect2 WGS tile size must be positive")
    groups = tuple(_padded_target_groups(intervals, length, padding))
    plans = tuple((first, stop, tuple(tile for target in targets for tile in _tiles(target, block_size)))
                  for first, stop, targets in groups)
    if combined_downsampling:
        def read_tiles(state):
            return sample_target_tiles(tumor, normal, contig, plans, length, _MAX_ACTIVE_REGION_SIZE + padding,
                                       eligible=eligible, random=state, screening_length=screening_length)

        initial, replay = read_tiles(random), read_tiles(copy(random))
    else:
        initial, replay = repeat((tumor, normal)), repeat((tumor, normal))

    for _, _, targets in groups:
        traversal = OrientationTraversal(counts, targets, length, padding) if counts and combined_downsampling else None
        regions_by_target = []
        for target in targets:
            _, first, stop = target
            positive = array("I")
            callable_sites = 0
            for left, right in _tiles(target, block_size):
                current_tumor, current_normal = next(initial)
                active, count, _ = activity_block(current_tumor, current_normal, reference, panel, contig, left, right,
                                                   length, details=False)
                callable_sites += count
                positive.extend((np.flatnonzero(active) + left + 1).tolist())
            windows = tuple(sparse_assembly_windows(positive, first - 1, stop, block_size=block_size))
            if traversal is not None:
                local = tuple((begin - first + 1, end - first + 1) for begin, end in windows)
                traversal.add_active_positions(first, stop, local, positive)
            regions_by_target.append((windows, callable_sites))

        call_times = iter(()) if traversal is None else traversal._call_times()
        next_call = next(call_times, None)
        active_calls = deque()
        for target, (regions, callable_sites) in zip(targets, regions_by_target, strict=True):
            windows = iter(regions)
            window = next(windows, None)
            yield callable_sites, ()
            for left, right in _tiles(target, block_size):
                current_tumor, current_normal = next(replay)
                if counts is not None:
                    if traversal is not None:
                        earliest = current_tumor.reads[0].reference_start if current_tumor.reads else left
                        while next_call is not None and next_call[2] < right:
                            active_calls.append(next_call)
                            next_call = next(call_times, None)
                        while active_calls and active_calls[0][1] <= earliest:
                            active_calls.popleft()
                    _orientation_tile(traversal, counts, current_tumor, reference, contig, left, right, length, active_calls)
                while window is not None and window[0] < right:
                    yield 0, call_window(current_tumor, current_normal, reference, contig, *window, length)
                    window = next(windows, None)
