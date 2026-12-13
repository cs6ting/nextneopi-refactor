"""Exact minimum-error correction for one diploid sample without a pedigree."""

from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from .whatshap_evidence import Fragment
from .whatshap_selection import _Components


@dataclass(frozen=True, slots=True)
class PhasedAllele:
    block: int
    haplotype_zero: int
    quality: int


@lru_cache(maxsize=24)
def _states(width: int) -> tuple[np.ndarray, np.ndarray]:
    numbers = np.arange(1 << width, dtype=np.int64)
    gray = numbers ^ (numbers >> 1)
    ranks = np.empty_like(numbers)
    ranks[gray] = numbers
    return numbers, ranks


def _local_costs(weights: Sequence[int]) -> np.ndarray:
    """Score both orientations of a hard heterozygous genotype in every read partition."""
    errors = np.empty(1 << len(weights), dtype=np.int64)
    errors[0] = sum(-weight for weight in weights if weight < 0)
    for index, weight in enumerate(weights):
        half = 1 << index
        errors[half:half * 2] = errors[:half] + weight
    return np.minimum(errors, sum(map(abs, weights)) - errors)


def _expand_bits(positions: Sequence[int]) -> np.ndarray:
    masks = np.zeros(1 << len(positions), dtype=np.int64)
    for index, bit in enumerate(positions):
        half = 1 << index
        masks[half:half * 2] = masks[:half] | (1 << bit)
    return masks


@lru_cache(maxsize=24)
def _projection(width: int, retained: tuple[int, ...]) -> np.ndarray:
    carried = _expand_bits(retained)
    released = _expand_bits(tuple(i for i in range(width) if i not in retained))
    return carried[:, None] | released


def _column(weights: Sequence[int], prior: np.ndarray, retained: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray | None]:
    width = len(weights)
    masks, gray_rank = _states(width)
    sums = _local_costs(weights) + prior[masks & (len(prior) - 1)]
    if len(retained) == width:
        return sums, None

    # The rank is the binary-reflected Gray-code visit order of a full read partition.
    # Encode it below the score so taking a minimum preserves the first optimum on ties.
    packed = (sums << width) | gray_rank
    if not retained:
        best = np.array([packed.min()], dtype=np.int64)
    else:
        best = packed[_projection(width, retained)].min(axis=1)
    first_rank = best & ((1 << width) - 1)
    partition = first_rank ^ (first_rank >> 1)
    return best >> width, partition.astype(np.uint16 if width <= 16 else np.uint32)


def solve_mec(reads: Sequence[Fragment]) -> tuple[int, dict[int, PhasedAllele]]:
    """Return weighted MEC score and unambiguous alleles keyed by zero-based position.

    Input fragments use the same first-position and name tie order as read selection.
    The block coordinate is the first position connected by a selected fragment, including
    positions whose partition supports both haplotype orientations equally.
    """
    if not reads:
        return 0, {}
    by_position = defaultdict(dict)
    first_reads = defaultdict(list)
    last_positions = []
    for index, read in enumerate(reads):
        if len(read.alleles) < 2:
            raise ValueError("MEC input must contain multi-locus fragments")
        first_reads[read.alleles[0][0]].append(index)
        last_positions.append(read.alleles[-1][0])
        for position, allele, quality in read.alleles:
            by_position[position][index] = quality if allele == 0 else -quality

    positions = sorted(by_position)
    site_index = {pos: i for i, pos in enumerate(positions)}
    components = _Components(len(positions))
    for read in reads:
        components.connect(tuple(site_index[call[0]] for call in read.alleles))

    active = []
    prior = np.zeros(1, dtype=np.int64)
    history = []
    for position in positions:
        prior_width = len(active)
        active.extend(first_reads[position])
        if len(active) > 23:
            raise ValueError("MEC partition width exceeds 23 active fragments")
        weights = tuple(by_position[position].get(read, 0) for read in active)
        retained = tuple(i for i, read in enumerate(active) if last_positions[read] > position)
        prior, best_masks = _column(weights, prior, retained)
        active = [active[i] for i in retained]
        history.append((prior_width, weights, best_masks))

    state = 0
    phases = {}
    for position, (prior_width, weights, choices) in reversed(list(zip(positions, history, strict=True))):
        mask = state if choices is None else int(choices[state])
        state = mask & ((1 << prior_width) - 1)
        balance = sum(-weight if mask & (1 << bit) else weight for bit, weight in enumerate(weights))
        if balance:
            block = positions[components.root(site_index[position])]
            phases[position] = PhasedAllele(block, int(balance < 0), abs(balance))
    return int(prior[0]), phases
