"""Project Mutect2 read evidence using the trimmed-haplotype comparison order."""

from collections.abc import Sequence

import numpy as np

from .local_assembly import AssemblyRead, Candidate
from .mutect_genotyping_region import best_haplotype_in_order, realign_assembly_reads


def _trimmed_order(candidates: Sequence[Candidate]) -> list[int]:
    return sorted(range(len(candidates)), key=lambda index: (len(candidates[index].bases), candidates[index].bases))


def realign_mutect_reads(
    reads: Sequence[AssemblyRead], scores, candidates: Sequence[Candidate], reference: bytes, origin: int, *,
    tie_threshold: float = 0.2,
) -> tuple[AssemblyRead, ...]:
    """Realign reads using single-precision log10 likelihoods from the Mutect2 scorer."""
    if not reads:
        return ()
    order = _trimmed_order(candidates)
    ordered = [candidates[index] for index in order]
    return realign_assembly_reads(
        reads, np.asarray(scores)[:, order], ordered, reference, origin, tie_threshold=tie_threshold,
        preserve_deletion_offsets=True, keep_insertion_only=True, select_haplotype=best_haplotype_in_order,
    )


def mutect_haplotype_support(
    scores, candidates: Sequence[Candidate], *, tie_threshold: float = 0.2,
) -> tuple[np.ndarray, np.ndarray]:
    """Return read support counts and tie-break ranks in original candidate order."""
    order = np.asarray(_trimmed_order(candidates))
    ranks = np.empty_like(order)
    ranks[order] = np.arange(len(order))
    matrix = np.asarray(scores)[:, order]
    best = matrix.argmax(axis=1)
    reference = next(rank for rank, index in enumerate(order) if candidates[index].reference)
    rows = np.arange(len(matrix))
    highest = matrix[rows, best]
    reference_gap = highest - matrix[:, reference]
    choose_reference = reference_gap < tie_threshold
    # At the boundary, the ordered priority scan runs only if another candidate is closer.
    boundary = reference_gap == tie_threshold
    if boundary.any():
        close = highest[boundary, None] - matrix[boundary] < tie_threshold
        choose_reference[boundary] = np.count_nonzero(close, axis=1) > 1
    best[choose_reference] = reference
    return np.bincount(order[best], minlength=len(candidates)), ranks
