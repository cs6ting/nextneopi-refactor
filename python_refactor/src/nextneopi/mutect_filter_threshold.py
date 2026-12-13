"""Combine existing Mutect2 filter probabilities and calibrate a cutoff."""

from collections.abc import Iterable, Mapping, Sequence
from math import fsum, isfinite, prod


def combined_errors(probabilities: Mapping[str, Sequence[Sequence[float]]]) -> tuple[float, ...]:
    """Take the largest error per type and combine independent types for each allele."""
    per_type = []
    for rows in probabilities.values():
        if not rows:
            continue
        if any(not 0 <= p <= 1 for row in rows for p in row):
            raise ValueError("Filter probabilities must be between zero and one")
        per_type.append(tuple(max(allele) for allele in zip(*rows, strict=True)))
    return tuple(1 - prod(1 - p for p in allele) for allele in zip(*per_type, strict=True))


def error_threshold(posteriors: Iterable[float], *, strategy: str = "OPTIMAL_F_SCORE",
                    initial: float = 0.1, beta: float = 1, max_fdr: float = 0.05) -> float:
    """Choose the cutoff for the sorted per-allele error posteriors."""
    if strategy == "CONSTANT":
        if not 0 <= initial <= 1:
            raise ValueError("The constant threshold must be between zero and one")
        return initial
    if strategy not in {"FALSE_DISCOVERY_RATE", "OPTIMAL_F_SCORE"}:
        raise ValueError(f"Unknown Mutect2 threshold strategy {strategy!r}")
    if not (0 <= max_fdr <= 1 and isfinite(beta) and beta >= 0):
        raise ValueError("Expected a valid FDR and a nonnegative finite F-score beta")
    probabilities = sorted(posteriors)
    if any(not 0 <= value <= 1 for value in probabilities):
        raise ValueError("Error posteriors must be between zero and one")
    false_positives = 0.0
    if strategy == "FALSE_DISCOVERY_RATE":
        for index, error in enumerate(probabilities):
            false_positives += error
            if false_positives / (index + 1) > max_fdr:
                return probabilities[index - 1] if index else 0.0
        return 1.0

    best_score = 0.0
    threshold = 0.0
    beta_squared = beta ** 2
    true_positives = 0.0
    false_negatives = fsum(1 - error for error in probabilities)
    for index, error in enumerate(probabilities):
        true_positives += 1 - error
        false_positives += error
        false_negatives -= 1 - error
        numerator = (1 + beta_squared) * true_positives
        denominator = numerator + beta_squared * false_negatives + false_positives
        if denominator and (score := numerator / denominator) >= best_score:
            threshold = 1.0 if index == len(probabilities) - 1 else error
            best_score = score
    return threshold
