"""MixMHC2pred 2.0.2 readers and the published NN2 feature/forward pass.

Binding rank and core offset are caller-supplied. The percentile calibration
and PWM length-dependent fields are preserved for subsequent verification.
"""

from collections.abc import Iterator
from dataclasses import dataclass
from math import isfinite
from typing import TextIO

import numpy as np
from scipy.special import expit

from .mixmhc_native import AMINO_ACIDS, ContextEncoding, _array, presentation_features


_LENGTHS = range(12, 22)
_OFFSETS = range(-6, 7)
_CONTEXT_POSITIONS = range(1, 13)
_GAP_POSITIONS = {1, 2, 3, 10, 11, 12}
_NORMALIZED_FEATURE_NAMES = (
    "PWM_log",
    *(f"P1_{offset}" for offset in _OFFSETS),
    *(f"pepL_{length}" for length in _LENGTHS),
    *(f"AA_{aa}_{pos}" for pos in _CONTEXT_POSITIONS for aa in AMINO_ACIDS + "-"),
)
_RELEASE_FEATURE_NAMES = set(_NORMALIZED_FEATURE_NAMES) - {
    f"AA_-_{pos}" for pos in _CONTEXT_POSITIONS if pos not in _GAP_POSITIONS
}


@dataclass(frozen=True)
class ReleaseLayer:
    weights: tuple[tuple[float, ...], ...]
    biases: tuple[float, ...]


@dataclass(frozen=True)
class ReleaseScoreThresholds:
    thresholds: tuple[float, ...]
    auxiliary: tuple[float, ...]


@dataclass(frozen=True)
class ReleaseNetwork:
    pwm_range: tuple[float, ...]
    peptide_length_range: tuple[float, ...]
    p1_range: tuple[float, ...]
    log_min: float
    features: tuple[str, ...]
    layers: tuple[ReleaseLayer, ...]
    rank_thresholds: tuple[float, ...]
    score_thresholds_by_length: dict[int, ReleaseScoreThresholds]
    rank_t: float
    length_factors: tuple[float, ...]


@dataclass(frozen=True)
class ReleasePWMBlock:
    specificity_id: int
    positions: tuple[str, ...]
    coefficients: dict[str, tuple[float, ...]]


@dataclass(frozen=True)
class ReleasePWMLengthRow:
    alpha: float
    values: tuple[float, ...]


@dataclass(frozen=True)
class ReleasePWM:
    header: dict[str, tuple[str, ...]]
    blocks: tuple[ReleasePWMBlock, ...]
    length_rows: dict[int, ReleasePWMLengthRow]


class _Rows:
    def __init__(self, stream: TextIO):
        self._rows: Iterator[tuple[int, list[str]]] = (
            (line_number, line.split())
            for line_number, line in enumerate(stream, 1)
            if line.strip()
        )
        self.line = 0

    def take(self, label: str | None = None) -> tuple[str, ...]:
        try:
            self.line, values = next(self._rows)
        except StopIteration:
            raise ValueError(f"Expected {label or 'a data row'} after line {self.line}") from None
        if label is not None and values.pop(0) != label:
            raise ValueError(f"Expected {label} at line {self.line}")
        return tuple(values)

    def integers(self, values: tuple[str, ...], count: int) -> tuple[int, ...]:
        try:
            result = tuple(map(int, values))
        except ValueError:
            raise ValueError(f"Expected integers at line {self.line}") from None
        if len(result) != count:
            raise ValueError(f"Expected {count} integers at line {self.line}")
        return result

    def numbers(self, values: tuple[str, ...], count: int) -> tuple[float, ...]:
        try:
            result = tuple(map(float, values))
        except ValueError:
            raise ValueError(f"Expected numeric values at line {self.line}") from None
        if len(result) != count or not all(map(isfinite, result)):
            raise ValueError(f"Expected {count} finite numbers at line {self.line}")
        return result

    def finish(self) -> None:
        extra = next(self._rows, None)
        if extra is not None:
            raise ValueError(f"Unexpected data at line {extra[0]}")


def read_release_network(stream: TextIO) -> ReleaseNetwork:
    """Read the network and calibration rows in their serialized order."""
    rows = _Rows(stream)
    pwm_range = rows.numbers(rows.take("PWM_range"), 2)
    peptide_length_range = rows.numbers(rows.take("pepL_range"), 2)
    p1_range = rows.numbers(rows.take("P1_range"), 2)
    log_min, = rows.numbers(rows.take("log_min"), 1)

    declaration = rows.take("nn_in_var")
    feature_count, = rows.integers(declaration[:1], 1)
    feature_names = declaration[1:]
    if feature_count <= 0 or len(feature_names) != feature_count or len(set(feature_names)) != feature_count:
        raise ValueError(f"Invalid input feature declaration at line {rows.line}")

    layer_count, = rows.integers(rows.take("N_layers"), 1)
    if layer_count != 2:
        raise ValueError(f"Expected two release layers at line {rows.line}")
    previous_width = feature_count
    layers = []
    for _ in range(layer_count):
        n_input, n_output = rows.integers(rows.take("nnetsWeights"), 2)
        if n_input != previous_width or n_output <= 0:
            raise ValueError(f"Invalid layer dimensions at line {rows.line}")
        weights = tuple(rows.numbers(rows.take(), n_output) for _ in range(n_input))
        biases = rows.numbers(rows.take("nnetsBiases"), n_output)
        layers.append(ReleaseLayer(weights, biases))
        previous_width = n_output
    if previous_width != 1:
        raise ValueError(f"Expected a scalar output at line {rows.line}")

    values = rows.take("rank_thr")
    rank_count, = rows.integers(values[:1], 1)
    if rank_count < 2:
        raise ValueError(f"Invalid rank threshold count at line {rows.line}")
    rank_thresholds = rows.numbers(values[1:], rank_count)
    if rows.take("sc_thr"):
        raise ValueError(f"Unexpected values beside sc_thr at line {rows.line}")
    score_thresholds_by_length = {}
    for expected_length in _LENGTHS:
        primary = rows.take()
        length, = rows.integers(primary[:1], 1)
        if length != expected_length:
            raise ValueError(f"Unexpected score threshold length at line {rows.line}")
        thresholds = rows.numbers(primary[1:], rank_count)
        auxiliary = rows.numbers(rows.take(), rank_count)
        score_thresholds_by_length[length] = ReleaseScoreThresholds(thresholds, auxiliary)
    rank_t, = rows.numbers(rows.take("rank_T"), 1)
    length_factors = rows.numbers(rows.take("f_L"), 10)
    rows.finish()
    return ReleaseNetwork(
        pwm_range, peptide_length_range, p1_range, log_min, feature_names,
        tuple(layers), rank_thresholds, score_thresholds_by_length, rank_t, length_factors,
    )


def read_release_pwm(stream: TextIO) -> ReleasePWM:
    """Read PWM blocks by amino-acid label and preserve each block's position order."""
    rows = _Rows(stream)
    header = {
        label: rows.take(label)
        for label in (
            "Allele", "Version", "Type", "n_specificities", "npep_u", "npep_t",
            "spec_ids", "L_core", "L_N", "L_C", "CS_perL", "pepL_lower", "pepL_upper",
            "n_diff_aa",
        )
    }
    count, = rows.integers(header["n_specificities"], 1)
    specificity_ids = rows.integers(header["spec_ids"], count)
    core_length, = rows.integers(header["L_core"], 1)
    amino_acid_count, = rows.integers(header["n_diff_aa"], 1)
    if count <= 0 or len(set(specificity_ids)) != count or core_length != 9 or amino_acid_count != 20:
        raise ValueError(f"Invalid PWM dimensions or specificity IDs at line {rows.line}")

    blocks = []
    expected_positions = {f"P{index}" for index in range(1, core_length + 1)}
    amino_acids = set(AMINO_ACIDS)
    for index, specificity_id in enumerate(specificity_ids, 1):
        positions = rows.take(f"PWM_norm.{index}")
        if len(positions) != core_length or set(positions) != expected_positions:
            raise ValueError(f"Invalid PWM positions at line {rows.line}")
        coefficients = {}
        for _ in range(amino_acid_count):
            row = rows.take()
            amino_acid = row[0]
            if amino_acid not in amino_acids or amino_acid in coefficients:
                raise ValueError(f"Invalid or duplicate amino-acid label at line {rows.line}")
            coefficients[amino_acid] = rows.numbers(row[1:], core_length)
        blocks.append(ReleasePWMBlock(specificity_id, positions, coefficients))

    shortest, = rows.integers(header["pepL_lower"], 1)
    longest, = rows.integers(header["pepL_upper"], 1)
    if shortest < core_length or shortest > longest or rows.take("pepL") != ("alpha", "w_s"):
        raise ValueError(f"Invalid PWM peptide-length table at line {rows.line}")
    lengths = {}
    for expected_length in range(shortest, longest + 1):
        row = rows.take()
        length, = rows.integers(row[:1], 1)
        if length != expected_length or len(row) < 3:
            raise ValueError(f"Invalid PWM peptide-length row at line {rows.line}")
        alpha, *values = rows.numbers(row[1:], len(row) - 1)
        lengths[length] = ReleasePWMLengthRow(alpha, tuple(values))
    rows.finish()
    return ReleasePWM(header, tuple(blocks), lengths)


class ReleasePresentation:
    """Apply published feature encoding and NN2 to one serialized replicate."""

    def __init__(self, network: ReleaseNetwork, encoding: ContextEncoding):
        if (network.pwm_range, network.peptide_length_range, network.p1_range, network.log_min) != (
            (0, 100), (12, 21), (-6, 6), 1e-4,
        ):
            raise ValueError("Unexpected release NN2 feature ranges or log constant")
        if len(network.features) != len(_RELEASE_FEATURE_NAMES) or set(network.features) != _RELEASE_FEATURE_NAMES:
            raise ValueError("Unexpected release NN2 feature names")

        normalized_index = {name: index for index, name in enumerate(_NORMALIZED_FEATURE_NAMES)}
        self._feature_indices = np.array([normalized_index[name] for name in network.features])
        self._encoding = encoding

        hidden, output = network.layers
        self._hidden_weights = _array(hidden.weights, (len(network.features), 200))
        self._hidden_biases = _array(hidden.biases, (200,))
        self._output_weights = _array(output.weights, (200, 1))[:, 0]
        self._output_bias, = _array(output.biases, (1,))

    def features(self, pwm_rank: float, offset: int, length: int, context: str) -> np.ndarray:
        features = presentation_features(pwm_rank, offset, length, self._encoding.encode(context))
        return features[self._feature_indices]

    def score(self, pwm_rank: float, offset: int, length: int, context: str) -> float:
        features = self.features(pwm_rank, offset, length, context)
        hidden = np.maximum(features @ self._hidden_weights + self._hidden_biases, 0)
        return float(expit(hidden @ self._output_weights + self._output_bias))
