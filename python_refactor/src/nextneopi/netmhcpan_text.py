"""Independent numeric primitives for auditing NetMHCpan 4.1 text models.

The reader validates the observed text envelope. Forward inference requires an
explicit coefficient decoder and head order. The bundled decoder defines a
destination-major, bias-last sigmoid network tested with synthetic weights.
The release's coefficient ordering, input encoding, core/register selection,
and ensemble behavior still require independent evidence. The rank functions
implement the IEDB class I adapter's threshold lookup, distinct from DTU ranks.

Formal BC009 reruns require authorization covering the installed same-version
weights and calibration assets, followed by a licensed reference comparison.
This module contains no release weights, sequences, or calibration thresholds.
"""

from __future__ import annotations

import hashlib
import re
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

FloatArray = NDArray[np.float64]
Head = Literal["BA", "EL"]
ResidueOrder = Literal["core_first", "pseudosequence_first"]


def extract_aligned_hla_pseudosequence(
    mature_hla: str, contact_positions: Sequence[int],
) -> str:
    """Extract 34 one-based contacts from a mature, position-aligned HLA chain."""
    if len(contact_positions) != 34:
        raise ValueError("expected 34 HLA contact positions")
    if min(contact_positions) < 1 or max(contact_positions) > len(mature_hla):
        raise ValueError("HLA contact positions are outside the aligned sequence")
    if len(set(contact_positions)) != 34:
        raise ValueError("expected unique HLA contact positions")
    return "".join(mature_hla[position - 1] for position in contact_positions)


@dataclass(frozen=True)
class CandidateAuxiliary:
    peptide_length: int
    deletion_length: int
    insertion_length: int
    n_flank_length: int
    c_flank_length: int
    unresolved: ArrayLike


def encode_candidate_features(
    core: str,
    pseudosequence: str,
    *,
    residue_vectors: Mapping[str, ArrayLike],
    residue_order: ResidueOrder,
    auxiliary: CandidateAuxiliary,
) -> FloatArray:
    """Build an explicit 875-coordinate fixture for a caller-selected register.

    The published 20-coordinate residue vectors and four peptide-length
    groups account for 864 coordinates. Four raw geometry values and seven
    required opaque coordinates complete this candidate. Their exact placement,
    scale and even the four-scalar split are fixture choices.
    """
    if len(core) != 9 or len(pseudosequence) != 34:
        raise ValueError("expected a 9-character core and a 34-character pseudosequence")
    if residue_order == "core_first":
        residues = core + pseudosequence
    elif residue_order == "pseudosequence_first":
        residues = pseudosequence + core
    else:
        raise ValueError("unknown candidate residue order")
    rows = np.asarray([residue_vectors[symbol] for symbol in residues], dtype=np.float64)
    if rows.shape != (43, 20) or not np.isfinite(rows).all():
        raise ValueError("expected a finite 20-coordinate vector for each residue")
    length = auxiliary.peptide_length
    if length < 1:
        raise ValueError("peptide length must be positive")
    geometry = np.array([
        auxiliary.deletion_length,
        auxiliary.insertion_length,
        auxiliary.n_flank_length,
        auxiliary.c_flank_length,
    ], dtype=np.float64)
    if not np.isfinite(geometry).all() or np.any(geometry < 0):
        raise ValueError("geometry values must be finite and nonnegative")
    length_group = np.zeros(4)
    length_group[min(max(length - 8, 0), 3)] = 1
    unresolved = np.asarray(auxiliary.unresolved, dtype=np.float64)
    if unresolved.shape != (7,) or not np.isfinite(unresolved).all():
        raise ValueError("expected seven finite unresolved candidate coordinates")
    return np.concatenate((rows.ravel(), geometry, length_group, unresolved))


@dataclass(frozen=True)
class TextNetwork:
    dimensions: tuple[int, int, int]
    ilearn: int
    sha256: str
    coefficients: FloatArray


def read_text_network(path: str | Path) -> TextNetwork:
    """Read a three-layer text file without assigning meaning to its coefficients."""
    raw = Path(path).read_bytes()
    lines = iter(line.strip() for line in raw.decode("ascii").splitlines() if line.strip())
    metadata = next(lines, "").lstrip("#").split(maxsplit=1)
    if len(metadata) != 2 or metadata[0] != "TESTRUNID":
        raise ValueError("expected TESTRUNID metadata")
    dimensions = []
    for layer in (1, 2, 3):
        match = re.fullmatch(r"([1-9][0-9]*)\s+LAYER:\s*" + str(layer), next(lines, ""))
        if match is None:
            raise ValueError(f"invalid dimension header for layer {layer}")
        dimensions.append(int(match[1]))
    input_width, hidden_width, output_width = dimensions
    if output_width != 2:
        raise ValueError("expected two output heads")
    learn = re.fullmatch(r"([+-]?[0-9]+)\s+:ILEARN", next(lines, ""))
    if learn is None:
        raise ValueError("invalid ILEARN header")
    coefficients = np.array([float(token) for line in lines for token in line.split()])
    expected = (input_width + 1) * hidden_width + (hidden_width + 1) * output_width
    if coefficients.size != expected:
        raise ValueError(f"expected {expected} coefficients, found {coefficients.size}")
    if not np.isfinite(coefficients).all():
        raise ValueError("coefficients must be finite")
    coefficients.setflags(write=False)
    return TextNetwork((input_width, hidden_width, output_width), int(learn[1]),
                       hashlib.sha256(raw).hexdigest(), coefficients)


def _sigmoid(values: FloatArray) -> FloatArray:
    return np.exp(-np.logaddexp(0, -values))


@dataclass(frozen=True)
class DenseParameters:
    hidden_weights: FloatArray
    hidden_bias: FloatArray
    head_weights: FloatArray
    head_bias: FloatArray


def decode_destination_major_bias_last(network: TextNetwork) -> DenseParameters:
    """Group incoming coefficients by destination neuron with its bias last."""
    input_width, hidden_width, output_width = network.dimensions
    split = (input_width + 1) * hidden_width
    hidden = network.coefficients[:split].reshape(hidden_width, input_width + 1)
    output = network.coefficients[split:].reshape(output_width, hidden_width + 1)
    return DenseParameters(hidden[:, :-1], hidden[:, -1], output[:, :-1], output[:, -1])


def forward(
    network: TextNetwork,
    features: ArrayLike,
    *,
    decode: Callable[[TextNetwork], DenseParameters],
    head_order: tuple[Head, Head],
) -> dict[Head, FloatArray]:
    """Compute two named sigmoid outputs for each row of numeric features."""
    if len(head_order) != 2 or set(head_order) != {"BA", "EL"}:
        raise ValueError("head_order must specify BA and EL once each")
    matrix = np.asarray(features, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[1] != network.dimensions[0]:
        raise ValueError(f"expected a feature matrix with {network.dimensions[0]} columns")
    if not np.isfinite(matrix).all():
        raise ValueError("features must be finite")
    layers = decode(network)
    hidden = _sigmoid(matrix @ layers.hidden_weights.T + layers.hidden_bias)
    outputs = _sigmoid(hidden @ layers.head_weights.T + layers.head_bias)
    return {head: outputs[:, index] for index, head in enumerate(head_order)}


def ic50_from_ba(scores: ArrayLike) -> FloatArray:
    """Invert the published BA transform in nM for caller-identified BA scores."""
    scores = np.asarray(scores, dtype=np.float64)
    if not np.isfinite(scores).all() or np.any((scores < 0) | (scores > 1)):
        raise ValueError("expected normalized BA scores in [0, 1]")
    return np.power(50_000.0, 1.0 - scores)


def _iedb_grid(size: int) -> FloatArray:
    if size == 190:
        return np.concatenate((np.arange(1, 101) / 10, np.arange(11, 101)))
    if size == 280:
        return np.concatenate((np.arange(1, 101) / 100, np.arange(11, 101) / 10,
                               np.arange(11, 101)))
    raise ValueError("IEDB threshold table must have 190 or 280 values")


def lookup_iedb_rank(
    scores: Sequence[float],
    *,
    head: Head,
    allele: str,
    peptide_length: int,
    tables: Mapping[tuple[Head, str, int], ArrayLike],
) -> list[float | None]:
    """Find IEDB ranks for human HLA using caller-supplied threshold tables.

    Keys are (head, human HLA allele without '*', length). BA inputs are IC50
    in nM, and EL inputs are probabilities. Missing keys return missing ranks.
    """
    if head not in ("BA", "EL"):
        raise ValueError("expected BA or EL")
    values = np.asarray(scores, dtype=np.float64)
    if values.ndim != 1 or not np.isfinite(values).all():
        raise ValueError("scores must be a finite one-dimensional array")
    table = tables.get((head, allele.replace("*", ""), peptide_length))
    if table is None:
        return [None] * len(values)
    thresholds = np.asarray(table, dtype=np.float64)
    if thresholds.ndim != 1 or not np.isfinite(thresholds).all():
        raise ValueError("thresholds must be a finite one-dimensional array")
    ranks = _iedb_grid(thresholds.size)
    if head == "BA":
        if np.any(thresholds[1:] < thresholds[:-1]):
            raise ValueError("BA thresholds must be sorted in ascending order")
        selected = np.minimum(np.searchsorted(thresholds, values), thresholds.size - 1)
        indices = np.searchsorted(thresholds, thresholds[selected])
    else:
        descending = np.sort(thresholds)[::-1]
        indices = np.maximum(np.searchsorted(-descending, -values, side="right") - 1, 0)
    return ranks[indices].tolist()
