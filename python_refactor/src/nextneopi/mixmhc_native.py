"""Paper-derived MHC-II scoring with explicitly supplied numeric parameters.

The parameter objects use the amino-acid order below. They are independent of
the release's on-disk weight formats and can be instantiated with test data.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from math import log
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import TextIO
import argparse
import csv
import json

import numpy as np
from scipy.special import expit


AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
MANIFEST_SCHEMA = "nextneopi.mixmhc.native.v1"
_INDEX = {residue: i for i, residue in enumerate(AMINO_ACIDS)}
_LENGTHS = range(12, 22)
_OFFSETS = range(-6, 7)
_CORE_LENGTH = 9
_CONTEXT_LENGTH = 12
PRESENTATION_FEATURES = 1 + len(_OFFSETS) + len(_LENGTHS) + _CONTEXT_LENGTH * 21


def _array(values, shape, *, nonnegative=False) -> np.ndarray:
    result = np.array(values, dtype=float, copy=True)
    if result.shape != shape or not np.isfinite(result).all() or (nonnegative and np.any(result < 0)):
        raise ValueError(f"Expected a finite {'nonnegative ' if nonnegative else ''}array of shape {shape}")
    result.setflags(write=False)
    return result


class EmpiricalTail:
    """Percent of reference scores strictly above the query score."""

    def __init__(self, scores: Sequence[float], weights: Sequence[float] | None = None):
        values = _array(scores, (len(scores),))
        if not values.size:
            raise ValueError("Calibration requires reference scores")
        mass = np.ones(values.size) if weights is None else _array(weights, values.shape, nonnegative=True)
        total = mass.sum()
        if not np.isfinite(total) or total <= 0:
            raise ValueError("Calibration requires finite positive total weight")
        order = np.argsort(values, kind="stable")
        self._scores = values[order]
        self._tails = np.r_[np.cumsum((mass[order] / total)[::-1])[::-1], 0.]

    @classmethod
    def from_length_groups(cls, scores: Mapping[int, Sequence[float]],
                           fractions: Mapping[int, float]) -> "EmpiricalTail":
        """Give each reference length group its requested total population mass."""
        if scores.keys() != fractions.keys() or any(not len(group) for group in scores.values()):
            raise ValueError("Provide reference scores for every requested length")
        values, weights = [], []
        for length, group in scores.items():
            values.extend(group)
            weights.extend([fractions[length] / len(group)] * len(group))
        return cls(values, weights)

    def rank(self, score: float) -> float:
        if not np.isfinite(score):
            raise ValueError("Cannot rank a nonfinite score")
        index = self._scores.searchsorted(score, side="right")
        return min(100., float(self._tails[index] * 100))


@dataclass(frozen=True)
class Specificity:
    identifier: int
    probabilities: Sequence[Sequence[float]]
    fraction: float = 1.

    def __post_init__(self):
        ppm = _array(self.probabilities, (_CORE_LENGTH, len(AMINO_ACIDS)), nonnegative=True)
        if not np.allclose(ppm.sum(axis=1), 1):
            raise ValueError("Each core position must be a probability distribution")
        if self.identifier not in (-1, 1, 2) or not 0 < self.fraction <= 1:
            raise ValueError("Invalid binding specificity identifier or fraction")
        object.__setattr__(self, "probabilities", ppm)


@dataclass(frozen=True)
class BindingScore:
    score: float
    core_start: int
    core_offset: int
    specificity: int


class BindingModel:
    """Score core windows with the specificity-weighted maximum in Equation 2.

    Each length supplies a signed offset and a prior for every input-oriented
    core start, in ascending start order.
    """

    def __init__(self, specificities: Sequence[Specificity], background: Sequence[float],
                 placements: Mapping[int, Sequence[tuple[int, float]]]):
        self._specificities = tuple(specificities)
        if (len({item.identifier for item in self._specificities}) != len(self._specificities)
                or not np.isclose(sum(item.fraction for item in self._specificities), 1)):
            raise ValueError("Specificities must be unique and their fractions must sum to one")
        frequencies = _array(background, (len(AMINO_ACIDS),))
        if (frequencies <= 0).any() or not np.isclose(frequencies.sum(), 1):
            raise ValueError("Background amino-acid frequencies must be positive and sum to one")
        if not placements:
            raise ValueError("At least one peptide length needs core placements")
        self._odds = tuple(item.probabilities / frequencies for item in self._specificities)
        self._placements = {}
        for length, starts in placements.items():
            if length not in _LENGTHS or len(starts) != length - _CORE_LENGTH + 1:
                raise ValueError("Supply one offset and weight per possible core start")
            offsets, weights = zip(*starts, strict=True)
            if len(set(offsets)) != len(offsets) or any(offset not in _OFFSETS for offset in offsets):
                raise ValueError("Core offsets must be distinct and within -6 to 6")
            mass = _array(weights, (len(starts),), nonnegative=True)
            if not np.isclose(mass.sum(), 1):
                raise ValueError("Core placement weights must sum to one")
            self._placements[length] = offsets, mass

    def score(self, peptide: str) -> BindingScore:
        if not is_scorable(peptide):
            raise ValueError("Expected a 12–21 residue peptide with standard amino acids")
        if len(peptide) not in self._placements:
            raise ValueError(f"No binding core placements for peptide length {len(peptide)}")
        offsets, weights = self._placements[len(peptide)]
        residues = np.fromiter((_INDEX[symbol] for symbol in peptide), dtype=np.intp)
        windows = np.lib.stride_tricks.sliding_window_view(residues, _CORE_LENGTH)
        positions = np.arange(_CORE_LENGTH)
        contributions = []
        for spec, odds in zip(self._specificities, self._odds, strict=True):
            oriented = windows[:, ::-1] if spec.identifier == -1 else windows
            scores = np.prod(odds[positions, oriented], axis=1) * weights
            start = int(np.argmax(scores))
            contributions.append((float(spec.fraction * scores[start]), start, spec.identifier))
        # The largest weighted contribution provides representative metadata.
        _, start, identifier = max(contributions, key=lambda item: item[0])
        return BindingScore(sum(item[0] for item in contributions), start, offsets[start], identifier)


def is_scorable(peptide: str) -> bool:
    return len(peptide) in _LENGTHS and all(residue in _INDEX for residue in peptide)


class ContextEncoding:
    """Encode a 12-residue full context with supplied substitution probabilities."""

    def __init__(self, substitution_probabilities: Sequence[Sequence[float]]):
        probabilities = _array(substitution_probabilities, (20, 20), nonnegative=True)
        if not np.allclose(probabilities.sum(axis=1), 1):
            raise ValueError("Substitution probability rows must sum to one")
        standard = np.c_[np.eye(20) + probabilities, np.zeros(20)]
        unknown = np.r_[np.full(20, 1 / 20), 0.]
        gap = np.r_[np.zeros(20), 2.]
        self._vectors = dict(zip(AMINO_ACIDS + "X-", (*standard, unknown, gap), strict=True))

    def encode(self, context: str) -> np.ndarray:
        if len(context) != _CONTEXT_LENGTH or any(symbol not in self._vectors for symbol in context):
            raise ValueError("Expected 12 context symbols from the standard amino acids, X and -")
        return np.concatenate([self._vectors[symbol] for symbol in context])


def presentation_features(pwm_rank: float, offset: int, length: int, context: np.ndarray) -> np.ndarray:
    """Assemble the NN2 inputs in the normalized parameter object's feature order."""
    if not 0 <= pwm_rank <= 100 or offset not in _OFFSETS or length not in _LENGTHS:
        raise ValueError("Invalid PWM rank, core offset or peptide length")
    low = log(1e-4)
    scaled = (log(pwm_rank + 1e-4) - low) / (log(100 + 1e-4) - low)
    offset_vector = np.zeros(len(_OFFSETS))
    offset_vector[offset - _OFFSETS.start] = 1
    length_vector = np.zeros(len(_LENGTHS))
    length_vector[length - _LENGTHS.start] = 1
    return np.r_[scaled, offset_vector, length_vector, _array(context, (_CONTEXT_LENGTH * 21,))]


class PresentationNetwork:
    """Dense ReLU layer followed by a scalar sigmoid."""

    def __init__(self, hidden_weights, hidden_biases, output_weights, output_bias: float):
        hidden_size = len(hidden_biases)
        if not hidden_size or not np.isfinite(output_bias):
            raise ValueError("Expected a nonempty hidden layer and finite output bias")
        self._hidden_weights = _array(hidden_weights, (hidden_size, PRESENTATION_FEATURES))
        self._hidden_biases = _array(hidden_biases, (hidden_size,))
        self._output_weights = _array(output_weights, (hidden_size,))
        self._output_bias = output_bias

    def score(self, features: np.ndarray) -> float:
        hidden = np.maximum(0, self._hidden_weights @ features + self._hidden_biases)
        return float(expit(self._output_weights @ hidden + self._output_bias))


@dataclass(frozen=True)
class PresentationReplicate:
    network: PresentationNetwork
    calibration: EmpiricalTail


@dataclass(frozen=True)
class AlleleScore:
    binding: BindingScore
    pwm_rank: float
    raw_score: float
    rank: float


@dataclass(frozen=True)
class AlleleModel:
    binding: BindingModel
    pwm_calibration: Mapping[int, EmpiricalTail]
    replicates: tuple[PresentationReplicate, ...]

    def __post_init__(self):
        if not self.replicates:
            raise ValueError("At least one calibrated presentation replicate is required")

    def score(self, peptide: str, context: np.ndarray) -> AlleleScore:
        binding = self.binding.score(peptide)
        if len(peptide) not in self.pwm_calibration:
            raise ValueError(f"No binding calibration for peptide length {len(peptide)}")
        rank = self.pwm_calibration[len(peptide)].rank(binding.score)
        features = presentation_features(rank, binding.core_offset, len(peptide), context)
        scores = [item.network.score(features) for item in self.replicates]
        ranks = [item.calibration.rank(score) for item, score in zip(self.replicates, scores, strict=True)]
        return AlleleScore(binding, rank, sum(scores) / len(scores), sum(ranks) / len(ranks))


def score_tsv(queries: TextIO, output: TextIO, alleles: Mapping[str, AlleleModel],
              encoding: ContextEncoding, *, ties: dict | None = None) -> int:
    """Score full-context queries and emit the verified default output columns."""
    if not alleles or any(not name or any(ch in name for ch in "\t\r\n") for name in alleles):
        raise ValueError("Provide a nonempty ordered mapping of named allele models")
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    fields = ("Peptide", "Context", "BestAllele", "%Rank_best", "Core_best", "CoreP1_best", "SubSpec_best")
    writer.writerow((*fields, *(f"{column}_{name}" for name in alleles for column in ("%Rank", "CoreP1", "SubSpec"))))
    count = 0
    for count, row in enumerate(csv.reader(queries, delimiter="\t"), start=1):
        if len(row) != 2 or not row[0]:
            raise ValueError(f"Query row {count} must contain one peptide and one context")
        peptide, context = row
        if not is_scorable(peptide):
            writer.writerow((*row, *(["NA"] * (5 + 3 * len(alleles)))))
            continue
        features = encoding.encode(context)
        scores = {name: model.score(peptide, features) for name, model in alleles.items()}
        name, best = min(scores.items(), key=lambda item: item[1].rank)
        if ties is not None:
            members = [key for key, item in scores.items() if item.rank == best.rank]
            if len(members) > 1:
                ties[str(count)] = members
        start = best.binding.core_start
        writer.writerow((*row, name, best.rank, peptide[start:start + _CORE_LENGTH], start + 1,
                         best.binding.specificity, *(value for result in scores.values()
                         for value in (result.rank, result.binding.core_start + 1, result.binding.specificity))))
    return count


def _unique_object(pairs: list[tuple[str, object]]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate key in parameter manifest")
    return result


def _fields(data, required: set[str], label: str, optional: frozenset[str] = frozenset()) -> dict:
    if not isinstance(data, dict):
        raise ValueError(f"{label} must be an object")
    missing = required - data.keys()
    extra = data.keys() - required - optional
    if missing or extra:
        raise ValueError(f"{label} has missing keys {sorted(missing)} or unexpected keys {sorted(extra)}")
    return data


def _length_map(data, label: str) -> dict:
    if not isinstance(data, dict) or not data or data.keys() - {str(length) for length in _LENGTHS}:
        raise ValueError(f"{label} must be keyed by canonical peptide lengths 12–21")
    return {int(length): value for length, value in data.items()}


def _presentation_calibration(data) -> EmpiricalTail:
    if isinstance(data, dict) and "scores_by_length" in data:
        groups = _fields(data, {"scores_by_length", "length_fractions"}, "Grouped calibration")
        return EmpiricalTail.from_length_groups(
            _length_map(groups["scores_by_length"], "Reference scores"),
            _length_map(groups["length_fractions"], "Length fractions"),
        )
    samples = _fields(data, {"scores"}, "Calibration", frozenset({"weights"}))
    return EmpiricalTail(samples["scores"], samples.get("weights"))


def _allele_from_parameters(data, background) -> tuple[str, AlleleModel]:
    fields = _fields(data, {"name", "specificities", "placements", "pwm_calibration", "replicates"}, "Allele")
    name = fields["name"]
    if not isinstance(name, str) or not name or any(char in name for char in "\t\r\n"):
        raise ValueError("Expected a nonempty allele name without TSV delimiters")
    try:
        placements = _length_map(fields["placements"], "Core placements")
        pwm = _length_map(fields["pwm_calibration"], "PWM calibration")
        if placements.keys() != pwm.keys():
            raise ValueError("Core placements and PWM calibration must cover the same lengths")
        specificities = tuple(Specificity(**_fields(item, {"identifier", "probabilities", "fraction"}, "Specificity"))
                              for item in fields["specificities"])
        replicates = []
        for item in fields["replicates"]:
            replicate = _fields(item, {"network", "calibration"}, "Presentation replicate")
            network = _fields(replicate["network"],
                              {"hidden_weights", "hidden_biases", "output_weights", "output_bias"}, "Network")
            replicates.append(PresentationReplicate(PresentationNetwork(**network),
                                                         _presentation_calibration(replicate["calibration"])))
        binding = BindingModel(specificities, background, placements)
        return name, AlleleModel(binding, {length: EmpiricalTail(scores) for length, scores in pwm.items()},
                                 tuple(replicates))
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"Allele {name}: {error}") from error


def load_parameters(path: str | Path) -> tuple[dict[str, AlleleModel], ContextEncoding]:
    """Load the versioned, normalized JSON manifest used by the standalone CLI."""
    with Path(path).open(encoding="utf-8") as source:
        manifest = json.load(source, object_pairs_hook=_unique_object)
    fields = _fields(manifest, {"schema", "amino_acids", "background", "substitution_probabilities", "alleles"},
                     "Manifest")
    if fields["schema"] != MANIFEST_SCHEMA or fields["amino_acids"] != AMINO_ACIDS:
        raise ValueError(f"Expected schema {MANIFEST_SCHEMA!r} and amino-acid order {AMINO_ACIDS!r}")
    if not isinstance(fields["alleles"], list) or not fields["alleles"]:
        raise ValueError("Manifest requires a nonempty ordered allele array")
    try:
        encoding = ContextEncoding(fields["substitution_probabilities"])
        alleles = {}
        for data in fields["alleles"]:
            name, model = _allele_from_parameters(data, fields["background"])
            if name in alleles:
                raise ValueError(f"Duplicate allele model: {name}")
            alleles[name] = model
        return alleles, encoding
    except (TypeError, OverflowError) as error:
        raise ValueError(f"Invalid parameter manifest: {error}") from error


def score_file(parameters: Path, queries: Path, output: Path, selected: Sequence[str] | None = None,
               *, ties: dict | None = None) -> None:
    if output.resolve() in (queries.resolve(), parameters.resolve()):
        raise ValueError("output must differ from both inputs")
    alleles, encoding = load_parameters(parameters)
    if selected:
        if len(set(selected)) != len(selected):
            raise ValueError("Requested alleles must be distinct")
        unknown = [name for name in selected if name not in alleles]
        if unknown:
            raise ValueError(f"Allele models absent from manifest: {', '.join(unknown)}")
        alleles = {name: alleles[name] for name in selected}
    temporary = None
    try:
        with (queries.open(encoding="utf-8", newline="") as source,
              NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent,
                                 prefix=f".{output.name}.", delete=False) as stream):
            temporary = Path(stream.name)
            score_tsv(source, stream, alleles, encoding, ties=ties)
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Score full-context peptides with a normalized MixMHC2 parameter manifest.")
    parser.add_argument("--parameters", type=Path, required=True)
    parser.add_argument("-i", "--input", type=Path, required=True)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("-a", "--alleles", nargs="+", help="Model names and output order; defaults to manifest order")
    args = parser.parse_args(argv)
    try:
        score_file(args.parameters, args.input, args.output, args.alleles)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
