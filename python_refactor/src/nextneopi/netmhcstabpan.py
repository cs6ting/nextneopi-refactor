"""Evaluate the released NetMHCstabpan 1.0 stability ensemble with NumPy."""

from dataclasses import dataclass
from functools import lru_cache
from math import log, sqrt
from pathlib import Path

import numpy as np


_ALPHABET = "ARNDCQEGHILKMFPSTWYVX"
_ENCODING = {aa: i for i, aa in enumerate(_ALPHABET)}
_CODEBOOK = np.eye(len(_ALPHABET))
_BATCH_PEPTIDES = 256


def asset_files(root: Path) -> tuple[Path, ...]:
    """Identify the release files that can affect predictions and ranks."""
    return (root / "MHC_pseudo.dat", root / "training.pseudo", root / "matrices/BLOSUM62",
            root / "syn/synaps", *sorted((root / "threshold").glob("*.thr")))


@dataclass(frozen=True)
class _Release:
    alleles: dict[str, str]
    training: dict[str, str]
    blosum: dict[tuple[str, str], int]
    hidden: np.ndarray
    hidden_bias: np.ndarray
    output: np.ndarray
    output_bias: np.ndarray


@lru_cache(maxsize=1)
def _load(root: Path) -> _Release:
    alleles = dict(line.split() for line in (root / "MHC_pseudo.dat").read_text().splitlines())
    training = dict(line.split() for line in (root / "training.pseudo").read_text().splitlines())
    matrix = [line.split() for line in (root / "matrices/BLOSUM62").read_text().splitlines()
              if line.strip() and not line.startswith("#")]
    blosum = {(a, b): int(value) for a, *column_values in matrix[1:]
              for b, value in zip(matrix[0], column_values, strict=True)}
    sections = (root / "syn/synaps").read_text().split("TESTRUNID ")[1:]
    if len(sections) != 30:
        raise ValueError(f"Expected 30 NetMHCstabpan 1.0 checkpoints in {root}")
    hidden, hidden_bias, output, output_bias = [], [], [], []
    for section in sections:
        lines = section.splitlines()
        inputs, units, result = (int(line.split()[0]) for line in lines[1:4])
        weights = np.fromstring("\n".join(lines[5:]), sep=" ")
        boundary = units * (inputs + 1)
        if (inputs, result, len(weights)) != (43 * len(_ALPHABET), 1, boundary + units + 1):
            raise ValueError(f"Unexpected NetMHCstabpan layer layout in {root}")
        layer = weights[:boundary].reshape(units, inputs + 1)
        hidden.append(layer[:, :-1])
        hidden_bias.append(layer[:, -1])
        output.append(weights[boundary:-1])
        output_bias.append(weights[-1])
    combined = np.zeros((len(sections), sum(map(len, output))))
    start = 0
    for network, weights in enumerate(output):
        combined[network, start:start + len(weights)] = weights
        start += len(weights)
    return _Release(alleles, training, blosum, np.ascontiguousarray(np.concatenate(hidden).T),
                    np.concatenate(hidden_bias), np.ascontiguousarray(combined.T), np.asarray(output_bias))


def _shorten(peptide: str) -> tuple[str, ...]:
    length = len(peptide)
    if length == 9:
        return (peptide,)
    if length == 8:
        return tuple(peptide[:i] + "X" + peptide[i:] for i in range(3, 8))
    if 10 <= length <= 14:
        gap = length - 9
        return tuple(peptide[:i] + peptide[i + gap:] for i in range(3, 9))
    raise ValueError("NetMHCstabpan supports 8 to 14 amino acids")


def _distance(left: str, right: str, matrix: dict[tuple[str, str], int]) -> float:
    joint = sum(matrix[a, b] for a, b in zip(left, right, strict=True))
    left_norm = sum(matrix[a, a] for a in left)
    right_norm = sum(matrix[b, b] for b in right)
    return 1 - joint / sqrt(left_norm * right_norm)


def _sigmoid(values: np.ndarray) -> np.ndarray:
    return 1 / (1 + np.exp(-values))


@lru_cache(maxsize=128)
def _thresholds(root: Path, pseudo: str) -> tuple[np.ndarray, np.ndarray]:
    calibration = root / "threshold" / f"{pseudo}.thr"
    if not calibration.is_file():
        raise ValueError(f"No NetMHCstabpan 1.0 rank calibration for pseudosequence {pseudo}")
    values = np.loadtxt(calibration, usecols=(0, 2), ndmin=2)
    return values[:, 0], -values[:, 1]


def _window_scores(release: _Release, pools: list[tuple[str, ...]], pseudo: str) -> np.ndarray:
    tests = [p + pseudo for pool in pools for p in pool]
    try:
        sequences = [[_ENCODING[aa] for aa in sequence] for sequence in tests]
    except KeyError as error:
        raise ValueError(f"Unsupported NetMHCstabpan amino acid {error.args[0]!r}") from error
    encoded = _CODEBOOK[sequences].reshape(len(sequences), -1)
    hidden = _sigmoid(encoded @ release.hidden + release.hidden_bias)
    # The standalone report averages the six-decimal outputs of the distinct 9-residue windows.
    return np.round(_sigmoid(hidden @ release.output + release.output_bias).mean(axis=1), 6)


def _half_life(probability: float) -> float:
    if probability == 0:
        return 0.0
    if probability == 1:
        return float("inf")
    return -log(2) / log(probability)


def predict(root: Path, allele: str, peptides: tuple[str, ...]) -> tuple[tuple[str, str, str, str], ...]:
    """Return stability, half-life, percentage rank and training neighbour fields."""
    if not peptides:
        return ()
    root = root.resolve()
    release = _load(root)
    allele = allele.replace("*", "")
    if allele not in release.alleles:
        return (("NA", "NA", "NA", "NA"),) * len(peptides)
    pseudo = release.alleles[allele]
    nearest = min(release.training, key=lambda key: _distance(pseudo, release.training[key], release.blosum))
    distance = _distance(pseudo, release.training[nearest], release.blosum)
    displayed_distance = np.float32(f"{distance:.4f}")
    neighbour = f"{nearest} (distance: {displayed_distance:.3f})"
    ranks, thresholds = _thresholds(root, pseudo)
    output = []
    for offset in range(0, len(peptides), _BATCH_PEPTIDES):
        pools = [_shorten(peptide.upper()) for peptide in peptides[offset:offset + _BATCH_PEPTIDES]]
        window_scores = _window_scores(release, pools, pseudo)
        start = 0
        for pool in pools:
            stop = start + len(pool)
            probability = float(window_scores[start:stop].mean())
            start = stop
            index = np.searchsorted(thresholds, -probability)
            # The release reports its default rank when all expanded windows round to zero.
            rank = 50 if probability == 0 else ranks[index] if index < len(ranks) else 100
            output.append((f"{probability:.3f}", f"{_half_life(probability):.2f}", f"{rank:.2f}", neighbour))
    return tuple(output)
