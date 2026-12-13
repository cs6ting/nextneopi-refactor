"""Offline MHCnuggets 2.4.1 scoring for human tumor candidate replay.

The caller supplies a licensed release directory and, for surrogate alleles,
the model allele recorded by the reference run. No training assets are bundled.
"""

import argparse
import csv
from dataclasses import dataclass
from functools import lru_cache
from io import StringIO
import json
from pathlib import Path
import pickle
import re
from tempfile import NamedTemporaryFile
from typing import Any

import numpy as np
import pandas as pd
from pysam import FastxFile
from scipy.special import expit


LENGTH_LIMIT = {"I": 15, "II": 30}
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWYX"
RESIDUE_INDEX = {aa: index for index, aa in enumerate(AMINO_ACIDS)} | {aa: 20 for aa in "JBU"}
RESIDUE_INDEX["Z"] = -1
EMBEDDING = np.full((21, 21), 0.005, dtype=np.float32)
np.fill_diagonal(EMBEDDING, 0.9)
REPLY_COLUMNS = ("peptide", "ic50", "percentile", "seq_num", "start", "allele")
HLA_NAME = re.compile(r"(?:[A-Z]+\d*)\d{2}:\d{2,3}(?:-[A-Z]+\d*\d{2}:\d{2,3})?")


def model_name(allele: str) -> str:
    fields = allele.upper().removeprefix("HLA-").replace("*", "").split("-")
    name = "-".join(":".join(field.split(":")[:2]) for field in fields)
    if not HLA_NAME.fullmatch(name):
        raise ValueError(f"Expected a human HLA allele, got {allele!r}")
    return "HLA-" + name


def _encode(peptides: tuple[str, ...], width: int) -> np.ndarray:
    if any(not 1 <= len(peptide) <= width for peptide in peptides):
        raise ValueError(f"Expected peptides with 1 to {width} residues")
    encoded = np.full((len(peptides), width), -1, dtype=np.intp)
    for row, peptide in enumerate(peptides):
        try:
            encoded[row, :len(peptide)] = [RESIDUE_INDEX[aa] for aa in peptide]
        except KeyError as error:
            raise ValueError(f"Unsupported residue {error.args[0]!r}") from error
    return encoded


@dataclass(frozen=True)
class LstmWeights:
    kernel: np.ndarray
    recurrent: np.ndarray
    bias: np.ndarray
    hidden_kernel: np.ndarray
    hidden_bias: np.ndarray
    output_kernel: np.ndarray
    output_bias: np.ndarray

    @classmethod
    def read(cls, path: Path):
        import h5py

        layers = []
        with h5py.File(path, "r") as handle:
            for name in handle.attrs["layer_names"].astype(str):
                datasets = {}
                group = handle[name]
                for weight in group.attrs["weight_names"].astype(str):
                    key = weight.rsplit("/", 1)[-1].partition(":")[0]
                    datasets[key] = group[weight][()]
                if datasets:
                    layers.append(datasets)
        if len(layers) != 3:
            raise ValueError(f"Expected an LSTM and two dense layers in {path}")
        lstm, hidden, output = layers
        arrays = (lstm["kernel"], lstm["recurrent_kernel"], lstm["bias"], hidden["kernel"], hidden["bias"],
                  output["kernel"], output["bias"])
        shapes = ((21, 256), (64, 256), (256,), (64, 64), (64,), (64, 1), (1,))
        if any(value.shape != shape or value.dtype != np.float32 for value, shape in zip(arrays, shapes, strict=True)):
            raise ValueError(f"Unexpected MHCnuggets 2.4.1 weight layout in {path}")
        return cls(*arrays)

    def probabilities(self, peptides: tuple[str, ...], mhc_class: str,
                      recurrent_activation: str = "sigmoid") -> np.ndarray:
        if recurrent_activation not in {"sigmoid", "hard_sigmoid"}:
            raise ValueError("Expected sigmoid or hard_sigmoid recurrent gates")
        if not peptides:
            return np.empty(0, dtype=np.float32)
        encoded = _encode(peptides, LENGTH_LIMIT[mhc_class])[:, :max(map(len, peptides))]
        inputs = EMBEDDING @ self.kernel + self.bias
        hidden = np.zeros((len(peptides), 64), dtype=np.float32)
        memory = np.zeros_like(hidden)

        def gate(values):
            if recurrent_activation == "hard_sigmoid":
                return np.clip(values * np.float32(0.2) + np.float32(0.5), 0, 1)
            return expit(values)

        for column in encoded.T:
            gate_inputs = inputs[column] + hidden @ self.recurrent
            incoming, retained, update, exposed = np.split(gate_inputs, 4, axis=1)
            new_memory = gate(retained) * memory + gate(incoming) * np.tanh(update)
            mask = (column != -1)[:, None]
            hidden = np.where(mask, gate(exposed) * np.tanh(new_memory), hidden)
            memory = np.where(mask, new_memory, memory)
        dense = np.tanh(hidden @ self.hidden_kernel + self.hidden_bias)
        return expit((dense @ self.output_kernel + self.output_bias)[:, 0])


@dataclass(frozen=True)
class KerasLstm:
    """Reconstruct the fixed network with Keras layers to preserve release numerics."""

    model: Any

    @classmethod
    def read(cls, path: Path, mhc_class: str, recurrent_activation: str):
        from tensorflow.keras import Sequential, layers

        model = Sequential([
            layers.Masking(mask_value=-4200000, input_shape=(LENGTH_LIMIT[mhc_class], 21)),
            layers.LSTM(64, dropout=0.2, recurrent_dropout=0.2, recurrent_activation=recurrent_activation),
            layers.Dense(64), layers.Dropout(0.2), layers.Activation("tanh"),
            layers.Dense(1), layers.Activation("sigmoid"),
        ])
        model.load_weights(str(path))
        return cls(model)

    def probabilities(self, peptides: tuple[str, ...], mhc_class: str, _activation: str) -> np.ndarray:
        if not peptides:
            return np.empty(0, dtype=np.float32)
        encoded = _encode(peptides, LENGTH_LIMIT[mhc_class])
        values = EMBEDDING[encoded]
        values[encoded == -1] = -4200000
        return self.model.predict(values, batch_size=500, verbose=0)[:, 0]


class _PlainData(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError(f"Unexpected non-data object {module}.{name}")


def _data(path: Path) -> dict:
    with path.open("rb") as stream:
        return _PlainData(stream, encoding="latin1").load()


def _calibration_files(root: Path, mhc_class: str) -> tuple[Path, Path, Path]:
    if mhc_class not in LENGTH_LIMIT:
        raise ValueError(f"Unknown MHC class {mhc_class!r}")
    folder = root / "data" / "production" / f"mhc{mhc_class}"
    return (folder / f"hp_ic50s_c{mhc_class}.pkl",
            folder / f"hp_ic50s_first_percentiles_c{mhc_class}.pkl",
            folder / f"hp_ic50s_hp_lengths_c{mhc_class}.pkl")


def release_files(root: Path, mhc_class: str, allele: str, *, model_allele: str | None = None) -> tuple[Path, ...]:
    """List the selected weights and the calibration files read by this port."""
    predictor = model_name(model_allele or allele)
    weights = root / "saves" / "production"
    adapted = weights / f"{predictor}_BA_to_HLAp.h5"
    path = adapted if adapted.is_file() else weights / f"{predictor}_BA.h5"
    if not path.is_file():
        raise FileNotFoundError(f"No exact MHCnuggets model for {predictor}. Supply the reference run's model allele.")
    return (path, *_calibration_files(root, mhc_class))


@dataclass(frozen=True)
class RankCalibration:
    downsampled: np.ndarray
    first_percentile: np.ndarray
    boundary: float
    proteome_size: int

    @classmethod
    def read(cls, root: Path, mhc_class: str, predictor_allele: str):
        table_path, limit_path, length_path = _calibration_files(root, mhc_class)
        tables = _data(table_path)
        low = np.asarray(tables["first_percentiles"][predictor_allele], dtype=np.float64)
        high = np.asarray(tables["downsampled"][predictor_allele], dtype=np.float64)
        limits = _data(limit_path)
        lengths = _data(length_path)
        return cls(high, low, limits[predictor_allele], lengths[predictor_allele])

    @staticmethod
    def _ranks(scores: np.ndarray, reference: np.ndarray, denominator: int) -> np.ndarray:
        before = np.searchsorted(reference, scores, side="left")
        including = np.searchsorted(reference, scores, side="right")
        # At a tie the release uses the mean of the first and last 1-based ranks.
        return (before + (including - before + 1) * 0.5 * (including != before)) / denominator

    def ranks(self, scores: np.ndarray) -> np.ndarray:
        use_full = scores <= self.boundary
        result = np.empty_like(scores)
        result[use_full] = self._ranks(scores[use_full], self.first_percentile, self.proteome_size)
        result[~use_full] = self._ranks(scores[~use_full], self.downsampled, len(self.downsampled))
        return result


@dataclass(frozen=True)
class FrozenScorer:
    mhc_class: str
    predictor_allele: str
    weight_file: Path
    weights: LstmWeights | KerasLstm
    calibration: RankCalibration
    recurrent_activation: str = "sigmoid"

    @classmethod
    def from_release(cls, root: Path, mhc_class: str, allele: str, *, model_allele: str | None = None,
                     recurrent_activation: str = "sigmoid", backend: str = "numpy"):
        if backend not in {"numpy", "keras"}:
            raise ValueError(f"Unknown MHCnuggets numerical backend {backend!r}")
        predictor = model_name(model_allele or allele)
        path, *_ = release_files(root, mhc_class, allele, model_allele=model_allele)
        network = KerasLstm.read(path, mhc_class, recurrent_activation) if backend == "keras" else LstmWeights.read(path)
        return cls(mhc_class, predictor, path, network,
                   RankCalibration.read(root, mhc_class, predictor), recurrent_activation)

    def score(self, peptides: tuple[str, ...]) -> tuple[np.ndarray, np.ndarray]:
        probability = self.weights.probabilities(peptides, self.mhc_class, self.recurrent_activation)
        affinity = np.asarray([50000 ** (1.0 - float(value)) for value in probability])
        return affinity, self.calibration.ranks(affinity)


def _pvac_percentiles(ranks: np.ndarray) -> np.ndarray:
    # The pVACtools adapter parses the rounded fractions, scales them to
    # percent, then parses the intervening CSV before emitting its TSV reply.
    rank_csv = StringIO("rank\n" + "\n".join(str(round(float(rank), 4)) for rank in ranks))
    scaled = pd.read_csv(rank_csv)["rank"] * 100
    return pd.read_csv(StringIO(scaled.to_csv(index=False)))["rank"].to_numpy()


def _read_manifest(manifest: Path) -> tuple[Path, dict[str, dict[str, str]]]:
    value = json.loads(manifest.read_text(encoding="utf-8"))
    root = (manifest.resolve().parent / value["release"]).resolve()
    alleles = {}
    for mhc_class, calls in value["alleles"].items():
        if mhc_class not in LENGTH_LIMIT:
            raise ValueError(f"Unknown MHC class {mhc_class!r} in {manifest}")
        entries = {}
        for allele, model in calls.items():
            requested, predictor = model_name(allele), model_name(model)
            if entries.setdefault(requested, predictor) != predictor:
                raise ValueError(f"Conflicting MHCnuggets model for {allele} in {manifest}")
        alleles[mhc_class] = entries
    if not any(alleles.values()):
        raise ValueError(f"No MHCnuggets allele mappings in {manifest}")
    return root, alleles


def asset_files(manifest: Path) -> tuple[Path, ...]:
    """Return the manifest, distinct weights and calibration inputs for fingerprinting."""
    root, mappings = _read_manifest(manifest)
    paths = {file for mhc_class, alleles in mappings.items() for allele, predictor in alleles.items()
             for file in release_files(root, mhc_class, allele, model_allele=predictor)}
    return (manifest.resolve(), *sorted(paths))


@lru_cache(maxsize=4)
def _cached_scorer(root: Path, mhc_class: str, predictor: str,
                   _file_stamps: tuple[tuple[Path, int, int], ...]) -> FrozenScorer:
    return FrozenScorer.from_release(root, mhc_class, predictor, backend="keras")


def configured_scorer(manifest: Path, mhc_class: str, allele: str) -> FrozenScorer:
    """Load a manifest-selected Keras scorer and reuse it within the process."""
    root, mappings = _read_manifest(manifest)
    predictor = mappings.get(mhc_class, {}).get(model_name(allele))
    if predictor is None:
        raise ValueError(f"Missing MHCnuggets class {mhc_class} mapping for {allele} in {manifest}")
    files = release_files(root, mhc_class, allele, model_allele=predictor)
    stamps = []
    for path in files:
        stamp = path.stat()
        stamps.append((path, stamp.st_size, stamp.st_mtime_ns))
    return _cached_scorer(root, mhc_class, predictor, tuple(stamps))


def write_pvac_reply(scorer: FrozenScorer, fasta: Path, allele: str, length: int, output: Path) -> int:
    """Emit one adapter-compatible TSV in the order of the pVAC 5.3.0 wrapper."""
    if not 1 <= length <= LENGTH_LIMIT[scorer.mhc_class]:
        raise ValueError(f"Length {length} exceeds the class {scorer.mhc_class} model input")
    windows: dict[str, list[tuple[str, int]]] = {}
    with FastxFile(str(fasta)) as records:
        for record in records:
            for start in range(len(record.sequence) - length + 1):
                peptide = record.sequence[start:start + length].upper()
                windows.setdefault(peptide, []).append((record.name, start + 1))
    n_rows = 0
    names_are_integers = all(name.isascii() and name.isdecimal() for matches in windows.values() for name, _ in matches)
    peptides = tuple(windows)
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False) as stream:
        staged = Path(stream.name)
        try:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(REPLY_COLUMNS)
            chunk_size = max(1, len(peptides)) if isinstance(scorer.weights, KerasLstm) else 1024
            for first in range(0, len(peptides), chunk_size):
                batch = peptides[first:first + chunk_size]
                affinity, ranks = scorer.score(batch)
                percentiles = _pvac_percentiles(ranks)
                for peptide, ic50, percentile in zip(batch, affinity, percentiles, strict=True):
                    for name, start in windows[peptide]:
                        writer.writerow((peptide, round(float(ic50), 2), percentile,
                                         int(name) if names_are_integers else name, start, allele))
                        n_rows += 1
            stream.close()
            staged.replace(output)
        finally:
            staged.unlink(missing_ok=True)
    return n_rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", required=True, type=Path, help="verified release directory containing data and saves")
    parser.add_argument("--class", required=True, choices=LENGTH_LIMIT, dest="mhc_class")
    parser.add_argument("--allele", required=True)
    parser.add_argument("--model-allele", help="surrogate allele recorded by the reference run")
    parser.add_argument("--recurrent-activation", choices=("sigmoid", "hard_sigmoid"), default="sigmoid")
    parser.add_argument("--backend", choices=("numpy", "keras"), default="numpy")
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--length", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    scorer = FrozenScorer.from_release(args.release, args.mhc_class, args.allele, model_allele=args.model_allele,
                                       recurrent_activation=args.recurrent_activation, backend=args.backend)
    rows = write_pvac_reply(scorer, args.fasta, args.allele, args.length, args.output)
    print(f"{rows} rows from {scorer.predictor_allele} using {scorer.weight_file.name}")


if __name__ == "__main__":
    main()
