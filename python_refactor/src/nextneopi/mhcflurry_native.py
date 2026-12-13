"""Inference for the released MHCflurry 2.0.6 human class-I presentation bundle."""

from dataclasses import dataclass
import csv
from functools import lru_cache
from io import StringIO
import json
from pathlib import Path
import re

import numpy as np
from scipy.special import expit


# BLOSUM62 in the order used by the published networks. The X channel is
# release-specific and encodes padding separately from the 20 residues.
_ALPHABET = "ARNDCQEGHILKMFPSTWYVX"
_ORDER = np.array([_ALPHABET.index(a) for a in sorted(_ALPHABET[:-1]) + ["X"]])
_AA = {a: i for i, a in enumerate(sorted(_ALPHABET[:-1]) + ["X"])}
_MATRIX = np.array([
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, 0],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 0],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 0],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, 0],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 0],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, 0],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, 0],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, 0],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, 0],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, 0],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, 0],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, 0],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, 0],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
], dtype=np.float32)[np.ix_(_ORDER, _ORDER)]
_HEADER = ("allele", "peptide", "ic50", "percentile", "mhcflurry_processing_score",
           "mhcflurry_presentation_score", "mhcflurry_presentation_percentile", "seq_num", "start")
_AFFINITY = "affinity_predictor"
_PROCESSING = "processing_predictor_"


@dataclass(frozen=True)
class Scores:
    affinity: np.ndarray
    affinity_percentile: np.ndarray
    processing: np.ndarray
    presentation: np.ndarray
    presentation_percentile: np.ndarray


def _models(root, directory):
    folder = root / directory
    with (folder / "manifest.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            yield json.loads(row["config_json"]), folder / f"weights_{row['model_name']}.npz"


def asset_files(root: Path) -> tuple[Path, ...]:
    """Return the release files required to fingerprint the inference backend."""
    files = [root / "weights.csv", root / "percent_ranks.csv", root / _AFFINITY / "allele_sequences.csv",
             root / _AFFINITY / "percent_ranks.csv"]
    for directory in (_AFFINITY, _PROCESSING + "with_flanks", _PROCESSING + "without_flanks"):
        files.append(root / directory / "manifest.csv")
        files.extend(weights for _, weights in _models(root, directory))
    return tuple(files)


@lru_cache(maxsize=1)
def _alleles(root):
    with (root / _AFFINITY / "allele_sequences.csv").open(encoding="utf-8", newline="") as stream:
        return {row["allele"]: row["sequence"] for row in csv.DictReader(stream)}


def _allele_name(allele):
    match = re.fullmatch(r"(?:HLA-)?([ABC])\*?(\d{2}):?(\d{2})", allele.upper())
    if match is None:
        raise ValueError(f"Expected a two-field human HLA-A/B/C name, got {allele!r}")
    locus, group, subtype = match.groups()
    return f"HLA-{locus}*{group}:{subtype}"


def _encode(sequences):
    return _MATRIX[[_AA.get(residue, _AA["X"]) for seq in sequences for residue in seq]].reshape(
        len(sequences), len(sequences[0]), len(_AA))


def _affinity_encoding(peptides):
    def position(peptide):
        remaining = 15 - len(peptide)
        return peptide.ljust(15, "X") + ("X" * (remaining // 2) + peptide).ljust(15, "X") + peptide.rjust(15, "X")
    return _encode([position(p) for p in peptides]).reshape(len(peptides), -1)


@lru_cache(maxsize=3)
def _load_models(root, directory):
    import tensorflow as tf

    loaded = []
    for config, path in _models(root, directory):
        graph = json.loads(config["network_json"])["config"]
        with np.load(path, allow_pickle=False) as archive:
            weights = iter(tf.constant(archive[f"array_{i}"]) for i in range(len(archive.files)))
            parameters = {}
            for layer in graph["layers"]:
                kind = layer["class_name"]
                if kind == "Embedding":
                    next(weights)
                elif kind in ("Dense", "Conv1D"):
                    parameters[layer["name"]] = next(weights), next(weights)
            if next(weights, None) is not None:
                raise ValueError(f"Unconsumed weights in {path}")
        loaded.append((config["hyperparameters"], graph, parameters))
    return loaded


def _dense(tf, signal, weights, activation):
    kernel, bias = weights
    return tf.keras.activations.get(activation)(tf.nn.bias_add(tf.linalg.matmul(signal, kernel), bias))


def _affinity_model(tf, model, peptide, allele):
    _, graph, weights = model
    values = {"flattened_0": peptide, "allele_flat": allele}
    for layer in graph["layers"]:
        name, kind = layer["name"], layer["class_name"]
        if name in values or kind in ("InputLayer", "Embedding"):
            continue
        parents = [values[node[0]] for node in layer["inbound_nodes"][0]]
        if kind == "Concatenate":
            values[name] = tf.concat(parents, axis=1)
        elif kind == "Dense":
            values[name] = _dense(tf, parents[0], weights[name], layer["config"]["activation"])
        elif kind == "Dropout":
            values[name] = parents[0]
        else:
            raise ValueError(f"Unexpected layer {kind!r} in affinity graph")
    return values[graph["output_layers"][0][0]][:, 0]


@lru_cache(maxsize=1)
def _affinity_networks(root):
    import tensorflow as tf

    residue_width = len(_AA)
    allele_width = len(next(iter(_alleles(root).values()))) * residue_width
    signature = (tf.TensorSpec((None, 45 * residue_width), tf.float32),
                 tf.TensorSpec((None, allele_width), tf.float32))

    def compile_network(model):
        @tf.function(input_signature=signature, autograph=False)
        def evaluate(peptides, hla):
            return _affinity_model(tf, model, peptides, hla)

        return evaluate

    # Graph execution preserves the release runtime's fused dense arithmetic.
    return tuple(compile_network(model) for model in _load_models(root, _AFFINITY))


def _processing_model(tf, model, sequence, lengths):
    knobs, _, weights = model
    n_flank, c_flank = knobs["n_flank_length"], knobs["c_flank_length"]
    activation = knobs["convolutional_activation"]

    def convolution(name, signal, nonlinear):
        kernel, bias = weights[name]
        return tf.keras.activations.get(nonlinear)(
            tf.nn.bias_add(tf.nn.convolution(signal, kernel, padding="SAME"), bias))

    signal = convolution("conv1", sequence, activation)
    columns = tf.range(sequence.shape[1])[None, :]
    ends = lengths + n_flank
    summary = []
    layers = len(knobs["post_convolutional_dense_layer_sizes"])
    for flank, upstream in (("n_flank", True), ("c_flank", False)):
        side = signal
        for i in range(layers + 1):
            side = convolution(f"{flank}_post_{i}", side, "tanh" if i == layers else activation)
        edge = side[:, n_flank, :] if upstream else tf.squeeze(
            tf.gather(side, ends - 1, axis=1, batch_dims=1), axis=-1)
        first = n_flank + int(upstream)
        last = ends - int(not upstream)
        interior = (columns >= first) & (columns < last)
        strongest = tf.reduce_max((side + 1) * tf.cast(interior[..., None], tf.float32), axis=1)
        summary.extend((edge, 1 - strongest))
        name = f"{flank}_avg_dense"
        if name in weights:
            outside = columns < n_flank if upstream else (columns >= ends) & (columns < ends + c_flank)
            pooled = tf.reduce_mean((signal + 1) * tf.cast(outside[..., None], tf.float32), axis=1) - 1
            summary.append(_dense(tf, pooled, weights[name], "tanh"))
    logits = _dense(tf, tf.concat(summary, axis=1), weights["output"], "linear")
    rows = logits.shape[0]
    # Keep all real rows in full float32 vector blocks for the CPU sigmoid.
    # The scalar remainder in the TensorFlow kernel can round differently.
    padding = (-rows) % 16
    if padding:
        logits = tf.pad(logits, ((0, padding), (0, 0)))
    return tf.nn.sigmoid(logits)[:rows, 0].numpy().astype(np.float64)


@lru_cache(maxsize=8)
def _calibration(root, allele):
    import pandas as pd

    affinity = root / _AFFINITY / "percent_ranks.csv"
    with affinity.open(encoding="utf-8", newline="") as stream:
        fields = next(csv.reader(stream))
    column = allele
    if column not in fields:
        alleles = _alleles(root)
        column = next((a for a in fields[1:] if alleles.get(a) == alleles[allele]), None)
    if column is None:
        raise ValueError(f"No release affinity percentile calibration for {allele}")
    x = pd.read_csv(affinity, usecols=[0, fields.index(column)]).to_numpy(dtype=float)
    y = pd.read_csv(root / "percent_ranks.csv").to_numpy(dtype=float)
    weights = pd.read_csv(root / "weights.csv", index_col=0)
    return x, y, weights


def _percentile(table, scores):
    bin_index = np.searchsorted(table[1:-1, 0], scores)
    return np.minimum(table[bin_index, 1], 100.0)


def scores(root: Path, allele: str, peptides, *, n_flanks=None, c_flanks=None) -> Scores:
    """Return five score vectors for fixed human peptide windows, in input order."""
    import tensorflow as tf

    root = root.resolve()
    allele = _allele_name(allele)
    peptides = tuple(p.upper() for p in peptides)
    if any(len(p) < 8 or len(p) > 15 for p in peptides):
        raise ValueError("pVACtools MHCflurry peptide lengths must be 8–15")
    if (n_flanks is None) != (c_flanks is None):
        raise ValueError("Specify both flank lists or neither")
    if n_flanks is not None and (len(n_flanks) != len(peptides) or len(c_flanks) != len(peptides)):
        raise ValueError("Flank lists must match the number of peptides")
    if not peptides:
        return Scores(*(np.empty(0, dtype=np.float64) for _ in range(5)))
    if allele not in _alleles(root):
        raise ValueError(f"No release pseudosequence for {allele}")
    flank_type = "without_flanks" if n_flanks is None else "with_flanks"
    if n_flanks is None:
        processing_input = [p.ljust(15, "X") for p in peptides]
    else:
        processing_input = [(n.upper()[-5:].rjust(5, "X") + p + c.upper()[:5].ljust(5, "X")).ljust(25, "X")
                            for n, p, c in zip(n_flanks, peptides, c_flanks, strict=True)]
    peptide_encoding = _affinity_encoding(peptides)
    per_allele = _encode([_alleles(root)[allele]]).reshape(1, -1)
    process_encoding = _encode(processing_input)
    lengths = np.array(list(map(len, peptides)), dtype=np.int32)[:, None]
    affinity_models = _affinity_networks(root)
    processing_models = _load_models(root, _PROCESSING + flank_type)
    affinities, processing = [], []
    for start in range(0, len(peptides), 4096):
        chunk = slice(start, start + 4096)
        block = tf.constant(peptide_encoding[chunk])
        hla = tf.constant(np.broadcast_to(per_allele, (block.shape[0], per_allele.shape[1])))
        target = np.stack([model(block, hla).numpy().astype(np.float64) for model in affinity_models], axis=1)
        affinities.append(np.exp(np.mean(np.log(50000.0 ** (1.0 - target)), axis=1)))
        block = tf.constant(process_encoding[chunk])
        sizes = tf.constant(lengths[chunk])
        processing.append(np.mean([_processing_model(tf, model, block, sizes) for model in processing_models], axis=0))
    affinity, processing = np.concatenate(affinities), np.concatenate(processing)
    affinity_calibration, presentation_calibration, weights = _calibration(root, allele)
    w = weights.loc[flank_type]
    affinity_score = np.clip(1 - np.log(affinity) / np.log(50000.0), 0, 1)
    logit = np.stack((affinity_score, processing), axis=1) @ w[["affinity_score", "processing_score"]].to_numpy()
    presentation = expit(logit + w["intercept"])
    return Scores(affinity, _percentile(affinity_calibration, affinity), processing, presentation,
                  100 - _percentile(presentation_calibration, presentation))


def reply(root: Path, fasta: Path, allele: str, length: int) -> str:
    """Render the pVACtools 5.3.0 monoallelic, no-flank reply."""
    import pandas as pd
    from pysam import FastxFile

    with FastxFile(str(fasta)) as records:
        windows = [(record.sequence[i:i + length], record.name, i + 1)
                   for record in records for i in range(len(record.sequence) - length + 1)]
    if not windows:
        return ""
    unique = list(dict.fromkeys(p for p, _, _ in windows))
    predictions = scores(root, allele, unique)
    by_peptide = dict(zip(unique, zip(predictions.affinity, predictions.affinity_percentile, predictions.processing,
                                     predictions.presentation, predictions.presentation_percentile, strict=True),
                          strict=True))
    rows = [(allele, peptide, *by_peptide[peptide], sequence, start) for peptide, sequence, start in windows]
    scored = pd.DataFrame(rows, columns=_HEADER)
    # The release adapter parses the predictor CSV before writing the reply TSV.
    parsed = pd.read_csv(StringIO(scored.to_csv(index=False)), dtype={"seq_num": str}, keep_default_na=False)
    return parsed.to_csv(sep="\t", index=False)


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", required=True, type=Path)
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--allele", required=True)
    parser.add_argument("--length", required=True, type=int, choices=range(8, 16))
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(reply(args.models, args.fasta, args.allele, args.length), encoding="utf-8")


if __name__ == "__main__":
    main()
