"""Run the released DeepImmuno-CNN weights through the local prediction backend."""

import csv
from functools import lru_cache
from io import StringIO
from pathlib import Path
import re

import numpy as np
from pysam import FastxFile


_RESIDUES = {base: index for index, base in enumerate("ARNDCQEGHILKMFPSTWYV-")}
_HLA_NAME = re.compile(r"HLA-([ABC])\*(\d{2})(\d+)")
_CHECKPOINT = Path("models/cnn_model_331_3_7")


def asset_files(root: Path) -> tuple[Path, ...]:
    return (root / "data/after_pca.txt", root / "data/hla2paratopeTable_aligned.txt",
            root / _CHECKPOINT / "checkpoint", root / _CHECKPOINT / ".index",
            root / _CHECKPOINT / ".data-00000-of-00001")


def _hla_sequence(name: str, alleles: dict[str, str]) -> str:
    if name in alleles:
        return alleles[name]
    if (query := _HLA_NAME.fullmatch(name)) is None:
        raise ValueError(f"Invalid DeepImmuno class I allele {name!r}")
    locus, family, subtype = query.groups()
    candidates = [(key, m[2], m[3]) for key in alleles
                  if (m := _HLA_NAME.fullmatch(key)) and m[1] == locus]
    same_family = [(key, candidate_subtype) for key, group, candidate_subtype in candidates if group == family]
    if same_family:
        nearest = min(same_family, key=lambda entry: abs(int(entry[1]) - int(subtype)))[0]
    elif candidates:
        nearest = min(candidates, key=lambda entry: abs(int(entry[1]) - int(family)))[0]
    else:
        raise ValueError(f"No DeepImmuno reference sequence for HLA locus {locus}")
    return alleles[nearest]


def _encode(sequences, features: np.ndarray) -> np.ndarray:
    return features[[
        [_RESIDUES["-" if residue == "X" else residue.upper()] for residue in sequence]
        for sequence in sequences
    ]][..., None]


@lru_cache(maxsize=1)
def _load(root: Path):
    encoding, allele_table, *weights = asset_files(root)
    if not all(path.is_file() for path in (encoding, allele_table, *weights)):
        raise FileNotFoundError(f"Incomplete DeepImmuno 1.0 release assets in {root}")
    from tensorflow import keras

    features = np.loadtxt(encoding, dtype=np.float32)
    with allele_table.open(encoding="utf-8", newline="") as stream:
        alleles = {row["HLA"]: row["pseudo"] for row in csv.DictReader(stream, delimiter="\t")}
    if features.shape != (len(_RESIDUES), 12) or not alleles or any(len(seq) != 46 for seq in alleles.values()):
        raise ValueError(f"Invalid DeepImmuno 1.0 encoding resources in {root}")

    def block(signal, filters, kernel, *, pool=False):
        layers = keras.layers
        signal = layers.Conv2D(filters, kernel)(signal)
        signal = layers.BatchNormalization()(signal)
        signal = keras.activations.relu(signal)
        return layers.MaxPooling2D((2, 1))(signal) if pool else signal

    peptide = keras.Input((10, 12, 1))
    hla = keras.Input((46, 12, 1))
    peptide_side = block(block(peptide, 16, (2, 12)), 32, (2, 1), pool=True)
    hla_side = block(block(hla, 16, (15, 12), pool=True), 32, (9, 1), pool=True)
    fused = keras.layers.Concatenate()([keras.layers.Flatten()(side) for side in (peptide_side, hla_side)])
    hidden = keras.layers.Dense(128, activation="relu")(fused)
    score = keras.layers.Dense(1, activation="sigmoid")(hidden)
    model = keras.Model((peptide, hla), score)
    # The release checkpoint includes training state. Require every inference variable.
    model.load_weights(str(root / _CHECKPOINT) + "/").assert_existing_objects_matched().expect_partial()
    return model, features, alleles


def scores(root: Path, allele: str, peptides: tuple[str, ...]) -> np.ndarray:
    """Score fixed 9/10-residue windows with the release encoding and checkpoint."""
    if any(len(peptide) not in (9, 10) for peptide in peptides):
        raise ValueError("DeepImmuno 1.0 supports 9- and 10-residue peptides")
    if not peptides:
        return np.empty(0, dtype=np.float32)
    model, features, alleles = _load(root.resolve())
    padded = [p[:5] + "-" + p[5:] if len(p) == 9 else p for p in peptides]
    hla = _encode((_hla_sequence(allele.replace(":", ""), alleles),), features)
    encoded = _encode(padded, features)
    return model.predict((encoded, np.repeat(hla, len(peptides), axis=0)), batch_size=32, verbose=0)[:, 0]


def reply(root: Path, fasta: Path, allele: str, length: int) -> str:
    """Return the same score and FASTA position columns consumed by the pVAC parser."""
    with FastxFile(str(fasta)) as records:
        windows = [(record.name, i + 1, record.sequence[i:i + length])
                   for record in records for i in range(len(record.sequence) - length + 1)]
    peptides = tuple(dict.fromkeys(peptide for _, _, peptide in windows))
    results = dict(zip(peptides, scores(root, allele, peptides), strict=True))
    text = StringIO(newline="")
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(("peptide", "allele", "immunogenicity", "seq_num", "start"))
    display_allele = allele.replace(":", "")
    writer.writerows((peptide, display_allele, results[peptide], name, start) for name, start, peptide in windows)
    return text.getvalue()
