"""BigMHC_IM pVAC reply interfaces and an untrained synthetic fixture.

The paper describes a wide bidirectional LSTM, a peptide-anchor branch, and
an allele-conditioned output. This fixture exercises those operations at a
small width with generated weights and artificial allele encodings. Its
scores are only for software acceptance tests.
"""

import csv
from dataclasses import dataclass
from functools import lru_cache
from io import StringIO
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from pysam import FastxFile
from scipy.special import expit


REPLY_COLUMNS = ("allele", "peptide", "tgt", "len", "BigMHC_IM", "seq_num", "start")
_RESIDUES = {residue: code for code, residue in enumerate("ACDEFGHIKLMNPQRSTVWY")}
_FIXTURE_HLA = {
    "HLA-A*02:01": (0, 3, 2, 1, 0, 2),
    "HLA-A*24:02": (2, 0, 1, 3, 2, 0),
}
_HLA_STATES = 4
_WINDOW = 8
_HIDDEN = 4
_MIN_LENGTH, _MAX_LENGTH = 8, 11


def asset_files(root: Path) -> tuple[Path, ...]:
    """Enumerate the configured BigMHC_IM 1.0 resources without loading them."""
    from .bigmhc_assets import asset_files as release_assets

    return release_assets(root)


def reply(root: Path, fasta: Path, allele: str, length: int, *, reference_fasta: Path | None = None) -> str:
    """Score a BC009 FASTA partition using the supplied BigMHC_IM 1.0 weights."""
    from .bigmhc_release import reply as release_reply

    return release_reply(root, fasta, allele, length, reference_fasta=reference_fasta)


@dataclass(frozen=True)
class _Affine:
    kernel: np.ndarray
    bias: np.ndarray

    def __call__(self, inputs: np.ndarray) -> np.ndarray:
        return inputs @ self.kernel + self.bias


@dataclass(frozen=True)
class _FixtureMember:
    first: tuple[_Affine, _Affine]
    second: tuple[_Affine, _Affine]
    anchors: tuple[_Affine, _Affine]
    attention: _Affine
    bias: float


@lru_cache(maxsize=1)
def _fixture_members() -> tuple[_FixtureMember, ...]:
    generator = np.random.default_rng(127)

    def affine(inputs: int, outputs: int) -> _Affine:
        return _Affine(generator.uniform(-0.2, 0.2, (inputs, outputs)),
                       generator.uniform(-0.1, 0.1, outputs))

    window_width = _WINDOW * len(_RESIDUES)
    hla_width = len(next(iter(_FIXTURE_HLA.values()))) * _HLA_STATES
    return tuple(_FixtureMember(
        first=(affine(window_width + _HIDDEN, 4 * _HIDDEN),
               affine(window_width + _HIDDEN, 4 * _HIDDEN)),
        second=(affine(window_width + 3 * _HIDDEN, 4 * _HIDDEN),
                affine(window_width + 3 * _HIDDEN, 4 * _HIDDEN)),
        anchors=(affine(window_width + hla_width, 8), affine(8, 6)),
        attention=affine(4 * _HIDDEN + 6, hla_width),
        bias=float(generator.uniform(-0.2, 0.2)),
    ) for _ in range(7))


def _one_hot(peptides: tuple[str, ...]) -> np.ndarray:
    indices = np.array([[_RESIDUES[residue] for residue in peptide] for peptide in peptides])
    return np.eye(len(_RESIDUES))[indices]


def _recurrent(inputs: np.ndarray, layer: _Affine) -> np.ndarray:
    hidden = np.zeros((inputs.shape[0], _HIDDEN))
    cell = np.zeros_like(hidden)
    output = []
    for step in inputs.transpose(1, 0, 2):
        gates = layer(np.concatenate((step, hidden), axis=1))
        update, forget, proposal, expose = np.split(gates, 4, axis=1)
        cell = expit(forget) * cell + expit(update) * np.tanh(proposal)
        hidden = expit(expose) * np.tanh(cell)
        output.append(hidden)
    return np.stack(output, axis=1)


def _bidirectional(inputs: np.ndarray, layers: tuple[_Affine, _Affine]) -> np.ndarray:
    forward = _recurrent(inputs, layers[0])
    backward = _recurrent(inputs[:, ::-1], layers[1])[:, ::-1]
    return np.concatenate((forward, backward), axis=2)


def _fixture_scores(peptides: tuple[str, ...], allele: str) -> np.ndarray:
    if not peptides:
        return np.empty(0)
    encoded = _one_hot(peptides)
    count, length, channels = encoded.shape
    windows = sliding_window_view(encoded, _WINDOW, axis=1).swapaxes(-1, -2)
    windows = windows.reshape(count, length - _WINDOW + 1, _WINDOW * channels)
    anchors = np.concatenate((encoded[:, :4], encoded[:, -4:]), axis=1).reshape(count, -1)
    hla = np.eye(_HLA_STATES)[list(_FIXTURE_HLA[allele])].ravel()
    anchor_input = np.column_stack((anchors, np.broadcast_to(hla, (count, hla.size))))
    scores = []
    for member in _fixture_members():
        first = _bidirectional(windows, member.first)
        second = _bidirectional(np.concatenate((windows, first), axis=2), member.second)
        anchor_features = member.anchors[1](np.maximum(0, member.anchors[0](anchor_input)))
        features = np.column_stack((first.mean(axis=1), second.mean(axis=1), np.maximum(0, anchor_features)))
        scores.append(expit(member.attention(features) @ hla + member.bias))
    return np.mean(scores, axis=0)


def synthetic_reply(fasta: Path, allele: str, length: int, *, batch_size: int = 256) -> str:
    """Return pVAC-compatible TSV for synthetic FASTA, using generated weights."""
    if allele not in _FIXTURE_HLA or not _MIN_LENGTH <= length <= _MAX_LENGTH:
        raise ValueError("The synthetic fixture supports its two allele labels and lengths 8–11")
    if batch_size < 1:
        raise ValueError("batch_size must be positive")
    windows, ids = [], set()
    with FastxFile(str(fasta)) as records:
        for record in records:
            if not record.name.isascii() or not record.name.isdecimal() or int(record.name) < 1:
                raise ValueError("Synthetic FASTA IDs must be positive integers")
            number = int(record.name)
            if number in ids:
                raise ValueError("Synthetic FASTA IDs must be unique")
            ids.add(number)
            if not set(record.sequence) <= _RESIDUES.keys():
                raise ValueError("Synthetic FASTA contains an unsupported residue")
            windows.extend((number, start + 1, record.sequence[start:start + length])
                           for start in range(len(record.sequence) - length + 1))

    unique = tuple(dict.fromkeys(peptide for _, _, peptide in windows))
    by_peptide = {}
    for offset in range(0, len(unique), batch_size):
        batch = unique[offset:offset + batch_size]
        by_peptide.update(zip(batch, _fixture_scores(batch, allele), strict=True))
    text = StringIO(newline="")
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(REPLY_COLUMNS)
    writer.writerows((allele, peptide, "", length, f"{by_peptide[peptide]:.12f}", number, start)
                     for number, start, peptide in windows)
    return text.getvalue()
