"""Frozen BigMHC_IM 1.0 checkpoint replay for the BC009-TIS study.

This research adapter was written on 2026-12-07 for the lab's noncommercial
comparison. The model and its assets remain subject to the BigMHC Academic
License, copyright 2023 Benjamin Alexander Albert [Karchin Lab]. The adapter
reads the configured model resources and accepts FASTA fragments derived from
the archived BC009 tumor and matched wild-type sequences.
"""

import csv
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from os import environ
from pathlib import Path

from pysam import FastxFile
import torch
import torch.nn.functional as F

from .bigmhc_assets import asset_files, member_files, member_roots


_RESIDUES = b"ACDEFGHIKLMNPQRSTVWY"
_WIDTH = len(_RESIDUES)
_TILE = 8
_BC009_REFERENCE_DIGEST = "bb72f13a20e07abd1b05d3cd0cddebbe36e5f9ff9cbf625b52d12729417c5920"
_COLUMNS = ("allele", "peptide", "tgt", "len", "BigMHC_IM", "seq_num", "start")


@lru_cache(maxsize=6)
def _allele_tensor(root, allele):
    if not allele.startswith("HLA-"):
        raise ValueError("A human HLA allele is required")
    with (root / "data/pseudoseqs.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        columns = next(reader)
        try:
            record = next(item for item in reader if item[0] == allele)
        except StopIteration:
            raise ValueError("BC009 HLA type is missing from the released encoding table") from None
    if len(columns) != 415 or len(record) != 415 or set(record[1:]) - {"0", "1"}:
        raise ValueError("Invalid BC009 allele encoding in the image")
    return torch.tensor([int(value) for value in record[1:]], dtype=torch.float32)


def _encoded_job(peptides, hla):
    alphabet = {residue: i for i, residue in enumerate(_RESIDUES)}
    codes = torch.tensor([[alphabet.get(c, _WIDTH) for c in peptide.upper().encode("ascii")] for peptide in peptides])
    one_hot = F.one_hot(codes, num_classes=_WIDTH + 1)[..., :_WIDTH].to(torch.float32)
    return hla.expand(len(peptides), -1), one_hot.flatten(1)


@lru_cache(maxsize=1)
def _bc009_source_sequences(reference_fasta):
    content = reference_fasta.read_bytes()
    if sha256(content).hexdigest() != _BC009_REFERENCE_DIGEST:
        raise ValueError("BC009 reference FASTA differs from the archived source")
    return tuple("".join(record.splitlines()[1:]).upper() for record in content.decode("ascii").split(">")[1:])


def _windows_from_bc009(fasta, length, reference_fasta):
    if length not in range(8, 16):
        raise ValueError("BigMHC_IM 1.0 supports peptide lengths 8–15")
    source_sequences = _bc009_source_sequences(reference_fasta)
    rows = []
    numbers = set()
    with FastxFile(str(fasta)) as records:
        for record in records:
            if not record.name.isascii() or not record.name.isdecimal():
                raise ValueError("Expected positive numeric pVAC FASTA identifiers")
            number = int(record.name)
            if number < 1 or number in numbers:
                raise ValueError("Expected unique positive pVAC FASTA identifiers")
            numbers.add(number)
            sequence = record.sequence.upper()
            if not sequence or not any(sequence in source for source in source_sequences):
                raise ValueError("FASTA sequence has no match in the BC009 tumor study archive")
            rows.extend((number, start + 1, sequence[start:start + length])
                        for start in range(len(sequence) - length + 1))
    return rows


def _checkpoint(member, device):
    base, im = member_files(member)
    tensors = {name: torch.load(path, map_location=device, weights_only=True) for name, path in (base | im).items()}
    if not all(isinstance(tensor, torch.Tensor) and tensor.dtype == torch.float32 for tensor in tensors.values()):
        raise ValueError('Unexpected BigMHC tensor type')
    return tensors


@dataclass
class _Member:
    attention: tuple
    recurrence: tuple
    layers: dict

    @classmethod
    def load(cls, path, device):
        tensors = _checkpoint(path, device)
        attention, recurrence = [], []
        for index in range(2):
            prefix = f'lstm.cells.{index}.'
            width = tensors[prefix + 'att.in_proj_weight'].shape[1]
            hidden = tensors[prefix + 'lstm.weight_hh_l0'].shape[1]
            query = torch.nn.MultiheadAttention(width, 1, batch_first=True, device='meta').eval()
            cell = torch.nn.LSTM(width, hidden, bidirectional=True, batch_first=True, device='meta').eval()
            for role, layer in (('att', query), ('lstm', cell)):
                group = prefix + role + '.'
                subset = {name.removeprefix(group): value for name, value in tensors.items() if name.startswith(group)}
                layer.load_state_dict(subset, strict=True, assign=True)
                for name in subset:
                    tensors.pop(group + name)
            attention.append(query)
            recurrence.append(cell)
        return cls(tuple(attention), tuple(recurrence), tensors)

    def _linear(self, name, features):
        return F.linear(features, self.layers[name + '.weight'], self.layers[name + '.bias'])

    def _expand(self, prefix, features):
        for i in range(2):
            projection = self._linear(f'{prefix}.denseLayers.{i}.linear', features)
            features = torch.cat((features, projection.tanh()), dim=-1)
        return features

    def score(self, hla, present, windows):
        first, second = self.attention
        current, _ = first(windows, windows, windows, need_weights=False)
        recurrent, _ = self.recurrence[0](current)
        augmented = torch.cat((windows, recurrent), dim=-1)
        current, _ = second(augmented, augmented, augmented, need_weights=False)
        recurrent, _ = self.recurrence[1](current)
        anchor_latent = self._expand('anchorBlock.denseBlock', present)
        combined = torch.cat((anchor_latent, recurrent[:, -1, :]), dim=-1)
        projected = self._linear('condenser.att', self._expand('condenser.preAttentionDenseBlock', combined))
        weighted = projected * self.layers['condenser.out.weight']
        selected = weighted.masked_select(hla.bool()).view(hla.shape[0], -1)
        return (selected.sum(dim=1) + self.layers['condenser.out.bias']).sigmoid()


@lru_cache(maxsize=1)
def _native_members(root, device='cpu'):
    return tuple(_Member.load(path, device) for path in member_roots(root))


def _forward_native(members, hla, peptides):
    terminal = 4 * _WIDTH
    anchors = torch.cat((hla, peptides[:, :terminal], peptides[:, -terminal:]), dim=1)
    tiles = peptides.unfold(1, _TILE * _WIDTH, _WIDTH)
    windows = torch.cat((tiles, hla[:, None, :].expand(-1, tiles.shape[1], -1)), dim=2)
    return torch.stack([member.score(hla, anchors, windows) for member in members]).mean(dim=0)


def _predict_batches(members, hla, peptides, batch_size):
    with torch.inference_mode():
        return torch.cat([_forward_native(members, hla[start:start + batch_size], peptides[start:start + batch_size])
                          for start in range(0, len(peptides), batch_size)])


def reply(root: Path, fasta: Path, allele: str, length: int, *, reference_fasta: Path | None = None) -> str:
    """Rescore a BC009 FASTA partition, preserving the pVACtools 5.3.0 fields."""
    reference = reference_fasta or environ.get("NEXTNEOPI_BIGMHC_CASE_FASTA")
    if not reference:
        raise ValueError("Provide the BC009 study FASTA via reference_fasta or NEXTNEOPI_BIGMHC_CASE_FASTA")
    rows = _windows_from_bc009(fasta, length, Path(reference).resolve())
    root = root.resolve()
    asset_files(root)
    allele_features = _allele_tensor(root, allele)
    text = StringIO(newline="")
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(_COLUMNS)
    if rows:
        keys = tuple(sorted({peptide for _, _, peptide in rows}))
        hla, peptides = _encoded_job(keys, allele_features)
        values = _predict_batches(_native_members(root), hla, peptides, 256).numpy()
        scores = dict(zip(keys, values, strict=True))
        writer.writerows((allele, peptide, "", length, str(scores[peptide]), number, start)
                         for number, start, peptide in rows)
    return text.getvalue()
