"""Inference for the published GATK 4.6.1 read-tensor checkpoint."""

from pathlib import Path

import numpy as np


def load_read_model(weights: Path, *, device: str = "cpu"):
    """Load an array-only export of the published weights into the native network."""
    import torch
    from torch import nn

    class ReadClassifier(nn.Module):
        def __init__(self):
            super().__init__()
            layers = []
            channels = 15
            for outputs, kernel, pool in ((64, (25, 1), False), (48, (1, 25), False),
                                          (32, (25, 1), True), (24, (1, 25), True)):
                layers.extend((nn.Conv2d(channels, outputs, kernel), nn.ReLU(), nn.Identity()))
                if pool:
                    layers.append(nn.MaxPool2d((3, 1), stride=(3, 1)))
                channels = outputs
            self.conv = nn.Sequential(*layers)
            self.dense_1 = nn.Sequential(nn.BatchNorm1d(7, eps=0.001), nn.Linear(7, 64), nn.ReLU())
            self.dense_2 = nn.Sequential(nn.Linear(15_424, 24), nn.ReLU(), nn.Identity(), nn.Linear(24, 4))

        def forward(self, reads, annotations):
            image = self.conv(reads.permute(0, 3, 1, 2))
            image = image.permute(0, 2, 3, 1).flatten(1)
            return self.dense_2(torch.cat((image, self.dense_1(annotations)), dim=1))

    model = ReadClassifier()
    with np.load(weights, allow_pickle=False) as parameters:
        model.load_state_dict({name: torch.from_numpy(parameters[name]) for name in parameters.files})
    return model.eval().to(device)


def score_read_batch(model, reads: np.ndarray, annotations: np.ndarray, variant_types: np.ndarray) -> np.ndarray:
    """Return the read-tensor log odds for SNVs, indels, or mixed records."""
    import torch

    device = next(model.parameters()).device
    with torch.inference_mode():
        logits = model(torch.as_tensor(reads, device=device), torch.as_tensor(annotations, device=device))
        probs = torch.softmax(logits, dim=1)
        epsilon = 1e-7
        snv = torch.log(epsilon + probs[:, 2] / (probs[:, 0] + epsilon))
        indel = torch.log(epsilon + probs[:, 3] / (probs[:, 1] + epsilon))
        kind = torch.as_tensor(variant_types, device=device)
        odds = torch.where(kind == 0, snv, torch.where(kind == 1, indel, torch.maximum(snv, indel)))
        return odds.cpu().numpy()
