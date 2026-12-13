"""Score germline VCF records from indexed read evidence and published weights."""

from argparse import ArgumentParser
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from pysam import AlignmentFile, FastaFile, VariantFile, tabix_index

from .nvscore_model import load_read_model, score_read_batch
from .nvscore_reads import FEATURES, READS, WINDOW, ReadTensorEncoder, variant_annotations


_SCORE_DESCRIPTION = ("Log odds of being a true variant versus                     "
                      "being false under the trained Convolutional Neural Network")


def score_variants(bam: Path, reference: Path, raw: Path, output: Path, weights: Path, *,
                   batch_size: int = 128, device: str = "cpu") -> None:
    if batch_size < 1:
        raise ValueError("NVScoreVariants batch size must be positive")
    model = load_read_model(weights, device=device)
    output.parent.mkdir(parents=True, exist_ok=True)
    with (TemporaryDirectory(prefix=".nvscore-", dir=output.parent) as temporary,
          VariantFile(raw) as records, FastaFile(reference) as fasta,
          AlignmentFile(bam, require_index=True) as alignments):
        staged = Path(temporary) / output.name
        records.header.info.add("CNN_2D", 1, "Float", _SCORE_DESCRIPTION)
        encoder = ReadTensorEncoder(alignments, fasta)
        with VariantFile(staged, "wz", header=records.header) as target:
            while batch := list(islice(records, batch_size)):
                tensors = np.empty((len(batch), READS, WINDOW, FEATURES), dtype=np.float32)
                annotations, kinds = [], []
                for i, record in enumerate(batch):
                    tensors[i] = encoder(record)
                    features, kind = variant_annotations(record)
                    annotations.append(features)
                    kinds.append(kind)
                scores = score_read_batch(model, tensors, np.stack(annotations), np.asarray(kinds, dtype=np.int64))
                for record, score in zip(batch, scores, strict=True):
                    record.info["CNN_2D"] = float(f"{score:.3f}")
                    target.write(record)
        index = Path(str(staged) + ".tbi")
        tabix_index(str(staged), preset="vcf", force=True)
        staged.replace(output)
        index.replace(Path(str(output) + ".tbi"))


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    for filename in ("bam", "reference", "raw", "output", "weights"):
        parser.add_argument(filename, type=Path)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    import torch

    torch.set_num_threads(args.threads)
    score_variants(args.bam, args.reference, args.raw, args.output, args.weights,
                   batch_size=args.batch_size, device=args.device)


if __name__ == "__main__":
    main()
