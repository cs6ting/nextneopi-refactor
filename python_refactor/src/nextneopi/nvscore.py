"""Score germline VCF records from indexed read evidence and published weights."""

from argparse import ArgumentParser
from contextlib import ExitStack
from functools import partial
from itertools import islice
import logging
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from pysam import AlignmentFile, FastaFile, VariantFile, tabix_index

from .nvscore_model import load_read_model, score_read_batch
from .nvscore_reads import FEATURES, READS, WINDOW, ReadTensorEncoder, variant_annotations


_SCORE_DESCRIPTION = ("Log odds of being a true variant versus                     "
                      "being false under the trained Convolutional Neural Network")


def score_variants(bam: Path, reference: Path, raw: Path, output: Path, weights: Path, *,
                   batch_size: int = 128, device: str = "cpu", scorer=None) -> None:
    if batch_size < 1:
        raise ValueError("NVScoreVariants batch size must be positive")
    if scorer is None:
        scorer = partial(score_read_batch, load_read_model(weights, device=device))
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
                scores = scorer(tensors, np.stack(annotations), np.asarray(kinds, dtype=np.int64))
                for record, score in zip(batch, scores, strict=True):
                    record.info["CNN_2D"] = float(f"{score:.3f}")
                    target.write(record)
        index = Path(str(staged) + ".tbi")
        tabix_index(str(staged), preset="vcf", force=True)
        staged.replace(output)
        index.replace(Path(str(output) + ".tbi"))


def score_group(bam, reference, weights, jobs, *, batch_size, device):
    """Reuse one model within a worker. Encoder and sampling state reset per shard."""
    with ExitStack() as stack:
        model = load_read_model(weights, device="cpu" if device == "cuda-fp32" else device)
        scorer = partial(score_read_batch, model)
        if device == "cuda-fp32":
            from .nvscore_gpu import BackendError, GuardedModel

            try:
                gpu = stack.enter_context(GuardedModel(model))
            except (BackendError, OSError, ImportError) as exc:
                logging.warning("GPU initialization unavailable, falling back to CPU: %s", exc)
            else:
                print("NVScore FP32 convolution enabled", file=sys.stderr, flush=True)
                scorer = gpu.score
        for raw, output in jobs:
            score_variants(bam, reference, raw, output, weights, batch_size=batch_size, scorer=scorer)


def _validate_shard_outputs(bam, reference, weights, jobs):
    """Reject aliases of all inputs, sidecars and other destinations before writing."""
    def identities(path):
        yield path.resolve()
        if path.exists():
            meta = path.stat()
            yield meta.st_dev, meta.st_ino

    sources = {bam, reference, weights}
    for path, suffixes in [(bam, (".bai", ".csi", ".crai")), (reference, (".fai", ".gzi", ".dict")),
                           *((src, (".tbi", ".csi")) for src, _ in jobs)]:
        for base in (path, path.resolve()):
            sources.add(base)
            for suffix in suffixes:
                sources.add(Path(str(base) + suffix))
                if path == bam or suffix == ".dict":
                    sources.add(base.with_suffix(suffix))
    seen = {item for path in sources for item in identities(path)}
    for _, dest in jobs:
        for path in (dest, Path(str(dest) + ".tbi")):
            keys = set(identities(path))
            if seen.intersection(keys):
                raise ValueError("NVScore shard outputs must be distinct and cannot overwrite inputs or indexes")
            seen.update(keys)


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    for filename in ("bam", "reference", "raw", "output", "weights"):
        parser.add_argument(filename, type=Path)
    parser.add_argument("--shard", type=Path, nargs=2, action="append", default=[], metavar=("INPUT", "OUTPUT"),
                        help="Additional independent VCF shard and output for the same model")
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    if args.device == "cuda-fp32" and (args.threads != 16 or args.batch_size != 128):
        parser.error("cuda-fp32 requires the release configuration: 16 CPU threads and batches of 128")
    jobs = [(args.raw, args.output), *args.shard]
    try:
        _validate_shard_outputs(args.bam, args.reference, args.weights, jobs)
    except ValueError as exc:
        parser.error(str(exc))
    import torch

    torch.set_num_threads(args.threads)
    score_group(args.bam, args.reference, args.weights, jobs, batch_size=args.batch_size, device=args.device)


if __name__ == "__main__":
    main()
