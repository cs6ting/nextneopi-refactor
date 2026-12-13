"""Estimate the read-orientation artifact priors consumed by Mutect2 filtering."""

from collections import Counter, defaultdict
from csv import DictReader
from dataclasses import dataclass, field
from io import BytesIO, TextIOWrapper
from itertools import product
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory
from typing import TextIO
from urllib.parse import quote_plus

import numpy as np
from scipy.special import betaln, logsumexp


_BASES = "ACGT"
_CONTEXTS = tuple("".join(bases) for bases in product(_BASES, repeat=3))
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_STATES = (*[f"{side}_{base.lower()}" for side in ("f1r2", "f2r1") for base in _BASES],
           "hom_ref", "germline_het", "somatic_het", "hom_var")
_REV_COMP = [7, 6, 5, 4, 3, 2, 1, 0, 8, 9, 10, 11]
_ALLELE_SHAPES = np.array([(1, 9)] * 8 + [(3, 10_000), (5, 5), (2, 5), (10_000, 3)], dtype=float)
_ORIENTATION_SHAPES = np.array([(100, 1)] * 4 + [(1, 100)] * 4 + [(10, 10)] * 4, dtype=float)
_TABLE_SUFFIXES = (".ref_histogram", ".alt_histogram", ".alt_table")
_MAX_DEPTH = 200


def reverse_complement(context: str) -> str:
    return context.translate(_COMPLEMENT)[::-1]


@dataclass
class ContextCounts:
    reference: Counter = field(default_factory=Counter)
    alternate: Counter = field(default_factory=Counter)
    multiple_alt_reads: int = 0

    def add_alt(self, alt: str, depth: int, alt_count: int, alt_f1r2: int, count: int) -> None:
        self.alternate[(_BASES.index(alt), depth, alt_count, alt_f1r2)] += count


def standardize(context: str, alt: str, alt_count: int, alt_f1r2: int) -> tuple[str, str, int]:
    canonical = reverse_complement(context)
    if canonical < context:
        return canonical, alt.translate(_COMPLEMENT), alt_count - alt_f1r2
    return context, alt, alt_f1r2


def read_histogram(stream: TextIO, depth_limit: int) -> tuple[str, list[str], np.ndarray]:
    sample = None
    for line in stream:
        if line.startswith("# ") and sample is None:
            sample = line[2:].rstrip("\r\n")
        if line.startswith("## HISTOGRAM\t"):
            break
    labels = next(stream, "").rstrip("\r\n").split("\t")
    if not sample or not labels or labels[0] != "depth":
        raise ValueError("Invalid F1R2 histogram header")
    counts = np.zeros((depth_limit, len(labels) - 1), dtype=np.int64)
    for line in stream:
        if not line.strip():
            continue
        depth, *values = line.rstrip("\r\n").split("\t")
        row = int(depth) - 1
        if len(values) != counts.shape[1] or row < 0 or row >= depth_limit:
            raise ValueError("Invalid F1R2 histogram bin or column count")
        counts[row] += [int(value) for value in values]
    return sample, labels[1:], counts


def add_histogram(stream: TextIO, samples: dict, *, reference: bool) -> str:
    sample, labels, counts = read_histogram(stream, _MAX_DEPTH)
    contexts = samples[sample]
    if reference:
        if set(labels) != set(_CONTEXTS):
            raise ValueError("F1R2 reference histogram must include 64 DNA contexts")
        for context, column in zip(labels, counts.T, strict=True):
            output = contexts[min(context, reverse_complement(context))].reference
            output.update({i + 1: int(column[i]) for i in np.flatnonzero(column)})
    else:
        if len(labels) != len(_CONTEXTS) * 6 or len(labels) != len(set(labels)):
            raise ValueError("F1R2 alternate histogram does not contain 384 distinct columns")
        for label, column in zip(labels, counts.T, strict=True):
            context, alt, orientation = label.split("_")
            context, alt, f1r2 = standardize(context, alt, 1, int(orientation == "F1R2"))
            for i in np.flatnonzero(column):
                contexts[context].add_alt(alt, i + 1, 1, f1r2, int(column[i]))
    return sample


def add_alt_table(stream: TextIO, samples: dict) -> str:
    tag = "#<METADATA>SAMPLE="
    sample = next(stream, "").rstrip("\r\n").removeprefix(tag)
    contexts = samples[sample]
    reader = DictReader(stream, delimiter="\t")
    required = {"context", "alt", "ref_count", "alt_count", "alt_f1r2"}
    if not sample or not required.issubset(reader.fieldnames or ()):
        raise ValueError("Invalid F1R2 alternate table header")
    for row in reader:
        alt_count = int(row["alt_count"])
        depth = int(row["ref_count"]) + alt_count
        context, alt, f1r2 = standardize(row["context"], row["alt"], alt_count, int(row["alt_f1r2"]))
        contexts[context].add_alt(alt, depth, alt_count, f1r2, 1)
        contexts[context].multiple_alt_reads += 1
    return sample


def fit_context(context: str, counts: ContextCounts) -> tuple[np.ndarray, int, int]:
    base_index = _BASES.index(context[1])
    uniform = np.full(len(_STATES), 0.1)
    uniform[[base_index, 4 + base_index]] = 0.0
    if not counts.reference or not counts.multiple_alt_reads:
        return uniform, 0, 0

    reference = {(base_index, depth, 0, 0): count for depth, count in counts.reference.items()}
    observations = counts.alternate + Counter(reference)
    alternate, depth, alt_reads, forward = np.array(list(observations)).T[:, :, None]
    weights = np.array(list(observations.values()))

    # Binomial coefficients are independent of the state within an observation.
    alpha, beta = _ALLELE_SHAPES.T
    likelihood = betaln(alt_reads + alpha, depth - alt_reads + beta) - betaln(alpha, beta)
    alpha, beta = _ORIENTATION_SHAPES.T
    likelihood += betaln(forward + alpha, alt_reads - forward + beta) - betaln(alpha, beta)
    chromosomes = np.tile(np.arange(4), 2)
    compatible = (chromosomes == alternate) & (chromosomes != base_index)
    likelihood[:, :8] = np.where(compatible, likelihood[:, :8], -np.inf)

    priors = uniform.copy()
    for _ in range(20):
        with np.errstate(divide="ignore"):
            log_probs = likelihood + np.log(priors)
        posteriors = np.exp(log_probs - logsumexp(log_probs, axis=1, keepdims=True))
        updated = weights @ posteriors + uniform
        updated /= updated.sum()
        difference = np.linalg.norm(updated - priors)
        priors = updated
        if difference <= 1e-4:
            break
    return priors, int(weights.sum()), sum(counts.alternate.values())


def write_orientation_priors(inputs: tuple[Path, ...], output: Path) -> None:
    samples = defaultdict(lambda: defaultdict(ContextCounts))
    reference_files = Counter()
    alternate_files = Counter()
    alternate_tables = set()
    for path in inputs:
        with tarfile.open(path, "r:gz") as archive:
            for member in archive:
                if not member.isfile() or not member.name.endswith(_TABLE_SUFFIXES):
                    continue
                with TextIOWrapper(archive.extractfile(member), encoding="utf-8") as table:
                    if member.name.endswith(".alt_table"):
                        alternate_tables.add(add_alt_table(table, samples))
                    else:
                        is_reference = member.name.endswith(".ref_histogram")
                        sample = add_histogram(table, samples, reference=is_reference)
                        (reference_files if is_reference else alternate_files)[sample] += 1
    if set(reference_files) != alternate_tables or (alternate_files and alternate_files != reference_files):
        raise ValueError("F1R2 archives contain different samples or shard counts across input tables")

    with TemporaryDirectory(prefix=".orientation-", dir=output.parent) as temporary:
        staged = Path(temporary) / output.name
        with tarfile.open(staged, "w:gz") as archive:
            for sample in sorted(samples):
                rows = []
                for context in _CONTEXTS:
                    reverse = reverse_complement(context)
                    if context < reverse:
                        values, total, alt = fit_context(context, samples[sample][context])
                        rows.append((context, reverse, *values, total, alt))
                        rows.append((reverse, context, *values[_REV_COMP], total, alt))
                header = ("context", "rev_comp", *_STATES, "num_examples", "num_alt_examples")
                text = f"#<METADATA>SAMPLE={sample}\n" + "\t".join(header) + "\n"
                text += "".join("\t".join(map(str, row)) + "\n" for row in sorted(rows))
                packed = text.encode("utf-8")
                member = tarfile.TarInfo(quote_plus(sample, safe="") + ".orientation_priors")
                member.size = len(packed)
                archive.addfile(member, BytesIO(packed))
        staged.replace(output)
