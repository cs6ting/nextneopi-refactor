"""Prepare ASCAT B-allele frequencies and LogR from matched base-count tables."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from multiprocessing import get_context
from pathlib import Path
import time

import numpy as np
import pandas as pd

from .allele_count import write_allele_counts
from .task_graph import write_status

CHROMOSOMES = tuple(map(str, range(1, 23))) + ("X",)
BASE_COUNTS = ("Count_A", "Count_C", "Count_G", "Count_T")
NON_PSEUDOAUTOSOMAL_X = {"hg19": (2699521, 154931043), "hg38": (2781480, 155701382), "CHM13": (2394411, 153925834)}


def r_uniform_bits(seed: int, size: int) -> np.ndarray:
    """Generate the 32-bit words used by R's seeded Mersenne Twister."""
    for _ in range(50):
        seed = (69069 * seed + 1) & 0xffffffff
    # R uses the first seed slot for the index and the remaining 624 as MT state.
    seed = (69069 * seed + 1) & 0xffffffff
    key = np.empty(624, dtype=np.uint32)
    for index in range(len(key)):
        seed = (69069 * seed + 1) & 0xffffffff
        key[index] = seed
    generator = np.random.MT19937()
    generator.state = {"bit_generator": "MT19937", "state": {"key": key, "pos": 624}}
    return generator.random_raw(size)


def r_uniform_half(seed: int, size: int) -> np.ndarray:
    """Recreate the allele-swap mask from R's seeded uniform distribution."""
    return r_uniform_bits(seed, size) > 2**31


@dataclass(slots=True)
class _Chromosome:
    name: str
    positions: np.ndarray
    normal_reference: np.ndarray
    normal_alternate: np.ndarray
    tumor_reference: np.ndarray
    tumor_alternate: np.ndarray


def _counts(path: Path, minimum: int, suffix: str) -> pd.DataFrame:
    columns = ["POS", *BASE_COUNTS, "Good_depth"]
    counts = pd.read_csv(path, sep="\t", usecols=columns)
    return counts.loc[counts["Good_depth"] >= minimum, columns[:-1]].rename(
        columns={"POS": "position", **{column: column + suffix for column in BASE_COUNTS}}
    )


def _chromosome(chrom: str, tumor_prefix: Path, normal_prefix: Path, alleles_prefix: Path, minimum: int) -> _Chromosome:
    normal = _counts(Path(f"{normal_prefix}{chrom}.txt"), minimum, "_normal")
    tumor = _counts(Path(f"{tumor_prefix}{chrom}.txt"), 1, "_tumor")
    alleles = pd.read_csv(f"{alleles_prefix}{chrom}.txt", sep="\t", usecols=["position", "a0", "a1"])
    alleles = alleles.dropna().drop_duplicates("position", keep="first")
    joined = alleles.merge(tumor, on="position", validate="one_to_one").merge(normal, on="position", validate="one_to_one")
    positions = joined["position"].to_numpy()
    normal = joined[[column + "_normal" for column in BASE_COUNTS]].to_numpy()
    tumor = joined[[column + "_tumor" for column in BASE_COUNTS]].to_numpy()
    ref, alt = joined[["a0", "a1"]].to_numpy(dtype=np.intp).T - 1
    if np.any((ref < 0) | (ref > 3) | (alt < 0) | (alt > 3)):
        raise ValueError(f"Invalid allele index in ASCAT reference chromosome {chrom}")
    row = np.arange(len(joined))
    normal_ref, normal_alt = normal[row, ref], normal[row, alt]
    tumor_ref, tumor_alt = tumor[row, ref], tumor[row, alt]
    keep = (normal_ref + normal_alt >= minimum) & (tumor_ref + tumor_alt >= 1)
    return _Chromosome(chrom, positions[keep], normal_ref[keep], normal_alt[keep], tumor_ref[keep], tumor_alt[keep])


def write_ascat_signals(tumor_prefix: Path, normal_prefix: Path, alleles_prefix: Path, output: Path,
                        tumor_name: str, normal_name: str, *, seed: int, sex: str,
                        genome: str = "hg38", minimum: int = 10, chromosomes: tuple[str, ...] = CHROMOSOMES) -> None:
    """Write the paired ASCAT raw and randomized BAF tables and normalized LogR."""
    if minimum < 1 or sex not in {"XX", "XY"} or genome not in NON_PSEUDOAUTOSOMAL_X:
        raise ValueError("ASCAT requires a positive depth, XX or XY, and a supported genome")
    data = [_chromosome(chrom, tumor_prefix, normal_prefix, alleles_prefix, minimum) for chrom in chromosomes]
    ratios = [(d.tumor_reference + d.tumor_alternate) / (d.normal_reference + d.normal_alternate) for d in data]
    if not any(len(ratio) for ratio in ratios):
        raise ValueError("No shared ASCAT loci pass the depth threshold")
    mean = float(np.mean(np.concatenate(ratios), dtype=np.longdouble))
    selector = r_uniform_half(seed, sum(len(d.positions) for d in data))
    used = 0
    left, right = NON_PSEUDOAUTOSOMAL_X[genome]
    names = [f"{name}_{field}.txt" for name in (tumor_name, normal_name) for field in ("BAF_rawBAF", "BAF", "LogR")]
    output.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        files = [stack.enter_context((output / name).open("w", encoding="utf-8")) for name in names]
        for file in files:
            file.write(f"\tChromosome\tPosition\t{tumor_name}\n")
        for d, ratio in zip(data, ratios, strict=True):
            row_selector = selector[used:used + len(d.positions)]
            used += len(d.positions)
            tumor_total = d.tumor_reference + d.tumor_alternate
            normal_total = d.normal_reference + d.normal_alternate
            log_ratio = np.log2(ratio / mean)
            if sex == "XY" and d.name == "X":
                log_ratio[(d.positions >= left) & (d.positions <= right)] -= 1
            values = (d.tumor_alternate / tumor_total,
                      np.where(row_selector, d.tumor_alternate, d.tumor_reference) / tumor_total,
                      log_ratio,
                      d.normal_alternate / normal_total,
                      np.where(row_selector, d.normal_alternate, d.normal_reference) / normal_total,
                      np.zeros(len(d.positions)))
            for file, signal in zip(files, values, strict=True):
                file.writelines(f"{d.name}_{pos}\t{d.name}\t{pos}\t{value:.15g}\n"
                                for pos, value in zip(d.positions, signal, strict=True))


def count_and_write_signals(tumor: Path, normal: Path, loci_prefix: Path, alleles_prefix: Path, output: Path,
                            case: str, *, sex: str, threads: int, seed: int | None = None) -> None:
    output.mkdir(parents=True, exist_ok=True)
    names = f"{case}_tumor", f"{case}_normal"
    prefixes = tuple(output / (name + "_alleleFrequencies_chr") for name in names)
    with ProcessPoolExecutor(max_workers=threads, mp_context=get_context("spawn")) as pool:
        jobs = [pool.submit(write_allele_counts, bam, Path(f"{loci_prefix}{chrom}.txt"),
                            Path(f"{prefix}{chrom}.txt"))
                for bam, prefix in zip((tumor, normal), prefixes, strict=True) for chrom in CHROMOSOMES]
        for job in jobs:
            job.result()
    seed = seed if seed is not None else int(time.time())
    write_ascat_signals(*prefixes, alleles_prefix, output, *names, seed=seed, sex=sex)
    write_status(output / "signal-preparation.json", {"seed": seed})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tumor", type=Path, required=True)
    parser.add_argument("--normal", type=Path, required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--loci-prefix", type=Path, required=True)
    parser.add_argument("--alleles-prefix", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gender", choices=("XX", "XY"), required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    count_and_write_signals(args.tumor, args.normal, args.loci_prefix, args.alleles_prefix, args.output,
                            args.case, sex=args.gender, threads=args.threads, seed=args.seed)


if __name__ == "__main__":
    main()
