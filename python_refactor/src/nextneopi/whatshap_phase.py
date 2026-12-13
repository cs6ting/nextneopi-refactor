"""Phase a NeoDisc caller-merged VCF using diploid BAM evidence and weighted MEC."""

from argparse import ArgumentParser
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from multiprocessing import get_context
from pathlib import Path
from time import perf_counter
import logging
import re
import shlex
import sys

from .variant_tranches import open_vcf
from .vcf_shards import publish_vcf
from .whatshap_evidence import bam_evidence, heterozygous_variants
from .whatshap_format import format_whatshap_vcf
from .whatshap_mec import PhasedAllele, solve_mec
from .whatshap_selection import ordered_fragments, select_fragment_indices


LOGGER = logging.getLogger(__name__)
PASS_HEADER = '##FILTER=<ID=PASS,Description="All filters passed">'
AD_HEADER = '##FORMAT=<ID=AD,Number=.,Type=Integer,Description="Observed allele depths">'
HP_HEADER = '##FORMAT=<ID=HP,Number=.,Type=String,Description="Phasing haplotype identifier">'


def _vcf_layout(source: Path) -> tuple[list[str], str, list[str]]:
    header = []
    with open_vcf(source) as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                columns = line
                break
            if not line.startswith("##"):
                raise ValueError(f"Missing VCF column header in {source}")
            header.append(line.rstrip("\n"))
        else:
            raise ValueError(f"Missing VCF column header in {source}")
        contigs = list(dict.fromkeys(line.partition("\t")[0] for line in stream))
    return header, columns, contigs


def _header_lines(header: list[str], contigs: Sequence[str], command: str | None) -> list[str]:
    output = [line for line in header if not (
        line.startswith(("##phasing=", "##FORMAT=<ID=HP,"))
        or (line.startswith("##FORMAT=<ID=AD,") and not line.startswith("##FORMAT=<ID=AD,Number=.,"))
    )]
    if not any(line.startswith("##FILTER=<ID=PASS,") for line in output):
        output.insert(1, PASS_HEADER)
    known = {match[1] for line in output if (match := re.match(r"##contig=<ID=([^,>]+)", line))}
    output.extend(f"##contig=<ID={chromosome}>" for chromosome in contigs if chromosome not in known)
    if not any(line.startswith("##FORMAT=<ID=AD,") for line in output):
        output.append(AD_HEADER)
    if command is not None:
        sanitized = command.replace('"', "").replace("\n", " ").replace("\r", " ")
        output.append(f'##commandline="{sanitized}"')
    output.append(HP_HEADER)
    return output


def _phase_chromosome(chromosome: str, *, source: Path, paths: Sequence[Path], reference: Path,
                      samples: Sequence[str], window_gap: int) -> dict[str, dict[int, PhasedAllele]]:
    candidates = heterozygous_variants(source, chromosome, samples)
    result = {}
    for sample, sites in candidates.items():
        start = perf_counter()
        fragments = bam_evidence(paths, reference, chromosome, sites, sample, window_gap=window_gap)
        informative = ordered_fragments(read for read in fragments if len(read.alleles) >= 2)
        after_evidence = perf_counter()
        selected = select_fragment_indices(informative)
        after_selection = perf_counter()
        score, phases = solve_mec([read for index, read in enumerate(informative) if index in selected])
        elapsed_mec = perf_counter() - after_selection
        result[sample] = phases
        LOGGER.info(
            "%s\t%s\t%d sites\t%d fragments\t%d informative\t%d selected\t%d phased\t%d MEC"
            "\t%.3f evidence seconds\t%.3f selection seconds\t%.3f MEC seconds",
            chromosome, sample, len(sites), len(fragments), len(informative), len(selected), len(phases),
            score, after_evidence - start, after_selection - after_evidence, elapsed_mec,
        )
    return result


def _configure_logging(level: int) -> None:
    logging.basicConfig(level=level, format="%(message)s")


def _write_rows(source: Path, target, samples: Sequence[str], phases: dict) -> None:
    with open_vcf(source) as stream:
        for line in stream:
            if not line.startswith("#"):
                break
        else:
            return
        previous = None
        while line:
            fields = line.rstrip("\n").split("\t")
            chromosome, position = fields[0], int(fields[1]) - 1
            locus = chromosome, position
            phase_maps = phases.get(chromosome)
            if phase_maps and locus != previous and fields[4] != "." and "," not in fields[4]:
                values = [phase_maps[sample].get(position) for sample in samples]
                if any(value is not None for value in values):
                    if "HP" in fields[8].split(":"):
                        raise ValueError("NeoDisc phasing input must be an unphased caller-merged VCF")
                    fields[8] += ":HP"
                    for i, value in enumerate(values, 9):
                        haplotypes = ""
                        if value is not None:
                            first = value.haplotype_zero + 1
                            block = value.block + 1
                            haplotypes = f"{block}-{first},{block}-{3 - first}"
                        fields[i] += ":" + haplotypes
                    line = "\t".join(fields) + "\n"
                    previous = locus
            target.write(line)
            line = stream.readline()


def phase_whatshap_vcf(source: Path, paths: Sequence[Path], reference: Path, output: Path, *,
                       chromosomes: Sequence[str] = (), workers: int = 1, window_gap: int = 16_384,
                       command: str | None = None, final_samples: tuple[str, str] | None = None,
                       minimum_callers: int = 2) -> None:
    """Phase independent diploid samples and optionally write a final VCF without panel mutations.

    When provided, final_samples gives the germline sample followed by the tumor sample.
    """
    if workers < 1:
        raise ValueError("Phasing workers must be positive")
    header, columns, observed = _vcf_layout(source)
    samples = columns.rstrip("\n").split("\t")[9:]
    if not samples:
        raise ValueError("Phasing input requires one or more VCF samples")
    if final_samples is not None:
        if len(samples) != 2 or set(samples) != set(final_samples):
            raise ValueError("Final VCF requires the germline and tumor samples named in the input VCF")
        if minimum_callers < 1:
            raise ValueError("Minimum caller support must be positive")
    if unknown := set(chromosomes).difference(observed):
        raise ValueError(f"Chromosomes are missing from the input VCF: {', '.join(sorted(unknown))}")
    todo = [chromosome for chromosome in observed if not chromosomes or chromosome in chromosomes]
    phase = partial(_phase_chromosome, source=source, paths=paths, reference=reference, samples=samples,
                    window_gap=window_gap)
    if workers == 1:
        results = dict(zip(todo, map(phase, todo), strict=True))
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"),
                                 initializer=_configure_logging, initargs=(logging.getLogger().getEffectiveLevel(),)) as pool:
            results = dict(zip(todo, pool.map(phase, todo), strict=True))
    output.parent.mkdir(parents=True, exist_ok=True)
    with publish_vcf(output) as plain:
        phased = plain if final_samples is None else plain.with_name("phased.vcf")
        with phased.open("w", encoding="utf-8") as target:
            target.write("\n".join(_header_lines(header, observed, command)) + "\n")
            target.write(columns)
            _write_rows(source, target, samples, results)
        if final_samples is not None:
            germline, tumor = final_samples
            format_whatshap_vcf(phased, plain, germline=germline, tumor=tumor, minimum_callers=minimum_callers)


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--chromosome", action="append", default=[])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--window-gap", type=int, default=16_384)
    parser.add_argument("--germline", help="germline sample name for a filtered NeoDisc final VCF")
    parser.add_argument("--tumor", help="tumor sample name for a filtered NeoDisc final VCF")
    parser.add_argument("--minimum-callers", type=int, help="minimum caller support for the final VCF (default 2)")
    parser.add_argument("bams", nargs="+", type=Path)
    args = parser.parse_args()
    if (args.germline is None) != (args.tumor is None):
        parser.error("--germline and --tumor must be given together")
    if args.germline is None and args.minimum_callers is not None:
        parser.error("--minimum-callers requires --germline and --tumor")
    final_samples = None if args.germline is None else (args.germline, args.tumor)
    _configure_logging(logging.INFO)
    phase_whatshap_vcf(args.input, args.bams, args.reference, args.output, chromosomes=args.chromosome,
                      workers=args.workers, window_gap=args.window_gap,
                      command=shlex.join(["nextneopi.whatshap_phase", *sys.argv[1:]]), final_samples=final_samples,
                      minimum_callers=2 if args.minimum_callers is None else args.minimum_callers)


if __name__ == "__main__":
    main()
