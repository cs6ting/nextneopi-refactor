"""Join somatic read evidence with copy-number segments and annotate candidate tables."""

import csv
from pathlib import Path

from .scientific_steps import CCF_OUTPUTS
from .variant_tranches import open_vcf


INPUT_HEADER = ("PatientID", "SampleType", "Chr", "pos", "normCnt", "mutCnt", "VAF", "ploidy",
                "cnA", "cnB", "purity", "coding")
CODING = {"stop_gained", "frameshift_variant", "stop_lost", "inframe_insertion", "inframe_deletion",
          "missense_variant", "coding_sequence_variant"}


def _segments(path: Path, sequenza: bool) -> tuple[dict[str, list[tuple[int, int, int, int]]], bool]:
    by_chrom = {}
    has_prefix = False
    with path.open(encoding="utf-8") as source:
        next(source, None)
        for line in source:
            fields = line.rstrip("\r\n").split("\t")
            chrom, start, end = fields[:3]
            major, minor = fields[10:12] if sequenza else fields[3:5]
            has_prefix = chrom.startswith("chr")
            positions = by_chrom.setdefault(chrom, [])
            if major != "NA" and minor != "NA":
                positions.append((int(float(start)), int(float(end)), int(major), int(minor)))
    return by_chrom, has_prefix


def _allele_counts(genotype: dict[str, str], caller: str, alt: str) -> tuple[int, int]:
    if caller in {"mutect", "mutect2"}:
        reference, alternate = (int(depth) for depth in genotype["AD"].split(","))
    elif caller == "varscan":
        reference, alternate = int(genotype["RD"]), int(genotype["AD"])
    elif caller == "strelka2":
        key = alt + "U" if "AU" in genotype else "TIR"
        alternate = int(genotype.get(key, "0").split(",", 1)[0])
        reference = int(genotype["DP"]) - alternate
    else:
        raise ValueError(f"Unsupported CCF evidence caller {caller}")
    return reference, alternate


def write_ccf_input(vcf: Path, sample: str, segments: Path, purity: str, output: Path, *,
                    caller: str = "mutect2", min_vaf: float = 0.01, sequenza: bool = False) -> None:
    copy_numbers, has_prefix = _segments(segments, sequenza)
    with open_vcf(vcf) as source, output.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
        writer.writerow(INPUT_HEADER)
        for line in source:
            if line.startswith("##"):
                continue
            columns = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM\t"):
                sample_column = columns.index(sample)
                continue
            chrom, position, _, _, alt, _, _, info, format_keys = columns[:9]
            chrom_key = chrom if has_prefix else chrom.removeprefix("chr")
            if chrom_key not in copy_numbers:
                continue
            genotype = dict(zip(format_keys.split(":"), columns[sample_column].split(":")))
            vaf = float(genotype["AF"])
            if vaf < min_vaf:
                continue
            reference, alternate = _allele_counts(genotype, caller, alt.split(",", 1)[0])
            consequence = next(value[4:].split(",", 1)[0].split("|")[1]
                               for value in info.split(";") if value.startswith("CSQ="))
            coding = "T" if CODING.intersection(consequence.split("&")) else "F"
            locus = int(position)
            major, minor = next(((a, b) for start, end, a, b in copy_numbers[chrom_key] if start <= locus <= end),
                                (1, 1))
            writer.writerow((sample, "Tumor", chrom, locus, reference, alternate, vaf, major + minor, major, minor,
                             purity, coding))


def attach_ccf(candidates: Path, ccf: Path, output: Path) -> None:
    import pandas as pd

    peptides = pd.read_csv(candidates, sep="\t")
    estimates = pd.read_csv(ccf, sep="\t", usecols=["Chr", "pos", *CCF_OUTPUTS])
    estimates["pos"] -= 1
    result = pd.merge_ordered(peptides, estimates, how="left", left_on=["Chromosome", "Start"],
                              right_on=["Chr", "pos"], fill_method="ffill").drop(columns=["Chr", "pos"])
    result.to_csv(output, sep="\t", index=False)
