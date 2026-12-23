"""Python implementations of the pinned nextNEOpi CCF, SAM and report rules."""

import argparse
import csv
import math
from pathlib import Path
import sys


CCF_INPUTS = ("Chr", "pos", "normCnt", "mutCnt", "cnA", "cnB", "purity")
CCF_OUTPUTS = ("CCF", "CCF.05", "CCF.95", "pSubclonal", "pClonal")
CANONICAL_CHROMS = {str(chrom) for chrom in range(1, 23)} | {"X", "Y"}
REPORT_COLUMNS = (
    "SampleID", "TMB", "TMB_clonal", "TMB_coding", "TMB_clonal_coding", "variants_total", "variants_coding",
    "coverage_genome", "coverage_coding", "CSiN_MHC_I", "CSiN_MHC_II", "CSiN_combined",
)


def estimate_ccf(normal: int, mutant: int, copy_number: float, purity: float) -> tuple[float, ...]:
    from scipy.stats import binom

    denominator = 2 * (1 - purity) + purity * copy_number
    if min(normal, mutant) < 0 or not 0 <= purity <= 1 or copy_number < 0:
        raise ValueError("Invalid counts, purity or copy number for CCF")
    fractions = [i / 100 for i in range(1, 101)]
    expected = [min(purity * fraction / denominator, 1.0) if denominator else 1.0 for fraction in fractions]
    likelihoods = binom.pmf(mutant, normal + mutant, expected).tolist()
    # CCF.R gives the final grid point weight 1 when a likelihood is zero.
    if min(likelihoods) == 0:
        likelihoods[-1] = 1.0
    total = math.fsum(likelihoods)
    posterior = [value / total for value in likelihoods]
    cumulative = 0.0
    for threshold in sorted(posterior, reverse=True):
        cumulative += threshold
        if cumulative >= 0.95:
            break
    credible = [fraction for fraction, probability in zip(fractions, posterior) if probability >= threshold]
    best = max(range(len(posterior)), key=posterior.__getitem__)
    return fractions[best], credible[0], credible[-1], math.fsum(posterior[:90]), math.fsum(posterior[90:])


def ccf_table(source: Path, output: Path) -> None:
    with source.open(newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames is None or not set(CCF_INPUTS) <= set(rows.fieldnames):
            raise ValueError(f"{source}: missing CCF input columns")
        with output.open("w", newline="") as destination:
            writer = csv.writer(destination, delimiter="\t", lineterminator="\n")
            writer.writerow([*rows.fieldnames, *CCF_OUTPUTS])
            for row in rows:
                chromosome = row["Chr"].removeprefix("chr").removeprefix("Chr")
                if chromosome not in CANONICAL_CHROMS:
                    continue
                values = [row[key] for key in CCF_INPUTS[2:]]
                if any(value in (None, "", "NA") for value in values):
                    result = ["NA"] * len(CCF_OUTPUTS)
                else:
                    normal, mutant, a, b, purity = map(float, values)
                    if not all(math.isfinite(value) for value in (normal, mutant, a, b, purity)):
                        raise ValueError(f"{source}:{rows.line_num}: non-finite CCF input")
                    if not normal.is_integer() or not mutant.is_integer():
                        raise ValueError(f"{source}:{rows.line_num}: read counts must be integers")
                    result = [format(value, ".15g") for value in estimate_ccf(int(normal), int(mutant), a + b, purity)]
                row["Chr"] = "chr" + chromosome
                if (coding := row.get("coding")) in {"T", "F"}:
                    row["coding"] = "TRUE" if coding == "T" else "FALSE"
                writer.writerow([*(row[key] for key in rows.fieldnames), *result])


def xs_strand(flag: int, position: int, matching_mate: int) -> str | None:
    mate = (bool(flag & 0x40) + 2 * bool(flag & 0x80)) if flag & 1 else 1
    if position and mate in (1, 2):
        return "-" if bool(flag & 0x10) != (mate != matching_mate) else "+"
    return None


def tag_strands(source, destination, matching_mate: int) -> None:
    for line in source:
        if line.startswith("@"):
            destination.write(line)
            continue
        fields = line.split("\t", 4)
        strand = xs_strand(int(fields[1]), int(fields[3]), matching_mate)
        if strand is not None:
            line = line.rstrip("\r\n") + "\tXS:A:" + strand + "\n"
        destination.write(line)


def infer_strand(report: Path) -> str:
    """Read RSeQC's paired- or single-end fractions using the upstream 0.8 threshold."""
    fractions = {}
    prefix = 'Fraction of reads explained by "'
    with report.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith(prefix):
                label, separator, value = line[len(prefix):].partition('\":')
                if separator:
                    fractions[label] = float(value)
    paired = ("1++,1--,2+-,2-+", "1+-,1-+,2++,2--")
    single = ("++,--", "+-,-+")
    complete = [labels for labels in (paired, single) if all(label in fractions for label in labels)]
    if len(complete) != 1:
        raise ValueError(f"{report}: expected one complete RSeQC library orientation result")
    forward, reverse = (fractions[label] for label in complete[0])
    if not (0 <= forward <= 1 and 0 <= reverse <= 1):
        raise ValueError(f"{report}: library orientation fractions must be between 0 and 1")
    if forward >= 0.8:
        return "FR"
    return "RF" if reverse >= 0.8 else "XS"


def choose_purity(ascat: Path, sequenza: Path, prefer_sequenza: bool = False) -> tuple[str, str]:
    def valid(fields):
        if len(fields) < 2:
            return False
        try:
            purity, ploidy = map(float, fields[:2])
        except ValueError:
            return False
        return 0 < purity <= 1 and math.isfinite(ploidy) and ploidy > 0

    if not prefer_sequenza:
        with ascat.open() as stream:
            next(stream, None)
            fields = next(stream, "").strip().split("\t")
        if valid(fields):
            return fields[0], "ASCAT"
    with sequenza.open() as stream:
        header = next(stream, "").strip().split("\t")
        next(stream, None)
        fields = next(stream, "").strip().split("\t")
    if len(header) >= 3 and len(fields) >= 3 and valid(fields):
        return fields[0], "Sequenza"
    return "0.95", "upstream fallback"


def calculate_csin(class_i: Path | None, class_ii: Path | None, ranks: list[float],
                   ic50: float, expression: float, output: Path) -> None:
    import pandas as pd

    def load(path, mhc_ii=False):
        if path is None:
            return pd.DataFrame()
        percentile = "NetMHCIIpan MT Percentile" if mhc_ii else "NetMHCpan MT Percentile"
        columns = {"Chromosome", "Start", "Stop", "Tumor DNA VAF", "Best MT IC50 Score", "Gene Expression", percentile}
        data = pd.read_csv(path, sep="\t", usecols=columns.__contains__, dtype={"Chromosome": str})
        if not data.empty and (missing := columns.difference(data.columns)):
            raise ValueError(f"{path}: missing CSiN fields {sorted(missing)}")
        if mhc_ii:
            data = data.rename(columns={"NetMHCIIpan MT Percentile": "NetMHCpan MT Percentile"})
        return data

    def score(data):
        if data.empty:
            return "NA"
        qualified = data[(data["Best MT IC50 Score"] < ic50) & (data["Gene Expression"] > expression)]
        subscores = []
        for rank in ranks:
            selected = qualified[qualified["NetMHCpan MT Percentile"] < rank]
            vaf = selected["Tumor DNA VAF"] / selected["Tumor DNA VAF"].mean()
            loci = selected.groupby(["Chromosome", "Start", "Stop"], sort=False)
            load = loci["Start"].transform("size") / loci.size().mean()
            mean_product = (vaf * load).mean()
            subscores.append(0.0 if math.isnan(mean_product) else math.log(mean_product) * 10)
        return sum(subscores) / len(subscores)

    first, second = load(class_i), load(class_ii, mhc_ii=True)
    combined = pd.concat((first, second), ignore_index=True) if not first.empty and not second.empty else pd.DataFrame()
    output.write_text(f"MHC I CSiN = {score(first)}\n\nMHC II CSiN = {score(second)}\n\nTotal CSiN = {score(combined)}")


def summarize(sample: str, tmb: Path, coding: Path, csin: Path, output: Path) -> None:
    data = dict.fromkeys(REPORT_COLUMNS, "NA")
    data["SampleID"] = sample
    for file, suffix, variant_field, coverage_field in (
        (tmb, "", "variants_total", "coverage_genome"),
        (coding, "_coding", "variants_coding", "coverage_coding"),
    ):
        with file.open() as stream:
            for line in stream:
                label, sep, value = line.rstrip().partition("\t")
                if not sep:
                    continue
                if "Coverage" in label:
                    data[coverage_field] = value.strip()
                elif "Variants" in label:
                    data[variant_field] = value.strip()
                elif "Mutational load clonal" in label:
                    data["TMB_clonal" + suffix] = "NA" if value.strip() == "NA" else round(float(value), 3)
                elif "Mutational load (" in label:
                    data["TMB" + suffix] = "NA" if value.strip() == "NA" else round(float(value), 3)
    fields = {"MHC I CSiN": "CSiN_MHC_I", "MHC II CSiN": "CSiN_MHC_II", "Total CSiN": "CSiN_combined"}
    with csin.open() as stream:
        for line in stream:
            label, sep, value = line.partition(" = ")
            if sep and label.strip() in fields:
                data[fields[label.strip()]] = "NA" if value.strip() == "NA" else round(float(value), 3)
    with output.open("w", newline="") as destination:
        writer = csv.DictWriter(destination, fieldnames=REPORT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(data)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    ccf = commands.add_parser("ccf")
    ccf.add_argument("source", type=Path)
    ccf.add_argument("output", type=Path)
    strand = commands.add_parser("tag-splice-strand")
    strand.add_argument("--matching-mate", type=int, choices=(1, 2), default=2)
    infer = commands.add_parser("infer-splice-strand")
    infer.add_argument("--infer_experiment_output", type=Path, required=True)
    purity = commands.add_parser("choose-purity")
    purity.add_argument("--ascat", type=Path, required=True)
    purity.add_argument("--sequenza", type=Path, required=True)
    purity.add_argument("--prefer-sequenza", action="store_true")
    csin = commands.add_parser("csin")
    csin.add_argument("--MHCI_tsv", type=Path)
    csin.add_argument("--MHCII_tsv", type=Path)
    csin.add_argument("--rank", nargs="+", type=float, required=True)
    csin.add_argument("--ic50", type=float, required=True)
    csin.add_argument("--gene_exp", type=float, required=True)
    csin.add_argument("--output", type=Path, required=True)
    report = commands.add_parser("sample-report")
    report.add_argument("--sample_name", required=True)
    report.add_argument("--tmb", required=True, type=Path)
    report.add_argument("--tmb_coding", required=True, type=Path)
    report.add_argument("--csin", required=True, type=Path)
    report.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.command == "ccf":
        ccf_table(args.source, args.output)
    elif args.command == "tag-splice-strand":
        tag_strands(sys.stdin, sys.stdout, args.matching_mate)
    elif args.command == "infer-splice-strand":
        print(infer_strand(args.infer_experiment_output))
    elif args.command == "choose-purity":
        value, source = choose_purity(args.ascat, args.sequenza, args.prefer_sequenza)
        print(f"Tumor purity {value} selected from {source}", file=sys.stderr)
        print(value)
    elif args.command == "csin":
        calculate_csin(args.MHCI_tsv, args.MHCII_tsv, args.rank, args.ic50, args.gene_exp, args.output)
    else:
        summarize(args.sample_name, args.tmb, args.tmb_coding, args.csin, args.out)


if __name__ == "__main__":
    main()
