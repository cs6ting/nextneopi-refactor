"""Prepare IGS model inputs and join its scores back to the peptide report."""

from csv import DictReader, writer
from pathlib import Path
from tempfile import NamedTemporaryFile


INPUT_COLUMNS = ("Sample_ID", "mut_peptide", "Reference", "peptide_variant_position")
SCORE_NAMES = {"mut_peptide": "MT Epitope Seq", "Reference": "WT Epitope Seq",
               "peptide_variant_position": "Mutation Position", "TCGA_predict": "Immunogenicity_score"}


def write_model_input(source: Path, case: str, output: Path) -> int:
    output.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with source.open(newline="", encoding="utf-8") as incoming, output.open("w", newline="", encoding="utf-8") as target:
        rows = DictReader(incoming, delimiter="\t")
        report = writer(target, delimiter="\t")
        report.writerow(INPUT_COLUMNS)
        for row in rows:
            wt, mt = row["WT Epitope Seq"], row["MT Epitope Seq"]
            if wt and mt:
                report.writerow((case, mt, wt, row["Mutation Position"]))
                count += 1
    return count


def write_scored_candidates(candidates: Path, scores: Path, output: Path) -> None:
    import pandas as pd

    report = pd.read_csv(candidates, sep="\t")
    predictions = pd.read_csv(scores, sep="\t").drop(columns="Sample_ID").rename(columns=SCORE_NAMES)
    fields = [name for name in report.columns if name in predictions.columns]
    if not set(tuple(SCORE_NAMES.values())[:3]) <= set(fields):
        raise ValueError("IGS scores and candidates must both contain WT, MT and mutation position")
    scored = report.merge(predictions, how="inner", on=fields, sort=False)
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, delete=False) as stream:
        temp = Path(stream.name)
    try:
        scored.to_csv(temp, sep="\t", index=False)
        temp.replace(output)
    finally:
        temp.unlink(missing_ok=True)
