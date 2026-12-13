"""Combine and filter pVACseq reports using already computed model scores."""

import argparse
import csv
from itertools import chain
import json
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

from .aggregate_candidates import is_el_only_table
from .candidate_filter import BEST_SCORE, CORRESPONDING_FOLD, MEDIAN_SCORE, Settings, filter_table
from .peptide_properties import write_peptide_properties, write_problematic_positions
from .pvac_scores import PredictionReplyParser


STABILITY_FIELDS = ("Predicted Stability", "Half Life", "Stability Rank", "NetMHCstab allele")
STABILITY_KEYS = ("HLA Allele", "MT Epitope Seq")


def combine_scored_chunks(chunks, output):
    chunks = tuple(map(Path, chunks))
    output = Path(output)
    headers = {}
    for chunk in chunks:
        with chunk.open(newline="") as stream:
            fields = next(csv.reader(stream, delimiter="\t"))
            headers.update(dict.fromkeys(fields))
    if not headers:
        raise ValueError("Cannot combine an empty sequence of scored prediction tables")
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False) as stream:
        pending = Path(stream.name)
        try:
            writer = csv.DictWriter(stream, fieldnames=headers, delimiter="\t", lineterminator="\n", restval="NA")
            writer.writeheader()
            for chunk in chunks:
                with chunk.open(newline="") as incoming:
                    writer.writerows(csv.DictReader(incoming, delimiter="\t"))
            stream.close()
            pending.replace(output)
        finally:
            pending.unlink(missing_ok=True)


def add_saved_stability_scores(source, stability_report, output, settings, *, el_only=False):
    """Join NetMHCstabpan's existing peptide–HLA values to the selected rows."""
    scores = {}
    with Path(stability_report).open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = tuple(row[field] for field in STABILITY_KEYS)
            values = {field: row[field] for field in STABILITY_FIELDS}
            if scores.setdefault(key, values) != values:
                raise ValueError(f"Conflicting stability scores for {key}")
    add_stability_scores(source, output, settings, scores, el_only=el_only)


def add_stability_scores(source, output, settings, scores, *, el_only=False, file_type="pVACseq"):
    import pandas as pd

    peptide_field = "Epitope Seq" if file_type == "pVACsplice" else STABILITY_KEYS[1]

    def key_for(row):
        return row[STABILITY_KEYS[0]], row[peptide_field]

    if el_only:
        with Path(source).open(newline="") as stream, Path(output).open("w", newline="") as target:
            reader = csv.DictReader(stream, delimiter="\t")
            writer = csv.DictWriter(target, [*reader.fieldnames, *STABILITY_FIELDS], delimiter="\t")
            writer.writeheader()
            for row in reader:
                writer.writerow({**row, **scores[key_for(row)]})
        return
    frame = pd.read_csv(source, sep="\t", float_precision="high", low_memory=False, na_values="NA", keep_default_na=False)
    groups = {}
    for row in frame.fillna("NA").to_dict("records"):
        key = key_for(row)
        row.update(scores[key])
        groups.setdefault((key[0], len(key[1])), []).append(row)
    lengths = set(length for _, length in groups)
    alleles = sorted({allele for allele, _ in groups}, reverse=True)
    rows = chain.from_iterable(groups.get((allele, length), ()) for allele in alleles for length in lengths)
    if file_type == "pVACsplice":
        primary, secondary = ("Median IC50 Score", "Best IC50 Score")
        if settings.metric == "lowest":
            primary, secondary = secondary, primary

        def rank(row):
            return float(row[primary]), float(row[secondary]), row["Index"]
    else:
        secondary = BEST_SCORE if settings.score == MEDIAN_SCORE else MEDIAN_SCORE

        def rank(row):
            fold = row[CORRESPONDING_FOLD]
            return row[settings.score], -fold if isinstance(fold, float) else -float("inf"), row[secondary]

    with Path(output).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=[*frame.columns, *STABILITY_FIELDS], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(rows, key=rank))


def write_candidate_reports(chunks, all_epitopes, filtered, *, settings=None, stability_scores=None, problematic=()):
    """Build the complete scored and selected TSVs from saved model responses."""
    all_epitopes, filtered = Path(all_epitopes), Path(filtered)
    settings = settings if settings is not None else Settings()
    with TemporaryDirectory(dir=all_epitopes.parent) as directory:
        directory = Path(directory)
        parts = []
        for index, chunk in enumerate(chunks):
            destination = directory / f"scored-{index}.tsv"
            PredictionReplyParser(**dict(chunk, output_file=destination)).execute()
            parts.append(destination)
        combined = directory / "scored-no-properties.tsv"
        combine_scored_chunks(parts, combined)
        if problematic:
            annotated = directory / "scored-problematic.tsv"
            write_problematic_positions(combined, annotated, problematic)
            combined = annotated
        write_peptide_properties(combined, all_epitopes)
        el_only = is_el_only_table(all_epitopes)
        selected = filtered if stability_scores is None else directory / "selected-no-stability.tsv"
        if el_only:
            covered = directory / "selected-coverage.tsv"
            filter_table(all_epitopes, covered, "coverage", settings)
            filter_table(covered, selected, "transcript", settings)
        else:
            filter_table(all_epitopes, selected, "all", settings)
        if stability_scores is not None:
            add_saved_stability_scores(selected, stability_scores, filtered, settings, el_only=el_only)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="JSON list of prediction chunks, with predictor TSV, variant TSV and FASTA key paths")
    parser.add_argument("all_epitopes", type=Path)
    parser.add_argument("filtered", type=Path)
    parser.add_argument("--stability-scores", type=Path, help="TSV with existing NetMHCstabpan scores keyed by HLA and peptide")
    args = parser.parse_args()
    chunks = json.loads(args.manifest.read_text(encoding="utf-8"))
    write_candidate_reports(chunks, args.all_epitopes, args.filtered, stability_scores=args.stability_scores)


if __name__ == "__main__":
    main()
