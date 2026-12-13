"""Make the reference-protein queries and attach full-length BLAST matches."""

import argparse
from pathlib import Path


PEPTIDE_COLUMNS = {"pVACseq": "MT Epitope Seq", "pVACsplice": "Epitope Seq", "NeoFuse": "Fusion_Peptide"}
BLAST_COLUMNS = ("peptide_id", "ref_match_protein_id", "query_len", "align_len", "number_ident", "peptide_seq")


def make_queries(table: Path, caller: str, fasta: Path) -> None:
    import pandas as pd

    peptides = pd.read_csv(table, sep="\t", usecols=[PEPTIDE_COLUMNS[caller]])[PEPTIDE_COLUMNS[caller]].unique()
    with fasta.open("w", encoding="utf-8") as stream:
        for index, peptide in enumerate(peptides):
            if not isinstance(peptide, str) or not peptide:
                raise ValueError(f"Missing peptide sequence in {table}")
            stream.write(f">pep_{index}\n{peptide}\n")


def attach_matches(table: Path, caller: str, blast: Path, output: Path) -> None:
    import pandas as pd

    candidates = pd.read_csv(table, sep="\t")
    hits = pd.read_csv(blast, sep="\t", header=None, names=list(BLAST_COLUMNS))
    matched = hits[(hits["query_len"] == hits["align_len"]) & (hits["query_len"] == hits["number_ident"])]

    def ids(proteins):
        accessions = []
        for protein in proteins:
            parts = protein.split("|")
            accessions.append(parts[1] if len(parts) > 1 else parts[0])
        return ";".join(accessions)

    proteins = matched.groupby("peptide_seq")[["ref_match_protein_id"]].agg(ids)
    result = candidates.merge(proteins, how="left", left_on=PEPTIDE_COLUMNS[caller], right_on="peptide_seq")
    result.to_csv(output, sep="\t", index=False, na_rep="-")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    queries = actions.add_parser("make-queries")
    queries.add_argument("--fasta", required=True, type=Path)
    matches = actions.add_parser("attach-matches")
    matches.add_argument("--blast_result", required=True, type=Path)
    matches.add_argument("--output", type=Path)
    for action in (queries, matches):
        action.add_argument("--epitope_file", required=True, type=Path)
        action.add_argument("--epitope_caller", required=True, choices=PEPTIDE_COLUMNS)
    args = parser.parse_args()
    if args.action == "make-queries":
        make_queries(args.epitope_file, args.epitope_caller, args.fasta)
    else:
        attach_matches(args.epitope_file, args.epitope_caller, args.blast_result,
                       args.output or Path(args.epitope_file.stem + "_ref_match.tsv"))


if __name__ == "__main__":
    main()
