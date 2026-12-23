"""Identify exact MixMHC2pred co-winners without comparing rounded ranks as exact."""

from collections import defaultdict
import csv
from pathlib import Path
from tempfile import TemporaryDirectory


def _rows(path):
    with path.open(encoding="utf-8") as stream:
        yield from csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t")


def audit_ties(scores: Path, alleles: list[str], score) -> dict[str, list[str]]:
    """Probe only possible ties. The release scorer takes the first true minimum.

    A later model with the same printed rank is tied iff putting it first
    makes it win. Earlier models already lost in the original invocation.
    Batch queries by challenger to avoid a separate process per row.
    """
    pending = defaultdict(list)
    winners = {}
    positions = {name: i for i, name in enumerate(alleles)}
    for index, row in enumerate(_rows(scores), 1):
        if row["%Rank_best"] == "NA":
            continue
        first = row["BestAllele"]
        if first not in positions or row[f"%Rank_{first}"] != row["%Rank_best"]:
            raise ValueError("Inconsistent MixMHC2pred winner")
        for name in alleles[positions[first] + 1:]:
            if row[f"%Rank_{name}"] == row["%Rank_best"]:
                pending[name].append((index, row))
                winners[index] = [first]

    if pending:
        with TemporaryDirectory(dir=scores.parent, prefix="rank-audit-") as directory:
            source = Path(directory) / "queries.tsv"
            for name, batch in pending.items():
                target = Path(directory) / f"probe-{positions[name]}.tsv"
                with source.open("w", encoding="utf-8") as stream:
                    for _, row in batch:
                        stream.write(row["Peptide"] + "\t" + row["Context"] + "\n")
                score(source, target, [name, *(a for a in alleles if a != name)])
                for (index, row), check in zip(batch, _rows(target), strict=True):
                    if (check["BestAllele"] not in (name, row["BestAllele"])
                            or any(row[k] != check[k] for k in row if not k.endswith("_best") and k != "BestAllele")
                            or row["%Rank_best"] != check["%Rank_best"]):
                        raise ValueError("MixMHC2pred tie probe changed query, rank or model scores")
                    if check["BestAllele"] == name:
                        winners[index].append(name)
    return {str(i): sorted(group, key=positions.get) for i, group in winners.items() if len(group) > 1}
