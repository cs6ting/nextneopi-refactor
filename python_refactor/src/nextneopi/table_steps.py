"""Table transformations used by nextNEOpi's RNA and candidate tasks."""

import argparse
import csv
import gzip
import math
from pathlib import Path
import re
from tempfile import NamedTemporaryFile


GENE_ATTRIBUTE = re.compile(r'(?:^|(?<=;))\s*(gene_id|gene_name)\s+"([^"]+)"(?=\s*(?:;|$))')
GENE_VERSION = re.compile(r"\.\d+$")


def gene_lookup(annotation: Path) -> tuple[dict[str, str], set[str]]:
    open_text = gzip.open if annotation.suffix == ".gz" else open
    symbols = {}
    ids = set()
    with open_text(annotation, "rt", encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if len(fields) != 9:
                raise ValueError(f"{annotation}:{number}: expected nine GTF columns")
            attributes = dict(GENE_ATTRIBUTE.findall(fields[-1]))
            if "gene_id" not in attributes:
                continue
            gene_id = attributes["gene_id"].partition(".")[0]
            ids.add(gene_id)
            if "gene_name" in attributes:
                # The original task uses the last GTF row for repeated symbols.
                symbols[attributes["gene_name"]] = gene_id
    return symbols, ids


def map_expression(tpm: Path, annotation: Path, output_dir: Path) -> Path:
    if not tpm.name.endswith("tpm.txt"):
        raise ValueError(f"Expected the NeoFuse *tpm.txt input, got {tpm.name}")
    output = output_dir / (tpm.name.removesuffix("tpm.txt") + "tpm_final.txt")
    symbols, ids = gene_lookup(annotation)
    with tpm.open(newline="", encoding="utf-8-sig") as source, NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="", dir=output_dir, delete=False,
    ) as temporary:
        pending = Path(temporary.name)
        try:
            rows = csv.reader(source, delimiter="\t")
            if len(next(rows, [])) < 3:
                raise ValueError(f"{tpm}: expected a header with gene, counts and TPM columns")
            writer = csv.writer(temporary, delimiter="\t", lineterminator="\n")
            writer.writerow(("Gene_name", "GeneID", "Counts", "TPM"))
            for number, row in enumerate(rows, 2):
                if len(row) < 3:
                    raise ValueError(f"{tpm}:{number}: expected gene, counts and TPM values")
                gene, counts, abundance = row[:3]
                stable_id = gene.partition(".")[0]
                if stable_id in ids:
                    gene_id = stable_id
                elif gene in symbols:
                    gene_id = symbols[gene]
                else:
                    raise ValueError(f"{tpm}:{number}: gene {gene!r} is absent from {annotation}")
                writer.writerow((gene, gene_id, counts, abundance))
            temporary.close()
            pending.replace(output)
        finally:
            pending.unlink(missing_ok=True)
    return output


def annotate_expression(vcf: Path, tpm: Path, sample: str, output: Path, *,
                        normalize_gene_ids: bool = True,
                        reference: Path | None = None) -> tuple[int, int]:
    """Attach the tumor sample's per-gene TPM values using VEP's CSQ identifiers."""
    from pysam import VariantFile

    by_id = {}
    by_symbol = {}
    if normalize_gene_ids:
        with tpm.open(newline="", encoding="utf-8-sig") as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            if not {"GeneID", "TPM"} <= set(rows.fieldnames or ()):
                raise ValueError(f"{tpm}: expected GeneID and TPM columns")
            for row in rows:
                value = row["TPM"]
                if value in {None, "", "NA", "."}:
                    continue
                numeric = float(value)
                if not math.isfinite(numeric) or numeric < 0:
                    raise ValueError(f"{tpm}:{rows.line_num}: TPM must be a finite nonnegative number")
                gene_id = GENE_VERSION.sub("", row["GeneID"] or "")
                if not gene_id:
                    raise ValueError(f"{tpm}:{rows.line_num}: gene ID is missing")
                if gene_id in by_id and float(by_id[gene_id]) != numeric:
                    raise ValueError(f"{tpm}:{rows.line_num}: conflicting TPM for gene {gene_id}")
                by_id[gene_id] = value
                if symbol := row.get("Gene_name"):
                    by_symbol.setdefault(symbol, set()).add(gene_id)
    else:
        import pandas as pd

        table = pd.read_csv(tpm, sep="\t", usecols=("GeneID", "TPM"), dtype={"GeneID": str})
        by_id = table.groupby("GeneID", sort=False)["TPM"].sum().map(str).to_dict()

    populated, total = 0, 0
    with VariantFile(str(vcf)) as source:
        if sample not in source.header.samples or "CSQ" not in source.header.info:
            raise ValueError(f"{vcf}: expected VEP CSQ and tumor sample {sample}")
        description = source.header.info["CSQ"].description
        fields = description.partition("Format:")[2].strip().split("|")
        if "Gene" not in fields:
            raise ValueError(f"{vcf}: VEP CSQ does not describe the Gene field")
        gene_pos = fields.index("Gene")
        symbol_pos = fields.index("SYMBOL") if "SYMBOL" in fields else None
        header = source.header.copy()
        if reference is not None and not any(record.key == "reference" for record in header.records):
            header.add_meta("reference", value=reference.absolute().as_uri())
        if "GX" not in header.formats:
            header.formats.add("GX", ".", "String", "Gene Expressions")
        with VariantFile(str(output), "w", header=header) as destination:
            for record in source:
                total += 1
                consequences = record.info.get("CSQ", ()) or ()
                if isinstance(consequences, str):
                    consequences = consequences.split(",")
                expressions = {}
                annotated_gene = False
                for consequence in consequences:
                    if consequence is None:
                        continue
                    entry = consequence.split("|")
                    if gene_pos >= len(entry):
                        continue
                    gene = entry[gene_pos]
                    annotated_gene |= bool(gene)
                    identifier = GENE_VERSION.sub("", gene) if normalize_gene_ids else gene
                    if identifier in by_id:
                        expressions[gene] = by_id[identifier]
                    elif normalize_gene_ids and not gene and symbol_pos is not None and symbol_pos < len(entry):
                        symbol = entry[symbol_pos]
                        ids = by_symbol.get(symbol, set())
                        if len(ids) == 1:
                            expressions[symbol] = by_id[next(iter(ids))]
                record.translate(header)
                if not normalize_gene_ids and annotated_gene and "GX" not in record.format:
                    for call in record.samples.values():
                        call["GX"] = (".",)
                if expressions:
                    pairs = tuple(f"{key}|{value}" for key, value in expressions.items())
                    record.samples[sample]["GX"] = pairs if normalize_gene_ids else tuple(sorted(pairs))
                    populated += 1
                elif "GX" in record.format:
                    record.samples[sample]["GX"] = (".",)
                destination.write(record)
    return populated, total


def merge_candidates(directory: Path, pattern: str, output: Path) -> None:
    sources = sorted(path for path in directory.iterdir() if path.name.endswith(pattern) and path.is_file())
    if not sources:
        raise ValueError(f"No candidate tables end with {pattern!r} in {directory}")
    merge_candidate_tables(sources, output)


def merge_candidate_tables(sources: list[Path], output: Path) -> None:
    # Match the missing-value, quoting and column-union behavior of
    # nextNEOpi's MIT-licensed bin/concat_pvacseq.py (Dietmar Rieder, 2024).
    import pandas as pd

    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False) as stream:
        pending = Path(stream.name)
        try:
            tables = [pd.read_csv(path, sep="\t", dtype=str) for path in sources]
            pd.concat(tables, ignore_index=True).to_csv(stream, index=False, sep="\t", na_rep="NA")
            stream.close()
            pending.replace(output)
        finally:
            pending.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    expression = commands.add_parser("map-expression")
    expression.add_argument("--tpm", required=True, type=Path)
    expression.add_argument("--annotation", required=True, type=Path)
    expression.add_argument("--out-dir", default=Path("."), type=Path)
    annotation = commands.add_parser("annotate-expression")
    annotation.add_argument("--vcf", required=True, type=Path)
    annotation.add_argument("--tpm", required=True, type=Path)
    annotation.add_argument("--sample", required=True)
    annotation.add_argument("--output", required=True, type=Path)
    merge = commands.add_parser("merge-candidates")
    merge.add_argument("--dir", default=Path("."), type=Path)
    merge.add_argument("--pattern", required=True)
    merge.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.command == "map-expression":
        map_expression(args.tpm, args.annotation, args.out_dir)
    elif args.command == "annotate-expression":
        populated, total = annotate_expression(args.vcf, args.tpm, args.sample, args.output)
        print(f"Gene expression mapped to {populated}/{total} variant records for {args.sample}")
    else:
        merge_candidates(args.dir, args.pattern, args.output)


if __name__ == "__main__":
    main()
