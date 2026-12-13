"""Select RegTools junctions and match their transcript identities to a VEP VCF."""

from collections import defaultdict
from csv import DictReader
from gzip import open as gzip_open
from pathlib import Path
import re

from pysam import VariantFile

from .cis_splice import GTF_ATTRIBUTE


TranscriptKey = tuple[str, str, int, str]
VariantKey = tuple[str, TranscriptKey]
JunctionKey = tuple[str, VariantKey]
ENSEMBL_TRANSCRIPT = re.compile(r"^ENS.*T")
NA_VALUES = {"", "NA", "NaN", "nan", "N/A"}
GTF_COLUMNS = ("feature", "cds_chrom", "cds_start", "cds_stop", "transcript_id", "transcript_biotype",
               "transcript_version", "transcript_support_level", "exon_number", "gene_name", "gene_id")
JUNCTION_NAMES = {"chrom": "junction_chrom", "start": "junction_start", "end": "junction_stop",
                  "transcripts": "transcript_id"}
JUNCTION_JOIN = ["gene_name", "transcript_id", "transcript_version", "variant_info", "gene_id"]


def junction_keys(junctions: Path, gtf: Path, *, score: int = 10, distance: int = 100,
                  biotypes: tuple[str, ...] = ("protein_coding",)) -> list[JunctionKey]:
    return list(dict.fromkeys((row["name"], key) for row, key in junction_candidates(
        junctions, gtf, score=score, distance=distance, biotypes=biotypes,
    )))


def junction_candidates(junctions: Path, gtf: Path, *, score: int = 10, distance: int = 100,
                        biotypes: tuple[str, ...] = ("protein_coding",)):
    selected = []
    requested = set()
    with junctions.open(newline="", encoding="utf-8") as source:
        for row in DictReader(source, delimiter="\t"):
            if (int(row["score"]) <= score or row["strand"] == "?" or row["anchor"] not in {"A", "D", "NDA"}
                    or NA_VALUES.intersection(row.values())):
                continue
            variant_start = int(row["variant_info"].split(",", 1)[0].rsplit(":", 1)[1].split("-", 1)[0])
            if not int(row["start"]) - distance < variant_start < int(row["end"]) + distance:
                continue
            transcripts = tuple(value.split(".", 1)[0] for value in row["transcripts"].split(","))
            requested.update(transcripts)
            selected.append((row, transcripts, row["variant_info"].split(",")))
    entries = _transcripts(gtf, requested, biotypes) if selected else {}
    for row, transcripts, variants in selected:
        for tx in transcripts:
            for variant in variants:
                for identity in entries.get(tx, ()):
                    yield row, (variant, identity)


def _transcripts(gtf: Path, requested: set[str], biotypes: tuple[str, ...]) -> dict[str, list[TranscriptKey]]:
    records = []
    has_biotype = has_version = False
    opener = gzip_open if gtf.suffix in {".gz", ".bgz"} else open
    with opener(gtf, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t", 8)
            if columns[2] != "transcript":
                continue
            attributes = dict(GTF_ATTRIBUTE.findall(columns[8]))
            has_biotype |= "transcript_biotype" in attributes
            has_version |= "transcript_version" in attributes
            identifier = attributes.get("transcript_id", "")
            if identifier.split(".", 1)[0] in requested:
                records.append((identifier, attributes))
    transcripts = defaultdict(list)
    for identifier, metadata in records:
        if has_biotype and metadata.get("transcript_biotype") not in biotypes:
            continue
        if has_version:
            transcript, version = identifier, metadata.get("transcript_version", "")
            if transcript not in requested:
                continue
        else:
            transcript, _, version = identifier.partition(".")
        identity = (metadata.get("gene_name", "NA"), transcript, int(version), metadata.get("gene_id", "NA"))
        transcripts[transcript].append(identity)
    return transcripts


def annotated_keys(vcf_path: Path, sample: str, *, pass_only: bool = False) -> list[VariantKey]:
    keys = []
    with VariantFile(str(vcf_path)) as vcf:
        if sample not in vcf.header.samples:
            raise ValueError(f"Missing VCF sample {sample}")
        _, format_marker, format_text = vcf.header.info["CSQ"].description.partition("Format: ")
        if not format_marker:
            raise ValueError("Missing VEP CSQ field layout in the VCF header")
        columns = format_text.split("|")
        for record in vcf:
            if pass_only and any(value != "PASS" for value in record.filter):
                continue
            genotype = record.samples[sample].get("GT") or ()
            if not any(genotype) or not record.alts or "CSQ" not in record.info:
                continue
            annotations = defaultdict(list)
            for annotation in record.info["CSQ"]:
                values = dict(zip(columns, annotation.split("|")))
                annotations[values["Allele"]].append(values)
            ref = record.ref
            insertions_only = all(len(alt) > len(ref) and alt.startswith(ref[0]) for alt in record.alts)
            affected_start = record.pos if insertions_only else record.start
            affected_end = record.pos if insertions_only else record.start + len(ref)
            for index, alt in enumerate(record.alts, 1):
                if index not in genotype:
                    continue
                indel = len(ref) != len(alt)
                vep_alt = (alt[1:] or "-") if indel and alt[0] == ref[0] else alt
                rows = annotations[alt] or annotations[vep_alt]
                if len(ref) > len(alt):
                    rows = rows or annotations["deletion"]
                    variant_end = affected_start + 1
                else:
                    variant_end = affected_start if indel else affected_end
                variant = f"{record.contig}:{affected_start}-{variant_end}"
                for row in rows:
                    transcript, _, version = row["Feature"].partition(".")
                    if (row["BIOTYPE"] not in ("", "protein_coding")
                            or ENSEMBL_TRANSCRIPT.match(transcript) is None):
                        continue
                    keys.append((variant, (row["SYMBOL"] or "NA", transcript, int(version), row["Gene"] or "NA")))
    return keys


class SpliceGtfTable:
    def __init__(self, *, gtf_file, output_file, save_gtf=False, biotypes=("protein_coding",)):
        self.gtf, self.output = Path(gtf_file), output_file
        self.save, self.biotypes = save_gtf, biotypes

    def execute(self):
        import pandas as pd

        opener = gzip_open if self.gtf.suffix in {".gz", ".bgz"} else open
        rows = []
        attributes = set()
        with opener(self.gtf, "rt", encoding="utf-8") as source:
            for line in source:
                if line.startswith("#") or not line.strip():
                    continue
                chrom, _, feature, start, stop, _, _, _, info = line.rstrip("\r\n").split("\t", 8)
                if feature not in {"transcript", "CDS"}:
                    continue
                metadata = dict(GTF_ATTRIBUTE.findall(info))
                attributes.update(metadata)
                rows.append((feature, chrom, int(start), int(stop), *(metadata.get(name) for name in GTF_COLUMNS[4:])))
        data = []
        for feature, chrom, start, stop, identifier, biotype, version, tsl, exon, gene, gene_id in rows:
            if "transcript_biotype" in attributes and biotype not in self.biotypes:
                continue
            if "transcript_version" not in attributes:
                identifier, _, version = (identifier or "").partition(".")
            if "transcript_support_level" not in attributes:
                tsl = "Not Supported"
            tsl = re.sub(r" \(assigned to previous version \d+\)", "", tsl or "")
            data.append((feature, chrom, start, stop, identifier or "NA", biotype or "Not Supported", version or "NA",
                         tsl or "NA", exon or "NA", gene or "NA", gene_id or "NA"))
        table = pd.DataFrame(data, columns=GTF_COLUMNS)
        if table.empty:
            raise SystemExit("The GTF dataframe is empty. Please check your input file.")
        if self.save:
            table.to_csv(self.output, sep="\t", index=False)
        return table


class SpliceJunctionFilter:
    def __init__(self, *, input_file, output_file, gtf_data, score, distance):
        self.source, self.output, self.gtf = input_file, output_file, gtf_data
        self.score, self.distance = score, distance

    def execute(self):
        import pandas as pd

        rows = pd.read_csv(self.source, sep="\t").dropna()
        rows = rows[(rows["score"] > self.score) & (rows["strand"] != "?") & rows["anchor"].isin(("D", "A", "NDA"))]
        variant_start = rows["variant_info"].astype("string").str.extract(r"^[^:,]+:(\d+)-", expand=False).astype("int64")
        rows = rows[(variant_start > rows["start"] - self.distance) & (variant_start < rows["end"] + self.distance)].copy()
        transcripts = rows["transcripts"].astype("string").str.split(",")
        rows["transcripts"] = transcripts.map(lambda values: [value.split(".", 1)[0] for value in values])
        rows["variant_info"] = rows["variant_info"].astype("string").str.split(",")
        rows = rows.explode("transcripts", ignore_index=True).explode("variant_info", ignore_index=True).rename(columns=JUNCTION_NAMES)
        transcripts = self.gtf.loc[self.gtf["feature"] == "transcript"]
        merged = _merge_in_first_key_order(rows, transcripts, ["transcript_id"]).drop_duplicates()
        merged = merged.drop(columns=["gene_names", "gene_ids", "exon_number"], errors="ignore")
        merged["strand"] = merged["strand"].map({"+": 1, "-": -1})
        merged.to_csv(self.output, sep="\t", index=False, na_rep="NA")
        return merged


def _merge_in_first_key_order(left, right, keys):
    """Group joined rows by the first occurrence of each key, preserving order inside the group."""
    joined = left.merge(right, on=keys, sort=False)
    groups = joined.groupby(keys, sort=False, dropna=False).ngroup()
    return joined.iloc[groups.to_numpy().argsort(kind="stable")].reset_index(drop=True)


class CombineSpliceInputs:
    def __init__(self, *, junctions_df, variant_file, output_dir, output_file):
        self.junctions, self.variants = junctions_df, variant_file

    def execute(self):
        import pandas as pd

        variants = pd.read_csv(self.variants, sep="\t")
        ids = variants["transcript_name"].astype("string").str.extract(r"^(ENS[^.]*T[^.]*)\.(\d+)$")
        variants = variants.loc[ids[0].notna()].copy()
        variants["transcript_id"] = ids[0]
        variants["transcript_version"] = ids[1].loc[variants.index].astype("int64")
        lengths = variants["variant"].astype("string").str.len() - variants["reference"].astype("string").str.len()
        deleted, inserted = (lengths < 0).fillna(False), (lengths > 0).fillna(False)
        variants["variant_start"] = variants["start"] - deleted.astype("int64")
        variants["variant_stop"] = variants["stop"].where(~(deleted | inserted), variants["start"])
        variants["variant_category"] = "SNV"
        variants.loc[deleted, "variant_category"] = "DEL"
        variants.loc[inserted, "variant_category"] = "INS"
        variants = variants.rename(columns={"ensembl_gene_id": "gene_id"}).drop(columns=["transcript_support_level"])
        variants["variant_info"] = (variants["chromosome_name"].astype(str) + ":" + variants["variant_start"].astype(str)
                                    + "-" + variants["variant_stop"].astype(str))
        junctions = self.junctions.copy()
        versions = pd.to_numeric(junctions["transcript_version"], errors="coerce")
        junctions = junctions.loc[versions.notna()].copy()
        junctions["transcript_version"] = versions.loc[junctions.index].astype("int64")
        merged = _merge_in_first_key_order(junctions, variants, JUNCTION_JOIN)
        names = ["gene_name", "transcript_id", "name", "variant_info", "anchor"]
        merged["index"] = merged[names].astype(str).agg(".".join, axis=1) if not merged.empty else ""
        for column in ("wt_protein_length", "alt_protein_length", "frameshift_event"):
            merged[column] = pd.NA
        return merged
