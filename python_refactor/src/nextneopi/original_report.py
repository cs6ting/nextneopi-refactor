"""Read published nextNEOpi case artifacts for the original-results page."""

import csv
import re
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass
from functools import cached_property
from itertools import islice
from pathlib import Path

from .application import read_json
from .config import IDENTIFIER
from .hla_ties import candidate_key, tie_index

PAGE_SIZE = 25
BRANCHES = (
    ("canonical-i", "常规短肽 · MHC I", "Class_I/Canonical/{case}_MHC_Class_I_{kind}_ccf_ref_match.tsv", ("all_epitopes", "filtered")),
    ("canonical-ii", "常规短肽 · MHC II", "Class_II/Canonical/{case}_MHC_Class_II_{kind}_ccf_ref_match.tsv", ("all_epitopes", "filtered")),
    ("fusion-i", "融合短肽 · MHC I", "Class_I/Fusions/{case}_NeoFuse_MHC_Class_I_{kind}_ref_match.tsv", ("unfiltered", "filtered")),
    ("fusion-ii", "融合短肽 · MHC II", "Class_II/Fusions/{case}_NeoFuse_MHC_Class_II_{kind}_ref_match.tsv", ("unfiltered", "filtered")),
    ("munis-i", "MUNIS 后处理 · MHC I", "{case}_MHC_Class_I_all_epitopes_ccf_ref_match_with_mt_wt_scores{kind}.tsv", ("", "_filtered")),
)
MIX_BRANCHES = (
    ("mix-canonical", "MixMHC2pred · 常规", "13_mixMHC2pred/{case}_canonical_mixMHC2pred_{kind}.tsv", ("all", "filtered")),
    ("mix-splicing", "MixMHC2pred · 剪接", "13_mixMHC2pred/{case}_splicing_mixMHC2pred_{kind}.tsv", ("all", "filtered")),
)
TABLE_KINDS = ("all", "filtered")
CANDIDATE_COLUMNS = (
    ("gene", ("Gene Name", "Fusion", "Symbol")),
    ("peptide", ("MT Epitope Seq", "Fusion_Peptide", "Peptide")),
    ("hla", ("HLA Allele", "HLA_Type", "HLA_type", "BestAllele")),
    ("ic50", ("Median MT IC50 Score", "IC50")),
    ("percentile", ("Best MT Percentile", "Rank", "%Rank_best")),
    ("vaf", ("Tumor DNA VAF",)),
    ("tpm", ("Gene Expression", "Avg_TPM")),
    ("ccf", ("CCF",)),
    ("munis_mt", ("mt_munis_score",)),
    ("munis_wt", ("wt_munis_score",)),
    ("score_diff", ("score_diff",)),
)


@dataclass(frozen=True)
class OriginalReport:
    root: Path
    case: str

    def __post_init__(self):
        if not IDENTIFIER.fullmatch(self.case) or not self.tables:
            raise ValueError("原版病例编号无效，或目录下没有该病例的候选表。")

    def file(self, relative: str) -> Path | None:
        path = (self.root / relative).resolve()
        return path if path.is_relative_to(self.root) and path.is_file() else None

    def result(self, relative: str) -> Path | None:
        return self.file(f"neoantigens/{self.case}/{relative}")

    def analysis(self, relative: str) -> Path | None:
        return self.file(f"analyses/{self.case}/{relative}")

    @property
    def url(self) -> str:
        return f"/original/{self.case}"

    @cached_property
    def hla_reports(self):
        """Only read sidecars registered by this case. Ignore leftover files on empty reruns."""
        reports = {}

        def add(branch, path, outputs):
            if path is None or path.name not in {Path(f).name for f in outputs if isinstance(f, str)}:
                return
            report = read_json(path)
            if report.get("schema") == "hla-ties-v1":
                reports[branch] = (report, tie_index(report))

        if receipt := self.result("protein-evidence.json"):
            outputs = read_json(receipt)
            for mhc in ("I", "II"):
                label = f"MHC_Class_{mhc}"
                path = self.analysis(f"12_pVACseq/{label}/{self.case}_{label}_all_aggregated.hla-ties.json")
                add("canonical-" + mhc.lower(), path, outputs.values())
        for branch, *_ in MIX_BRANCHES:
            label = branch.removeprefix("mix-")
            if receipt := self.analysis(f"13_mixMHC2pred/{label}.json"):
                files = read_json(receipt).get("files", [])
                path = self.analysis(f"13_mixMHC2pred/{self.case}_{label}_mixMHC2pred.hla-ties.json")
                add(branch, path, files)
        return reports

    @cached_property
    def tables(self) -> dict[str, dict[str, Path]]:
        tables = {}
        for branch, _, pattern, kinds in (*BRANCHES, *MIX_BRANCHES):
            mix = branch.startswith("mix-")
            if mix and branch not in self.hla_reports:
                continue
            lookup = self.analysis if mix else self.result
            files = {}
            for kind, suffix in zip(TABLE_KINDS, kinds, strict=True):
                name = pattern.format(case=self.case, kind=suffix)
                path = lookup(name)
                if branch in self.hla_reports and not mix and path is None:
                    # Without a purity estimate the native report skips the CCF join.
                    path = lookup(name.replace("_ccf_ref_match", "_ref_match"))
                if path:
                    files[kind] = path
            if files:
                tables[branch] = files
        return tables

    @cached_property
    def summary(self) -> dict:
        case = self.case
        branches = []
        for branch, label, *_ in (*BRANCHES, *MIX_BRANCHES):
            if branch not in self.tables:
                continue
            tables = {}
            for kind, path in self.tables[branch].items():
                with candidate_rows(path) as (columns, rows):
                    lengths = Counter(len(row[columns["peptide"]]) for row in rows)
                tables[kind] = {
                    "count": lengths.total(), "lengths": dict(sorted(lengths.items())),
                    "file": path.name, "download": f"/api{self.url}/tables/{branch}/{kind}/tsv",
                }
            entry = {"id": branch, "label": label, "tables": tables}
            if branch in self.hla_reports:
                item, _ = self.hla_reports[branch]
                entry["hla_ties"] = {k: item[k] for k in ("group_count", "candidate_fields", "groups")}
            branches.append(entry)

        metrics = one_row(self.result(f"{case}_sample_info.tsv"))
        if metrics and metrics.pop("SampleID", None) != case:
            raise ValueError("病例汇总表的 SampleID 与所选病例不一致。")
        hla = self.result(f"Final_HLAcalls/{case}_hlas.txt")
        purity = one_row(self.analysis(f"08_CNVs/ASCAT3/{case}_tumor.purityploidy.txt"))
        qc = []
        for role in ("tumor_DNA", "normal_DNA", "tumor_RNA"):
            if path := self.analysis(f"QC/fastp/{case}_{role}_fastp.json"):
                summary = read_json(path)["summary"]
                qc.append({
                    "role": role, "before": summary["before_filtering"]["total_reads"],
                    "after": summary["after_filtering"]["total_reads"],
                    "q30": summary["after_filtering"]["q30_rate"],
                })
        return {
            "case": case, "branches": branches, "metrics": metrics or {},
            "hla": hla.read_text().split() if hla else [], "purity": purity or {}, "qc": qc,
            "ccf_records": row_count(self.analysis(f"09_CCF/{case}_CCFest.tsv")),
            "expression_records": row_count(self.analysis(f"04_expression/{case}.tpm.txt")),
            "splice_records": row_count(self.analysis(f"11_regtools/{case}_regtools.tsv")),
            "tasks": self.tasks(),
        }

    def tasks(self) -> list[dict]:
        trace = self.file("pipeline_info/icbi/nextNEOpi_trace.txt")
        if trace is None:
            return []
        case = re.compile(rf"(?<![\w-]){re.escape(self.case)}(?![\w-])")
        with trace.open(encoding="utf-8-sig", newline="") as stream:
            return [
                {key: row[key] for key in ("name", "status", "duration", "realtime")}
                for row in csv.DictReader(stream, delimiter="\t")
                if case.search(row["name"])
            ]

    def page(self, path: Path, query: str, page: int, *, evidence_prefix: str = "") -> dict:
        branch = next((name for name, paths in self.tables.items() if path in paths.values()), None)
        ties = self.hla_reports.get(branch)
        with candidate_rows(path, ties=ties) as (columns, rows):
            # Keep the source record number across searches, pagination and duplicate rows.
            numbered = enumerate(rows, 1)
            query = query.casefold()
            if query:
                search = tuple(columns[key] for key in ("gene", "peptide", "hla", "tied_hla") if key in columns)
                numbered = ((number, row) for number, row in numbered
                            if any(query in row[index].casefold() for index in search))
            start = (page - 1) * PAGE_SIZE
            sliced = list(islice(numbered, start, start + PAGE_SIZE + 1))
            records = []
            for number, row in sliced[:PAGE_SIZE]:
                record = {key: row[index] for key, index in columns.items()}
                if evidence_prefix:
                    record["evidence_url"] = f"{evidence_prefix}/{number}"
                records.append(record)
        return {"columns": list(columns), "rows": records, "page": page, "has_more": len(sliced) > PAGE_SIZE}


@contextmanager
def candidate_rows(path: Path, *, ties=None):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, [])
        indices = {column: index for index, column in enumerate(header)}
        columns = {}
        for key, names in CANDIDATE_COLUMNS:
            index = next((indices[name] for name in names if name in indices), None)
            if index is not None:
                columns[key] = index
        if "peptide" not in columns:
            raise ValueError(f"{path.name} 缺少短肽序列列。")

        if ties and not ties[1]:
            ties = None
        if ties:
            report, index = ties
            fields = report["candidate_fields"]
            if index and not set(fields) <= indices.keys():
                raise ValueError(f"Missing HLA join fields in {path.name}")
            columns.update(hla_group=len(header), tied_hla=len(header) + 1, representative=len(header) + 2)

        def rows():
            for row in reader:
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"{path.name} 第 {reader.line_num} 行列数不匹配。")
                if ties:
                    key = candidate_key({k: row[indices[k]] for k in fields}, fields)
                    identifier = index.get(key)
                    if identifier is None:
                        row.extend(("", "", ""))
                    else:
                        item = report["groups"][identifier]
                        row.extend((identifier, " · ".join(item["alleles"]), item["representative"]))
                yield row

        yield columns, rows()


def one_row(path: Path | None) -> dict | None:
    if path is None:
        return None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return next(csv.DictReader(stream, delimiter="\t"), None)


def row_count(path: Path | None) -> int | None:
    if path is None:
        return None
    with path.open(encoding="utf-8-sig") as stream:
        next(stream, None)
        return sum(bool(line.strip()) for line in stream)
