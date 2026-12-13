"""Read published nextNEOpi case artifacts for the original-results page."""

from collections import Counter
from contextlib import contextmanager
import csv
from dataclasses import dataclass
from functools import cached_property
from itertools import islice
from pathlib import Path
import re

from .application import read_json
from .config import IDENTIFIER


PAGE_SIZE = 25
BRANCHES = (
    ("canonical-i", "常规短肽 · MHC I", "Class_I/Canonical/{case}_MHC_Class_I_{kind}_ccf_ref_match.tsv", ("all_epitopes", "filtered")),
    ("canonical-ii", "常规短肽 · MHC II", "Class_II/Canonical/{case}_MHC_Class_II_{kind}_ccf_ref_match.tsv", ("all_epitopes", "filtered")),
    ("fusion-i", "融合短肽 · MHC I", "Class_I/Fusions/{case}_NeoFuse_MHC_Class_I_{kind}_ref_match.tsv", ("unfiltered", "filtered")),
    ("fusion-ii", "融合短肽 · MHC II", "Class_II/Fusions/{case}_NeoFuse_MHC_Class_II_{kind}_ref_match.tsv", ("unfiltered", "filtered")),
    ("munis-i", "MUNIS 后处理 · MHC I", "{case}_MHC_Class_I_all_epitopes_ccf_ref_match_with_mt_wt_scores{kind}.tsv", ("", "_filtered")),
)
TABLE_KINDS = ("all", "filtered")
CANDIDATE_COLUMNS = (
    ("gene", ("Gene Name", "Fusion")),
    ("peptide", ("MT Epitope Seq", "Fusion_Peptide")),
    ("hla", ("HLA Allele", "HLA_Type", "HLA_type")),
    ("ic50", ("Median MT IC50 Score", "IC50")),
    ("percentile", ("Best MT Percentile", "Rank")),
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
    def tables(self) -> dict[str, dict[str, Path]]:
        tables = {}
        for branch, _, pattern, kinds in BRANCHES:
            files = {}
            for kind, suffix in zip(TABLE_KINDS, kinds):
                if path := self.result(pattern.format(case=self.case, kind=suffix)):
                    files[kind] = path
            if files:
                tables[branch] = files
        return tables

    @cached_property
    def summary(self) -> dict:
        case = self.case
        branches = []
        for branch, label, *_ in BRANCHES:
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
            branches.append({"id": branch, "label": label, "tables": tables})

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

    def page(self, path: Path, query: str, page: int) -> dict:
        with candidate_rows(path) as (columns, rows):
            query = query.casefold()
            if query:
                search = tuple(columns[key] for key in ("gene", "peptide", "hla") if key in columns)
                rows = (row for row in rows if any(query in row[index].casefold() for index in search))
            start = (page - 1) * PAGE_SIZE
            sliced = list(islice(rows, start, start + PAGE_SIZE + 1))
            records = [{key: row[index] for key, index in columns.items()} for row in sliced[:PAGE_SIZE]]
        return {"columns": list(columns), "rows": records, "page": page, "has_more": len(sliced) > PAGE_SIZE}


@contextmanager
def candidate_rows(path: Path):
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

        def rows():
            for row in reader:
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"{path.name} 第 {reader.line_num} 行列数不匹配。")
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
