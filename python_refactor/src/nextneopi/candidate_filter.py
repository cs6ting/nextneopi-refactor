"""Filter and rank scored pVACseq 5.3.0 class-I candidate TSVs."""

from collections import defaultdict
import csv
from dataclasses import dataclass, field
from itertools import groupby
from math import isfinite
import operator
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile
from typing import Callable, Iterable


Row = dict[str, str]
LOCUS = ("Chromosome", "Start", "Stop", "Reference", "Variant")
TSL = "Transcript Support Level"
TSL_ORDER = {**{str(level): level for level in range(1, 6)}, "NA": 6, "Not Supported": 6}
MEDIAN_SCORE = "Median MT IC50 Score"
BEST_SCORE = "Best MT IC50 Score"
CORRESPONDING_FOLD = "Corresponding Fold Change"
STAGES = ("all", "binding", "coverage", "transcript", "top-score")


@dataclass(frozen=True)
class Criterion:
    column: str
    compare: Callable[[float, float], bool]
    cutoff: float
    exclude_na: bool = False
    skip_value: str | None = None

    def passes(self, row: Row) -> bool:
        value = row[self.column]
        if value == "NA":
            return not self.exclude_na
        if value == self.skip_value:
            return True
        numeric = sys.maxsize if value == "inf" else float(value)
        if not isfinite(numeric):
            raise ValueError(f"{self.column} 包含无效数值 {value!r}")
        return self.compare(numeric, self.cutoff)


@dataclass(frozen=True)
class Settings:
    binding_threshold: float = 500
    minimum_fold_change: float | None = 0
    percentile_threshold: float | None = None
    percentile_strategy: str = "conservative"
    metric: str = "median"
    exclude_na: bool = False
    normal_cov: int = 5
    tumor_dna_cov: int = 10
    tumor_rna_cov: int = 10
    normal_vaf: float = 0.02
    tumor_dna_vaf: float = 0.25
    tumor_rna_vaf: float = 0.25
    expression: float = 1
    max_tsl: int = 1
    file_type: str = "pVACseq"
    allele_cutoffs: dict[str, float] = field(default_factory=dict)
    anchor_positions: dict[tuple[str, int], frozenset[int]] = field(default_factory=dict)

    @property
    def score(self) -> str:
        prefix = "Median" if self.metric == "median" else "Best"
        return f"{prefix}{' MT' if self.file_type == 'pVACseq' else ''} IC50 Score"

    @property
    def wildtype_score(self) -> str:
        return "Median WT IC50 Score" if self.metric == "median" else "Corresponding WT IC50 Score"

    def binding_rules(self, threshold: float | None = None) -> tuple[Criterion, ...]:
        median = self.metric == "median"
        criteria = [Criterion(self.score, operator.le,
                              self.binding_threshold if threshold is None else threshold, self.exclude_na)]
        if self.percentile_threshold is not None:
            prefix = "Median" if median else "Best"
            column = f"{prefix}{' MT' if self.file_type == 'pVACseq' else ''} Percentile"
            criteria.append(Criterion(column, operator.le, self.percentile_threshold))
        if self.minimum_fold_change is not None:
            column = "Median Fold Change" if median else CORRESPONDING_FOLD
            criteria.append(Criterion(column, operator.ge, self.minimum_fold_change, self.exclude_na))
        return tuple(criteria)

    def coverage_rules(self) -> tuple[Criterion, ...]:
        rules = (
            Criterion("Normal Depth", operator.ge, self.normal_cov, self.exclude_na),
            Criterion("Normal VAF", operator.le, self.normal_vaf, self.exclude_na),
            Criterion("Tumor DNA Depth", operator.ge, self.tumor_dna_cov, self.exclude_na),
            Criterion("Tumor DNA VAF", operator.ge, self.tumor_dna_vaf, self.exclude_na),
            Criterion("Tumor RNA Depth", operator.ge, self.tumor_rna_cov, self.exclude_na),
            Criterion("Tumor RNA VAF", operator.ge, self.tumor_rna_vaf, self.exclude_na),
            Criterion("Gene Expression", operator.ge, self.expression, self.exclude_na),
            Criterion("Transcript Expression", operator.ge, self.expression, self.exclude_na),
        )
        return rules[:-1] if self.file_type == "pVACsplice" else rules

    def transcript_rules(self) -> tuple[Criterion, ...]:
        return (Criterion(TSL, operator.le, self.max_tsl, True, "Not Supported"),)


def filter_rows(rows: Iterable[Row], criteria: tuple[Criterion, ...], *, require_all: bool = True) -> Iterable[Row]:
    include = all if require_all else any
    return (row for row in rows if include(rule.passes(row) for rule in criteria))


def passes_anchor_check(row: Row, settings: Settings) -> bool:
    if row["Mutation Position"] == "NA":
        return True
    positions = row["Mutation Position"].split(", ")
    if len(positions) > 2:
        return True
    length = len(row["MT Epitope Seq"])
    allele = row.get("HLA Allele", "")
    anchors = settings.anchor_positions.get((allele, length), {1, 2, length - 1, length})
    if any(int(position) not in anchors for position in positions):
        return True
    wildtype_score = row[settings.wildtype_score]
    threshold = settings.allele_cutoffs.get(allele, settings.binding_threshold)
    return wildtype_score != "NA" and float(wildtype_score) >= threshold


def preferred_transcripts(rows: list[Row], settings: Settings) -> list[Row]:
    candidates = [row for row in rows if row["Biotype"] == "protein_coding"] or rows
    # The representative-selection rule prefers TSL strictly below the cutoff.
    candidates = [row for row in candidates if row[TSL].isdigit() and int(row[TSL]) < settings.max_tsl] or candidates
    if "Problematic Positions" in candidates[0]:
        candidates = [row for row in candidates if row["Problematic Positions"] == "None"] or candidates
    return candidates


def preferred_candidate(rows: list[Row], settings: Settings) -> Row:
    candidates = preferred_transcripts(rows, settings)
    candidates = [row for row in candidates if passes_anchor_check(row, settings)] or candidates
    return min(candidates, key=lambda row: (float(row[settings.score]), TSL_ORDER[row[TSL]], -int(row["Transcript Length"])))


def rank_key(row: Row, score: str) -> tuple[float, float, float]:
    other_score = BEST_SCORE if score == MEDIAN_SCORE else MEDIAN_SCORE
    fold = row[CORRESPONDING_FOLD]
    # Preserve the v5.3.0 TSV order for decimal and missing fold changes.
    fold_order = -float(fold) if fold.isdigit() else -float("inf")
    return float(row[score]), fold_order, float(row[other_score])


def select_top_scores(rows: Iterable[Row], settings: Settings) -> list[Row]:
    if settings.file_type == "pVACsplice":
        by_index = defaultdict(list)
        for row in rows:
            if row[settings.score] != "NA":
                by_index[row["Index"]].append(row)
        best = [min(preferred_transcripts(group, settings), key=lambda row: float(row[settings.score]))
                for group in by_index.values()]
        other_score = "Best IC50 Score" if settings.metric == "median" else "Median IC50 Score"
        return sorted(best, key=lambda row: (float(row[settings.score]), float(row[other_score]), row["Index"]))

    loci = defaultdict(list)
    for row in rows:
        if row[settings.score] != "NA":
            loci[tuple(row[column] for column in LOCUS)].append(row)

    selected = []
    for variants in loci.values():
        by_consequence = defaultdict(dict)
        for row in variants:
            index, consequence = row["Index"].split(".", 1)
            by_consequence[consequence][index] = None

        ordered_transcripts = sorted(variants, key=lambda row: row["Transcript"])
        by_peptides = defaultdict(list)
        for _, group in groupby(ordered_transcripts, key=lambda row: row["Transcript"]):
            transcript_rows = list(group)
            signature = tuple(sorted(row["MT Epitope Seq"] for row in transcript_rows))
            by_peptides[signature].extend(transcript_rows)

        for group in by_peptides.values():
            best = preferred_candidate(group, settings)
            selected.append(best)
            chosen_index, consequence = best["Index"].split(".", 1)
            for index in by_consequence[consequence]:
                if index != chosen_index:
                    selected.append({**best, "Index": f"{index}.{consequence}"})

    return sorted(selected, key=lambda row: rank_key(row, settings.score))


def required_columns(stage: str, settings: Settings) -> set[str]:
    checks = {
        "binding": {rule.column for rule in settings.binding_rules()},
        "coverage": {rule.column for rule in settings.coverage_rules()},
        "transcript": {TSL},
        "top-score": {*LOCUS, "Index", "Transcript", "Transcript Length", "Biotype", TSL,
                      "MT Epitope Seq", "Mutation Position", settings.wildtype_score, MEDIAN_SCORE,
                      BEST_SCORE, CORRESPONDING_FOLD},
    }
    if settings.file_type == "pVACsplice":
        checks["top-score"] = {"Index", "Biotype", TSL, "Median IC50 Score", "Best IC50 Score"}
    if settings.allele_cutoffs:
        checks["binding"].add("HLA Allele")
        if settings.file_type == "pVACseq":
            checks["top-score"].add("HLA Allele")
    if settings.anchor_positions and settings.file_type == "pVACseq":
        checks["top-score"].add("HLA Allele")
    if stage == "all":
        return {"HLA Allele"}.union(*checks.values())
    return checks[stage]


def select(rows: Iterable[Row], stage: str, settings: Settings) -> Iterable[Row]:
    if stage in {"all", "binding"}:
        if settings.allele_cutoffs:
            rows = filter_allele_specific_rows(rows, settings)
        else:
            rows = filter_rows(rows, settings.binding_rules(), require_all=settings.percentile_strategy == "conservative")
    if stage in {"all", "coverage"}:
        rows = filter_rows(rows, settings.coverage_rules())
    if stage in {"all", "transcript"}:
        rows = filter_rows(rows, settings.transcript_rules())
    if stage == "top-score":
        return select_top_scores(rows, settings)
    if stage == "all":
        by_allele = defaultdict(list)
        for row in rows:
            by_allele[row["HLA Allele"]].append(row)
        return (row for allele_rows in by_allele.values() for row in select_top_scores(allele_rows, settings))
    return rows


def filter_allele_specific_rows(rows: Iterable[Row], settings: Settings) -> Iterable[Row]:
    for row in rows:
        cutoff = settings.allele_cutoffs.get(row["HLA Allele"], settings.binding_threshold)
        criteria = settings.binding_rules(cutoff)
        last_is_fold = settings.minimum_fold_change is not None
        binding = criteria[:-1] if last_is_fold else criteria
        score_missing = row[settings.score] == "NA"
        combine = all if settings.percentile_strategy == "conservative" else any
        if score_missing:
            if settings.exclude_na:
                continue
        elif not combine(rule.passes(row) for rule in binding):
            continue
        if last_is_fold and not criteria[-1].passes(row):
            continue
        yield row


def load_allele_cutoffs(path: Path) -> dict[str, float]:
    with path.open(newline="") as source:
        return {row["allele"]: float(row["allele_specific_cutoff"]) for row in csv.DictReader(source)}


def load_anchor_positions(directory: Path, threshold: float) -> dict[tuple[str, int], frozenset[int]]:
    positions = {}
    for length in (8, 9, 10, 11):
        with (directory / f"Normalized_anchor_predictions_{length}_mer.tsv").open(newline="") as source:
            for row in csv.DictReader(source, delimiter="\t"):
                allele = row.pop("HLA")
                total, anchors = 0.0, []
                for position, contribution in sorted(row.items(), key=lambda item: item[1], reverse=True):
                    total += float(contribution)
                    anchors.append(int(position))
                    if total > threshold:
                        positions[allele, length] = frozenset(anchors)
                        break
        with (directory / f"mouse_anchor_predictions_{length}_mer.tsv").open(newline="") as source:
            for row in csv.DictReader(source, delimiter="\t"):
                allele = row.pop("Allele")
                positions.setdefault((allele, length),
                                     frozenset(int(position) for position, value in row.items() if value == "True"))
    return positions


def filter_table(source: Path, destination: Path, stage: str, settings: Settings) -> int:
    if source.resolve() == destination.resolve():
        raise ValueError("输入和输出 TSV 必须使用不同路径")
    if not all(isfinite(value) for value in vars(settings).values() if isinstance(value, (int, float))):
        raise ValueError("筛选阈值必须为有限数值")
    temp = None
    try:
        with source.open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t", strict=True)
            fields = reader.fieldnames or []
            missing = required_columns(stage, settings) - set(fields)
            if missing:
                raise ValueError(f"候选表缺少字段：{', '.join(sorted(missing))}")
            if len(set(fields)) != len(fields):
                raise ValueError("候选表包含重复字段")
            with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=destination.parent, delete=False) as output:
                temp = Path(output.name)
                line_ending = "\r\n" if stage in {"all", "top-score"} else "\n"
                writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t", lineterminator=line_ending)
                writer.writeheader()
                count = 0
                for candidate in select(checked_rows(reader), stage, settings):
                    writer.writerow(candidate)
                    count += 1
        os.replace(temp, destination)
        return count
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)


def checked_rows(reader: csv.DictReader) -> Iterable[Row]:
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f"候选表第 {reader.line_num} 行的字段数量与表头不一致")
        yield row


def add_arguments(parser) -> None:
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--stage", choices=STAGES, default="all")
    parser.add_argument("--binding-threshold", type=float, default=500)
    parser.add_argument("--minimum-fold-change", type=float, default=0)
    parser.add_argument("--percentile-threshold", type=float)
    parser.add_argument("--percentile-strategy", choices=("conservative", "exploratory"), default="conservative")
    parser.add_argument("--metric", choices=("median", "lowest"), default="median")
    parser.add_argument("--exclude-na", action="store_true")
    parser.add_argument("--normal-cov", type=int, default=5)
    parser.add_argument("--tumor-dna-cov", type=int, default=10)
    parser.add_argument("--tumor-rna-cov", type=int, default=10)
    parser.add_argument("--normal-vaf", type=float, default=0.02)
    parser.add_argument("--tumor-dna-vaf", type=float, default=0.25)
    parser.add_argument("--tumor-rna-vaf", type=float, default=0.25)
    parser.add_argument("--expression", type=float, default=1)
    parser.add_argument("--max-tsl", type=int, choices=range(1, 6), default=1)
