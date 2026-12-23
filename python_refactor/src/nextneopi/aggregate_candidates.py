"""Summarize scored pVACseq peptides by mutation for the default case report."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import json
from math import inf, isfinite, isnan
from pathlib import Path
from shutil import copyfile
from statistics import median
from struct import Struct

from .hla_ties import PVAC_FIELDS, pvac_group, tie_report
from .candidate_filter import LOCUS, TSL, TSL_ORDER, Settings, load_allele_cutoffs, passes_anchor_check


_SCORE_FLOAT = Struct("=f")
_BINDING = Settings()
_SCORE = "Median MT IC50 Score"
_PERCENTILE = "Median MT Percentile"
_TIERS = ("Pass", "LowExpr", "Anchor", "Subclonal", "Poor", "NoExpr")
_EL_ORDER = ("MHCflurryEL Processing", "MHCflurryEL Presentation", "NetMHCpanEL", "NetMHCIIpanEL",
             "BigMHC_EL", "BigMHC_IM", "DeepImmuno")
_EL_MODELS = tuple(method for method in _EL_ORDER if method != "MHCflurryEL Processing")
_EL_DETAILS = ("EL Method", "EL MT Score", "EL WT Score", "EL Rank Source", "EL Relative Rank")
_DETAILS = (
    "Gene", "AA Change", "Num Passing Transcripts", "Best Peptide", "Best Transcript", "TSL", "Allele",
    "Pos", "Prob Pos", "Num Included Peptides", "Num Passing Peptides", "IC50 MT", "IC50 WT", "%ile MT",
    "%ile WT", "RNA Expr", "RNA VAF", "Allele Expr", "RNA Depth", "DNA VAF", "Tier", "Evaluation",
)


def _numeric(value: str, missing=inf):
    return missing if value in {"", "NA"} else float(value)


def _score(row, column=_SCORE):
    return _SCORE_FLOAT.unpack(_SCORE_FLOAT.pack(_numeric(row[column])))[0]


def _available(row, column):
    try:
        value = float(row.get(column, "NA"))
    except (TypeError, ValueError):
        return None
    return value if isfinite(value) else None


@dataclass(frozen=True, slots=True)
class PresentationEvidence:
    percentile: float | None = None
    wildtype_percentile: float | None = None
    method: str = ""
    score: float | None = None
    wildtype_score: float | None = None
    relative_rank: float | None = None

    @property
    def rank(self):
        if self.percentile is not None:
            return 0, self.percentile
        if self.relative_rank is not None:
            return 1, self.relative_rank
        return 2, inf

    @property
    def source(self):
        if self.percentile is not None:
            return "Model percentile"
        if self.relative_rank is not None:
            return "Within-model score rank"
        return "NA"

    @property
    def available(self):
        return self.percentile is not None or self.relative_rank is not None


_NO_PRESENTATION = PresentationEvidence()


def _el_models(headers, *, splice=False):
    mt = "" if splice else " MT"
    available = tuple(method for method in _EL_MODELS
                      if f"{method}{mt} Score" in headers or f"{method}{mt} Percentile" in headers)
    if not available and f"MHCflurryEL Processing{mt} Score" in headers:
        return ("MHCflurryEL Processing",)
    return available


def _is_el_only(headers, rows, *, splice=False):
    if not _el_models(headers, splice=splice):
        return False
    suffix = " IC50 Score" if splice else " MT IC50 Score"
    binding_columns = [column for column in headers if column.endswith(suffix)]
    return not binding_columns or not any(_available(row, column) is not None for row in rows for column in binding_columns)


def is_el_only_table(source: Path) -> bool:
    """Detect a canonical presentation-only report from the available score columns."""
    with source.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        return _is_el_only(reader.fieldnames or (), reader)


def _el_evidence(rows, methods, metric, *, splice=False):
    """Use model ranks as given; compare raw scores only within a shared model, allele and length."""
    sequence_field = "Epitope Seq" if splice else "MT Epitope Seq"
    mt = "" if splice else " MT"
    populations = defaultdict(dict)
    for row in rows:
        allele, peptide = row["HLA Allele"], row[sequence_field]
        for method in methods:
            if (value := _available(row, f"{method}{mt} Score")) is not None:
                population = populations[method, allele, len(peptide)]
                population[peptide] = max(value, population.get(peptide, value))
    ordered_scores = {group: sorted(population.values()) for group, population in populations.items()}

    evidence = {}
    for row in rows:
        allele, peptide = row["HLA Allele"], row[sequence_field]
        model_values = [(method, value) for method in methods
                        if (value := _available(row, f"{method}{mt} Percentile")) is not None]
        if model_values:
            percentile = min(value for _, value in model_values) if metric == "best" else median(
                value for _, value in model_values)
            method, _ = min(model_values, key=lambda item: (abs(item[1] - percentile), item[1], item[0]))
            wt_values = [_available(row, f"{algorithm} WT Percentile") for algorithm, _ in model_values]
            wt_values = [value for value in wt_values if value is not None]
            wildtype = (_available(row, f"{method} WT Percentile") if metric == "best" else
                        (median(wt_values) if wt_values else None))
            evidence[id(row)] = PresentationEvidence(percentile, wildtype, method,
                                                      _available(row, f"{method}{mt} Score"),
                                                      _available(row, f"{method} WT Score"))
            continue
        percentile_column = f"{'Best' if metric == 'best' else 'Median'}{mt} Percentile"
        if (percentile := _available(row, percentile_column)) is not None:
            method = row.get(f"Best{mt} Percentile Method") if metric == "best" else "Median"
            wt_column = "Corresponding WT Percentile" if metric == "best" else "Median WT Percentile"
            evidence[id(row)] = PresentationEvidence(percentile, _available(row, wt_column), method or "",
                                                      _available(row, f"{method}{mt} Score"),
                                                      _available(row, f"{method} WT Score"))
            continue
        comparable = []
        for method in methods:
            if (value := _available(row, f"{method}{mt} Score")) is not None:
                scores = ordered_scores[method, allele, len(peptide)]
                stronger = len(scores) - bisect_right(scores, value)
                comparable.append((100 * stronger / len(scores), method, value))
        if comparable:
            target = (min(rank for rank, _, _ in comparable) if metric == "best" else
                      median(rank for rank, _, _ in comparable))
            _, method, score = min(comparable, key=lambda item: (abs(item[0] - target), item[0], item[1]))
            evidence[id(row)] = PresentationEvidence(method=method, score=score, relative_rank=target,
                                                      wildtype_score=_available(row, f"{method} WT Score"))
        else:
            evidence[id(row)] = _NO_PRESENTATION
    return evidence


def _transcript_priority(row, settings=_BINDING, *, el_only=False):
    return (row["Biotype"] != "protein_coding", TSL_ORDER[row[TSL]],
            row.get("Problematic Positions", "None") != "None", not el_only and not passes_anchor_check(row, settings))


def _representative(rows, settings=_BINDING, *, presentation=None, ties=None):
    candidates = [row for row in rows if row["Biotype"] == "protein_coding"] or rows
    candidates = [row for row in candidates if TSL_ORDER[row[TSL]] <= settings.max_tsl] or candidates
    candidates = [row for row in candidates if row.get("Problematic Positions", "None") == "None"] or candidates
    if presentation is None:
        candidates = [row for row in candidates if passes_anchor_check(row, settings)] or candidates

    def priority(row):
        score = presentation[id(row)].rank if presentation is not None else _score(row, settings.score)
        return score, TSL_ORDER[row[TSL]], -int(row["Transcript Length"])

    lead = min(candidates, key=priority)
    if ties is not None:
        best = priority(lead)
        ties.extend(row for row in candidates if priority(row) == best)
    return lead


def _included(rows, lead, settings=_BINDING, *, threshold=5000, limit=15, presentation=None):
    def eligible(row):
        return (presentation[id(row)].available if presentation is not None else
                _score(row, settings.score) < threshold)

    by_peptide = defaultdict(list)
    for row in rows:
        if eligible(row):
            by_peptide[row["MT Epitope Seq"]].append(row)
    if len(by_peptide) > limit:
        percentile = _PERCENTILE if settings.metric == "median" else "Best MT Percentile"
        representatives = [_representative(rows, settings, presentation=presentation) for rows in by_peptide.values()]
        representatives.sort(
            key=lambda row: (*_transcript_priority(row, settings, el_only=presentation is not None),
                             presentation[id(row)].rank if presentation is not None else _score(row, settings.score),
                             -int(row["Transcript Length"]),
                             0 if presentation is not None else _score(row, percentile)))
        accepted = {row["MT Epitope Seq"] for row in representatives[:limit]}
    else:
        accepted = by_peptide.keys()
    included = [row for row in rows if row["MT Epitope Seq"] in accepted and eligible(row)]
    if lead not in included:
        included.append(lead)
    return included


def _aggregate_binds(row, settings, presentation=None):
    if presentation is not None:
        if settings.percentile_threshold is None:
            return presentation.available
        return presentation.percentile is not None and presentation.percentile < settings.percentile_threshold
    limit = settings.allele_cutoffs.get(row["HLA Allele"], settings.binding_threshold)
    affinity = _score(row, settings.score) < limit
    if settings.percentile_threshold is None:
        return affinity
    column = _PERCENTILE if settings.metric == "median" else "Best MT Percentile"
    percentile = _score(row, column) < settings.percentile_threshold
    if settings.percentile_strategy == "exploratory":
        return affinity or percentile
    return affinity and percentile


def _tier(lead, purity, settings=_BINDING, *, allele_expression_threshold=2.5, presentation=None):
    expression = _numeric(lead["Gene Expression"], None)
    rna_vaf = _numeric(lead["Tumor RNA VAF"], None)
    dna_vaf = _numeric(lead["Tumor DNA VAF"], 1.0)
    rna_depth = _numeric(lead["Tumor RNA Depth"], 0)
    allele_expression = None if expression is None or rna_vaf is None else expression * rna_vaf
    low_expression = allele_expression is not None and (
        allele_expression > 0 or (expression == 0 and rna_depth > settings.tumor_rna_cov
                                  and rna_vaf > settings.tumor_rna_vaf)
    )
    has_tsl = TSL_ORDER[lead[TSL]] <= settings.max_tsl or lead[TSL] == "Not Supported"
    if _aggregate_binds(lead, settings, presentation) and has_tsl:
        anchor_pass = presentation is not None or passes_anchor_check(lead, settings)
        if allele_expression is None or allele_expression > allele_expression_threshold:
            if dna_vaf >= purity / 4:
                return ("Pass" if anchor_pass else "Anchor"), allele_expression
            if anchor_pass:
                return "Subclonal", allele_expression
        if low_expression and dna_vaf >= purity / 4 and anchor_pass:
            return "LowExpr", allele_expression
    return ("NoExpr" if (expression == 0 or rna_vaf == 0) and not low_expression else "Poor"), allele_expression


def _number_text(value) -> str:
    return "NA" if value is None or value == inf else f"{value:.3f}"


def _metric_number(row, column, *, narrow=False):
    value = _numeric(row.get(column, "NA"), None)
    if value is None:
        return "NA"
    return _SCORE_FLOAT.unpack(_SCORE_FLOAT.pack(value))[0] if narrow else value


def _annotation(row):
    return "-".join(row[column] for column in ("Transcript", "Gene Name", "Mutation", "Protein Position"))


def _peptide_metrics(rows, alleles, binding, presentation, percentile, settings=_BINDING, *, el_ranks=None):
    row = rows[0]
    by_allele = {entry["HLA Allele"]: entry for entry in rows}
    if el_ranks is not None:
        for entry in rows:
            allele = entry["HLA Allele"]
            if el_ranks[id(entry)].rank < el_ranks[id(by_allele[allele])].rank:
                by_allele[allele] = entry
    individual = (
        ("individual_ic50_calls", binding, "IC50 Score"),
        ("individual_ic50_percentile_calls", binding, "Percentile"),
        ("individual_el_calls", presentation, "Score"),
        ("individual_el_percentile_calls", presentation, "Percentile"),
        ("individual_percentile_calls", percentile, "Percentile"),
    )
    failed = [] if el_ranks is not None else [entry["HLA Allele"] for entry in rows if not passes_anchor_check(entry, settings)]
    wildtype = row["WT Epitope Seq"]
    if wildtype == "NA":
        wildtype = {"FS": "FS-NA", "inframe_ins": "INS-NA", "inframe_deletion": "DEL-NA"}.get(row["Variant Type"])
    result = {
        "hla_types": alleles,
        "mutation_position": row["Mutation Position"],
        "problematic_positions": row.get("Problematic Positions", "None"),
        "anchor_fails": ", ".join(failed) if failed else "None",
        "wt_peptide": wildtype,
    }
    for name, algorithms, _ in individual:
        result[name] = {"algorithms": algorithms}
    if el_ranks is not None:
        result["el_evidence"] = {allele: _el_fields(el_ranks[id(entry)]) for allele, entry in by_allele.items()}
    for form in ("MT", "WT"):
        if el_ranks is None:
            result[f"ic50s_{form}"] = [
                _metric_number(by_allele[a], f"Median {form} IC50 Score", narrow=form == "MT")
                if a in by_allele else "X" for a in alleles
            ]
            result[f"percentiles_{form}"] = [
                _metric_number(by_allele[a], f"Median {form} Percentile", narrow=form == "MT")
                if a in by_allele else "X" for a in alleles
            ]
        else:
            field = "percentile" if form == "MT" else "wildtype_percentile"
            result[f"ic50s_{form}"] = ["NA" if allele in by_allele else "X" for allele in alleles]
            result[f"percentiles_{form}"] = [
                _el_number(getattr(el_ranks[id(by_allele[allele])], field)) if allele in by_allele else "X"
                for allele in alleles
            ]
        for name, algorithms, field in individual:
            if el_ranks is not None:
                result[name][form] = {allele: [_el_number(_available(entry, f"{method} {form} {field}"))
                                               for method in algorithms] for allele, entry in by_allele.items()}
                continue
            result[name][form] = {
                a: [_metric_number(entry, f"{method} {form} {field}",
                                   narrow=form == "MT" and field == "Percentile" and method in binding
                                   and method not in {"SMM", "SMMPMBEC"}) for method in algorithms]
                for a, entry in by_allele.items()
            }
    return result


def _el_number(value):
    return "NA" if value is None else value


def _el_fields(evidence):
    return {"method": evidence.method or "NA", "mt_score": _el_number(evidence.score),
            "wt_score": _el_number(evidence.wildtype_score), "rank_source": evidence.source,
            "relative_rank": _el_number(evidence.relative_rank)}


def _mutation_metrics(included, lead, alleles, predictor_headers, settings=_BINDING, *, el_ranks=None):
    by_annotation = defaultdict(dict)
    for row in included:
        by_annotation[_annotation(row)].setdefault(row["MT Epitope Seq"], []).append(row)
    by_peptide_set = defaultdict(list)
    for annotation, peptides in by_annotation.items():
        by_peptide_set[tuple(peptides)].append(annotation)

    summaries = {}
    binding, presentation, percentile = predictor_headers
    for number, annotations in enumerate(by_peptide_set.values(), 1):
        representative = by_annotation[annotations[0]]
        peptides = {sequence: _peptide_metrics(rows, alleles, binding, presentation, percentile, settings,
                                              el_ranks=el_ranks)
                    for sequence, rows in representative.items()}
        def peptide_rank(item):
            sequence, detail = item
            if el_ranks is not None:
                return (detail["problematic_positions"] != "None",
                        min(el_ranks[id(row)].rank for row in representative[sequence]))
            return (detail["problematic_positions"] != "None", detail["anchor_fails"] != "None",
                    min((value for value in detail["ic50s_MT"] if isinstance(value, float)), default=inf))
        transcripts = [(annotation, next(iter(by_annotation[annotation].values()))[0])
                       for annotation in annotations]
        transcripts.sort(key=lambda pair: (pair[1]["Biotype"] != "protein_coding",
                                           TSL_ORDER[pair[1][TSL]], -int(pair[1]["Transcript Length"])))
        expression = [_metric_number(row, "Transcript Expression") for _, row in transcripts]
        summaries[f"Transcript Set {number}"] = {
            "peptides": dict(sorted(peptides.items(), key=peptide_rank)),
            "transcripts": [annotation for annotation, _ in transcripts],
            "transcript_expr": expression,
            "tsl": [int(row[TSL]) if row[TSL].isdigit() else row[TSL] for _, row in transcripts],
            "biotype": [row["Biotype"] for _, row in transcripts],
            "transcript_length": [int(row["Transcript Length"]) for _, row in transcripts],
            "transcript_count": len(transcripts),
            "peptide_count": len(peptides),
            "total_expr": sum(value for value in expression if value != "NA"),
        }
    result = {
        "good_binders": summaries, "sets": list(summaries),
        "transcript_counts": [summary["transcript_count"] for summary in summaries.values()],
        "peptide_counts": [summary["peptide_count"] for summary in summaries.values()],
        "set_expr": [summary["total_expr"] for summary in summaries.values()],
        "DNA VAF": _metric_number(lead, "Tumor DNA VAF"),
        "RNA VAF": _metric_number(lead, "Tumor RNA VAF"),
        "gene_expr": _metric_number(lead, "Gene Expression"),
        "best_peptide_mt": lead["MT Epitope Seq"], "best_peptide_wt": lead["WT Epitope Seq"],
        "best_hla_allele": lead["HLA Allele"],
    }
    if el_ranks is not None:
        result["best_el_evidence"] = _el_fields(el_ranks[id(lead)])
    return result


def _reported_numbers(source: Path, headers):
    import pandas as pd

    columns = [column for column in headers if column.endswith((" IC50 Score", " Percentile"))
               or any(column in {f"{method} MT Score", f"{method} WT Score"} for method in _EL_ORDER)
               or column in {"Tumor DNA VAF", "Tumor RNA VAF", "Tumor RNA Depth", "Gene Expression",
                             "Transcript Expression"}]
    values = pd.read_csv(source, sep="\t", usecols=columns, dtype=float, na_values=("NA", ""),
                         keep_default_na=False, float_precision="high")
    return values.columns, values.itertuples(index=False, name=None)


def write_aggregate_candidates(source: Path, output: Path, *, tumor_purity: float,
                               metrics_output: Path | None = None, allele_cutoffs: Path | None = None,
                               settings: Settings = _BINDING, inclusion_threshold=5000, inclusion_limit=15,
                               allele_expression_threshold=2.5, anchor_contribution_threshold=0.8,
                               el_only: bool | None = None, ties_output: Path | None = None) -> int:
    """Write the mutation-summary TSV from scored inputs and return its row count."""
    if not 0 < tumor_purity <= 1:
        raise ValueError("Tumor purity must be in (0, 1]")
    if inclusion_limit < 1 or inclusion_threshold < 0 or allele_expression_threshold < 0:
        raise ValueError("Invalid pVACseq aggregation thresholds")
    metric = settings.metric.capitalize()
    percentile_column = _PERCENTILE if settings.metric == "median" else "Best MT Percentile"
    wt_percentile = "Median WT Percentile" if settings.metric == "median" else "Corresponding WT Percentile"
    by_mutation, allele_order, lengths = defaultdict(list), {}, set()
    with source.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        headers = reader.fieldnames or ()
        numeric_columns, numeric_rows = _reported_numbers(source, headers) if metrics_output is not None else ((), None)
        for row in reader:
            if numeric_rows is not None:
                row.update((column, "NA" if isnan(value) else value)
                           for column, value in zip(numeric_columns, next(numeric_rows), strict=True))
            key = tuple(int(row[column]) if column in {"Start", "Stop"} else row[column] for column in LOCUS)
            by_mutation[key].append(row)
            allele_order[row["HLA Allele"]] = None
            lengths.add(len(row["MT Epitope Seq"]))
    if el_only is None:
        el_only = _is_el_only(headers, (row for rows in by_mutation.values() for row in rows))
    methods = _el_models(headers) if el_only else ()
    el_ranks = (_el_evidence([row for rows in by_mutation.values() for row in rows], methods, settings.metric)
                if el_only else None)
    alleles = sorted(allele_order)
    if metrics_output is not None:
        cutoffs = load_allele_cutoffs(allele_cutoffs) if allele_cutoffs and not el_only else {}
        binding = [] if el_only else sorted(column.removesuffix(" MT IC50 Score") for column in headers
                                            if column.endswith(" MT IC50 Score")
                                            and not column.startswith(("Best ", "Median ")))
        presentation = [method for method in _EL_ORDER if f"{method} MT Score" in headers
                        or (el_only and f"{method} MT Percentile" in headers)]
        percentile = [method for method in (*binding, *presentation) if f"{method} MT Percentile" in headers]
        metrics = {
            "tumor_purity": tumor_purity, "vaf_clonal": round(tumor_purity / 2, 3),
            "vaf_subclonal": round(tumor_purity / 4, 3), "binding_threshold": settings.binding_threshold,
            "aggregate_inclusion_binding_threshold": inclusion_threshold, "aggregate_inclusion_count_limit": inclusion_limit,
            "trna_vaf": settings.tumor_rna_vaf, "trna_cov": settings.tumor_rna_cov,
            "allele_expr_threshold": allele_expression_threshold, "maximum_transcript_support_level": settings.max_tsl,
            "percentile_threshold": settings.percentile_threshold, "percentile_threshold_strategy": settings.percentile_strategy,
            "use_allele_specific_binding_thresholds": bool(settings.allele_cutoffs), "mt_top_score_metric": metric,
            "wt_top_score_metric": metric, "allele_specific_binding_thresholds": {
                allele: cutoffs[allele] for allele in allele_order if allele in cutoffs
            },
            "allele_specific_anchors": bool(settings.anchor_positions), "alleles": list(allele_order),
            "anchor_contribution_threshold": anchor_contribution_threshold, "epitope_lengths": sorted(lengths),
        }
        if el_only:
            metrics.update(el_only=True, el_methods=list(methods), use_allele_specific_binding_thresholds=False,
                           allele_specific_anchors=False)
    results = []
    tie_groups = {}
    membership = {}
    for key, peptides in sorted(by_mutation.items()):
        if el_ranks is not None:
            peptides = [peptide for peptide in peptides if el_ranks[id(peptide)].available]
            if not peptides:
                continue
        tied = [] if ties_output is not None else None
        lead = _representative(peptides, settings, presentation=el_ranks, ties=tied)
        if tied and len({p["HLA Allele"] for p in tied}) > 1:
            locus = "-".join(map(str, key))
            if locus in membership:
                raise ValueError("Ambiguous aggregate locus ID")
            membership[locus] = pvac_group(tied)
            tie_groups[locus] = [
                {field: p[field] for field in ("HLA Allele", "Index", "MT Epitope Seq", "Transcript")}
                for p in tied
            ]
        evidence = el_ranks[id(lead)] if el_ranks is not None else None
        included = _included(peptides, lead, settings, threshold=inclusion_threshold, limit=inclusion_limit,
                             presentation=el_ranks)
        counts = Counter(allele for allele, _ in {(p["HLA Allele"], p["MT Epitope Seq"]) for p in included})
        annotations = {(p["Transcript"], p["Gene Name"], p["Mutation"], p["Protein Position"]) for p in included}
        passing = {p["MT Epitope Seq"] for p in included
                   if _aggregate_binds(p, settings, el_ranks[id(p)] if el_ranks is not None else None)}
        tier, expression = _tier(lead, tumor_purity, settings, allele_expression_threshold=allele_expression_threshold,
                                 presentation=evidence)
        expression = None if expression is None else round(expression, 3)
        position = lead["Protein Position"]
        aa_change = f"FS{position}" if lead["Variant Type"] == "FS" else position.join(lead["Mutation"].split("/"))
        if evidence is None:
            score = _score(lead, settings.score)
            score_fields = (score, _numeric(lead[settings.wildtype_score]), _score(lead, percentile_column),
                            _numeric(lead[wt_percentile]))
        else:
            score = evidence.rank
            score_fields = (None, None, evidence.percentile, evidence.wildtype_percentile)
        row = ["-".join(map(str, key)), lead["Index"], *(counts.get(allele, "") for allele in alleles),
               lead["Gene Name"], aa_change, len(annotations), lead["MT Epitope Seq"], lead["Transcript"], lead[TSL],
               lead["HLA Allele"], lead["Mutation Position"], lead.get("Problematic Positions", "None"),
               len({p["MT Epitope Seq"] for p in included}), len(passing), *map(_number_text, score_fields),
               _number_text(_numeric(lead["Gene Expression"])),
               _number_text(_numeric(lead["Tumor RNA VAF"])), _number_text(expression),
               _number_text(_numeric(lead["Tumor RNA Depth"])), _number_text(_numeric(lead["Tumor DNA VAF"])),
               tier, "Pending"]
        if evidence is not None:
            row.extend(_el_fields(evidence).values())
        results.append((_TIERS.index(tier), score, -expression if expression is not None else inf,
                        lead["Gene Name"], aa_change, row))
        if metrics_output is not None:
            metrics[row[0]] = _mutation_metrics(included, lead, alleles, (binding, presentation, percentile), settings,
                                                el_ranks=el_ranks)

    score_ranks = {value: rank for rank, value in enumerate(sorted({row[1] for row in results}))}
    expression_ranks = {value: rank for rank, value in enumerate(sorted({row[2] for row in results}))}
    results.sort(key=lambda row: (row[0], score_ranks[row[1]] + expression_ranks[row[2]], row[3], row[4]))
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("ID", "Index", *(allele.removeprefix("HLA-") for allele in alleles), *_DETAILS,
                         *(_EL_DETAILS if el_only else ())))
        writer.writerows(row[-1] for row in results)
    if metrics_output is not None:
        with metrics_output.open("w", encoding="utf-8") as stream:
            json.dump(metrics, stream, indent=2, allow_nan=False)
    if ties_output is not None:
        with ties_output.open("w", encoding="utf-8") as stream:
            report = tie_report(PVAC_FIELDS, membership)
            report.update(selection="first", ordered_ties=tie_groups)
            json.dump(report, stream, indent=2)
    return len(results)


def copy_aggregate_view(assets: Path, destination: Path) -> None:
    """Publish the supplied static pVACview resources alongside the tables."""
    images = ("anchor.jpg", "pVACview_logo.png", "pVACview_logo_mini.png")
    scripts = ("anchor_and_helper_functions.R", "app.R", "custom_ui.R", "neofox_ui.R",
               "server.R", "styling.R", "ui.R")
    web = destination / "www"
    web.mkdir(parents=True, exist_ok=True)
    for name in scripts:
        copyfile(assets / name, destination / name)
    for name in images:
        copyfile(assets / "www" / name, web / name)


def write_aggregate_splice(source: Path, output: Path, *, tumor_purity: float = 0.95,
                            settings: Settings | None = None, inclusion_threshold=5000, inclusion_limit=15,
                            el_only: bool | None = None) -> int:
    """Select and summarize the scored peptides for each splice event index."""
    settings = settings or Settings(file_type="pVACsplice")
    if not 0 < tumor_purity <= 1 or inclusion_threshold < 0 or inclusion_limit < 1:
        raise ValueError("Invalid splice aggregation purity or peptide inclusion limits")
    with source.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = set(reader.fieldnames or ())
        missing = {"Index", "HLA Allele", "Epitope Seq"} - fields
        if missing:
            raise ValueError(f"Missing pVACsplice columns in {source}: {', '.join(sorted(missing))}")
        prefix = "Median" if settings.metric == "median" else "Best"
        percentile = f"{prefix} Percentile"
        affinity = settings.score in fields
        score = settings.score if affinity else percentile if percentile in fields else next(
            (column for column in reader.fieldnames or () if column.endswith(" Score")), None)
        higher_is_better = score != percentile and not affinity
        by_event, alleles = defaultdict(list), set()
        for row in reader:
            by_event[row["Index"]].append(row)
            alleles.add(row["HLA Allele"])
    if el_only is None:
        el_only = _is_el_only(fields, (row for rows in by_event.values() for row in rows), splice=True)
    if score is None and not el_only:
        raise ValueError(f"No splice model-score columns in {source}")
    el_ranks = (_el_evidence([row for rows in by_event.values() for row in rows], _el_models(fields, splice=True),
                              settings.metric, splice=True) if el_only else None)
    alleles = sorted(alleles)

    def number(row, column, missing=inf):
        value = row.get(column) or "NA"
        value = _numeric(value, missing)
        return missing if isinstance(value, float) and isnan(value) else value

    def supported(row):
        value = row.get(TSL) or "NA"
        return value == "Not Supported" or TSL_ORDER.get(value, 6) <= settings.max_tsl

    def score_rank(row):
        if el_ranks is not None:
            return el_ranks[id(row)].rank
        value = number(row, score)
        return -value if higher_is_better and value != inf else value

    def rank(row):
        return (row.get("Biotype", "protein_coding") != "protein_coding", not supported(row),
                row.get("Problematic Positions", "None") not in {"None", "NA", ""},
                score_rank(row), number(row, percentile), -number(row, "Transcript Length", 0))

    def binds(row):
        if el_ranks is not None:
            return _aggregate_binds(row, settings, el_ranks[id(row)])
        threshold = settings.allele_cutoffs.get(row["HLA Allele"], settings.binding_threshold)
        value = number(row, score)
        strength = value <= threshold if affinity else not higher_is_better and value < inf
        if settings.percentile_threshold is None:
            return strength
        ranked = number(row, percentile) <= settings.percentile_threshold
        return strength or ranked if settings.percentile_strategy == "exploratory" else strength and ranked

    def has_score(row):
        if el_ranks is not None:
            return el_ranks[id(row)].available
        return number(row, score) < inf

    result = []
    tiers = ("Pass", "LowExpr", "Subclonal", "Poor", "NoExpr")
    for key, candidates in by_event.items():
        lead = min((row for row in candidates if has_score(row)), key=rank, default=None)
        if lead is None:
            continue
        peptides = {}
        for row in sorted(candidates, key=rank):
            if has_score(row) and (el_only or not affinity or number(row, score) <= inclusion_threshold):
                peptides.setdefault(row["Epitope Seq"], [])
                peptides[row["Epitope Seq"]].append(row)
        included = dict(list(peptides.items())[:inclusion_limit])
        included.setdefault(lead["Epitope Seq"], [lead])
        selected = [row for rows in included.values() for row in rows]
        counts = Counter(allele for allele, _ in {(row["HLA Allele"], row["Epitope Seq"]) for row in selected})
        passing = {row["Epitope Seq"] for row in selected if binds(row)}
        transcript = lead.get("Transcript") or lead.get("Transcript ID") or "NA"
        gene = lead.get("Gene Name") or lead.get("Gene") or "NA"
        junction = lead.get("Junction Name") or lead.get("Junction") or key
        expression = number(lead, "Gene Expression", None)
        rna = number(lead, "Tumor RNA VAF", None)
        rna_depth = number(lead, "Tumor RNA Depth", None)
        dna = number(lead, "Tumor DNA VAF", None)
        allele_expression = expression * rna if expression is not None and rna is not None else None
        low_expr = allele_expression is not None and 0 < allele_expression <= 2.5
        tier = "NoExpr" if expression == 0 or rna == 0 else "Poor"
        if binds(lead) and supported(lead) and tier != "NoExpr":
            tier = "Pass"
            if dna is not None and dna < tumor_purity / 4:
                tier = "Subclonal"
            elif low_expr or (expression is not None and expression < settings.expression):
                tier = "LowExpr"
        el = el_ranks[id(lead)] if el_ranks is not None else None
        values = (key, *(counts.get(allele, "") for allele in alleles), gene, junction, transcript,
                  lead.get(TSL) or "NA", lead["HLA Allele"], lead["Epitope Seq"],
                  len(included), len(passing), _number_text(None if el is not None else number(lead, settings.score)),
                  _number_text(el.percentile if el is not None else number(lead, percentile)), _number_text(expression),
                  _number_text(rna), _number_text(allele_expression), _number_text(rna_depth), _number_text(dna), tier,
                  "Pending", *(_el_fields(el).values() if el is not None else ()))
        result.append((tiers.index(tier), score_rank(lead), -(allele_expression or 0.0), gene, key, values))
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("ID", *(allele.removeprefix("HLA-") for allele in alleles), "Gene", "Junction",
                         "Best Transcript", "TSL", "Allele", "Best Peptide", "Num Included Peptides",
                         "Num Passing Peptides", "IC50", "%ile", "RNA Expr", "RNA VAF", "Allele Expr",
                         "RNA Depth", "DNA VAF", "Tier", "Evaluation", *(_EL_DETAILS if el_only else ())))
        writer.writerows(row[-1] for row in sorted(result))
    return len(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tumor-purity", type=float, required=True)
    parser.add_argument("--metrics-output", type=Path)
    parser.add_argument("--allele-cutoffs", type=Path)
    parser.add_argument("--el-only", action="store_true", default=None)
    arguments = parser.parse_args()
    write_aggregate_candidates(arguments.source, arguments.output, tumor_purity=arguments.tumor_purity,
                               metrics_output=arguments.metrics_output, allele_cutoffs=arguments.allele_cutoffs,
                               el_only=arguments.el_only)
