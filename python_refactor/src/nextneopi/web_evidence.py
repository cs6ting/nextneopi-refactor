"""Build evidence from a published record. No prediction or threshold inference."""

import csv
from decimal import Decimal, InvalidOperation
from math import isfinite

from .evidence_tables import identity_fields, membership, tables_for
from .hla_ties import candidate_key
from .original_report import BRANCHES, MIX_BRANCHES, OriginalReport

BRANCH_NAMES = {name: label for name, label, *_ in (*BRANCHES, *MIX_BRANCHES)}
STATUS = {
    "retained": "已入选",
    "excluded": "未入选",
    "ambiguous": "同一标识有重复记录，无法判断这一条是否入选",
    "unknown": "缺少筛后表或完整的关联字段，无法判断是否入选",
}
ORIGIN = {
    "Gene Name": "基因", "Symbol": "基因", "Fusion": "融合事件", "Transcript": "转录本",
    "Ensembl Gene ID": "基因 ID", "Chromosome": "染色体", "Start": "起点", "Stop": "终点",
    "Reference": "参考碱基", "Variant": "变异", "Positions": "位置", "Variant Type": "变异类型",
    "Variant_Type": "变异类型", "HGVSc": "转录本变异", "HGVSp": "蛋白变异", "Index": "变异索引",
    "Breakpoint1": "断点 1", "Breakpoint2": "断点 2", "MT Epitope Seq": "短肽", "Peptide": "短肽",
    "Fusion_Peptide": "短肽", "HLA Allele": "HLA", "HLA_Type": "HLA", "BestAllele": "首选 HLA",
}
SUPPORT = {
    "Tumor DNA Depth": "肿瘤 DNA 深度", "Tumor DNA VAF": "肿瘤 DNA VAF",
    "Tumor RNA Depth": "肿瘤 RNA 深度", "Tumor RNA VAF": "肿瘤 RNA VAF",
    "Normal Depth": "正常样本深度", "Normal VAF": "正常样本 VAF", "Gene Expression": "基因表达量",
    "Transcript Expression": "转录本表达量", "CCF": "CCF", "Avg_TPM": "平均表达量 (TPM)",
    "Gene1_TPM": "基因 1 表达量 (TPM)", "Gene2_TPM": "基因 2 表达量 (TPM)",
    "Split_Reads1": "分裂读段 1", "Split_Reads2": "分裂读段 2", "Discordant_Reads": "异常配对读段",
    "Confidence": "融合置信度",
}
SCORES = {
    "Median MT IC50 Score": "中位 IC50 (nM)", "IC50": "IC50 (nM)", "Best MT Percentile": "最佳百分位",
    "Median MT Percentile": "中位百分位", "Best MT IC50 Score Method": "最佳 IC50 方法",
    "Best MT IC50 Score": "最佳 IC50 (nM)", "Rank": "Rank", "%Rank_best": "最佳排名百分比",
    "mt_munis_score": "MUNIS 突变型", "wt_munis_score": "MUNIS 野生型", "score_diff": "MUNIS 分差",
}
# Limit model field names to the published schema, never arbitrary table headers.
for model in ("BigMHC_IM", "MHCflurryEL Processing", "MHCflurryEL Presentation", "MHCflurry", "MHCnuggetsI",
              "MHCnuggetsII", "NetMHCpan", "NetMHCpanEL", "NetMHCIIpan", "NetMHCIIpanEL", "DeepImmuno"):
    for suffix in ("MT Score", "WT Score", "MT IC50 Score", "MT Percentile"):
        SCORES[f"{model} {suffix}"] = f"{model} {suffix}"

QC_FIELDS = {
    "after_filtering_q30_rate": "筛后 Q30", "total_sequences": "序列数",
    "mapped_passed_pct": "比对占比", "median_coverage": "覆盖深度中位数",
    "mean_coverage": "平均覆盖深度",
}
ROLES = {"tumor_DNA": "肿瘤 DNA", "normal_DNA": "正常 DNA", "tumor_RNA": "肿瘤 RNA"}
MISSING = ("", "-", "NA", "N/A", "nan", ".")


def fact(label, value, source):
    return {"label": label, "value": str(value), "source": source}


def section(key, title, items):
    return {"id": key, "title": title, "items": items}


def fields_from(row, columns, source):
    return [dict(fact(label, row[key], source), column=key) for key, label in columns.items()
            if row.get(key, "") not in MISSING]


def sample_quality(report: OriginalReport) -> list[dict]:
    """Keep case-level context separate. Never match an adjacent case by prefix."""
    output = []
    for record in report.summary["qc"]:
        role = record["role"]
        name = f"{report.case}_{role}_fastp.json"
        output.append(fact(f"{ROLES[role]} 筛后 Q30", f'{record["q30"]:.2%}',
                           f"{name} · summary.after_filtering.q30_rate"))
    path = report.file("pipeline_info/QC/multiqc_data/multiqc_general_stats.txt")
    if path:
        samples = {f"{report.case}_{role}": label for role, label in ROLES.items()}
        samples[report.case] = "病例"
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for number, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
                role = samples.get(row.get("Sample"))
                if not role:
                    continue
                for name, raw in row.items():
                    metric = QC_FIELDS.get((name or "").rsplit(".", 1)[-1].rsplit("-", 1)[-1])
                    if not metric or not raw:
                        continue
                    try:
                        if not isfinite(float(raw)):
                            continue
                    except ValueError:
                        continue
                    output.append(fact(f"{role} {metric}（原值）", raw, f"{path.name} · 第 {number} 条 · {name}"))
    return output


def tie_facts(report, branch, row):
    if branch not in report.hla_reports:
        return []
    ties, index = report.hla_reports[branch]
    identifier = index.get(candidate_key(row, ties["candidate_fields"]))
    if identifier is None:
        return []
    group = ties["groups"][identifier]
    source = f"hla-ties.json · {identifier}"
    return [fact("并列 HLA（原始顺序）", " · ".join(group["ordered_alleles"]), source),
            fact("组内代表", group["representative"], source)]


def _comparison(report, other, branch, kind, row, status, unique, source):
    target = tables_for(other, branch)
    table = target.get(kind)
    if not table or table.fields != identity_fields(report, branch):
        return [fact("可比性", "缺少同一分支、范围或标识字段的对照表", "对照版文件清单")]
    matched = table.matches(row)
    if matched is None or not unique or len(matched) > 1:
        return [fact("可比性", "标识不完整或有重复，未逐条比较", f"对照版 · {table.source()}")]
    if not matched:
        if kind == "filtered" and "all" in target:
            all_matches = target["all"].matches(row)
            if all_matches:
                provenance = f"当前版 · {source} / 对照版 · {target['all'].source()}、{table.source()}"
                return [fact("入选状态（对照 → 当前）", "未入选 → 已入选", provenance)]
        note = "对照版筛后表未匹配" if kind == "filtered" else "对照版全量表未匹配"
        return [fact("对照记录", note, f"对照版 · {table.source()}")]
    other_row = table.read(matched[0])
    provenance = f"当前版 · {source} / 对照版 · {table.source(matched[0])}"
    prior, _ = membership(target, other_row, kind)
    items = [fact("入选状态（对照 → 当前）", f"{STATUS[prior]} → {STATUS[status]}", provenance)]
    changed = []
    count = 0
    for name, label in SCORES.items():
        if name not in row or name not in other_row:
            continue
        try:
            before, after = Decimal(other_row[name]), Decimal(row[name])
            if not (before.is_finite() and after.is_finite()):
                continue
            diff = abs(after - before)
        except InvalidOperation:
            continue
        count += 1
        if diff:
            changed.append(fact(label, f"{before} → {after}（绝对差 {diff}）", f"{provenance} · {name}"))
    if count:
        items.append(fact("可比数值字段", f"{count} 项中有 {len(changed)} 项差异", provenance))
    return items + changed


def published_evidence(report: OriginalReport, branch: str, kind: str, number: int,
                       other: OriginalReport | None = None) -> dict:
    tables = tables_for(report, branch)
    table = tables[kind]
    row = table.read(number)
    source = table.source(number)
    status, hits = membership(tables, row, kind)
    selection = [fact("入选状态", STATUS[status], source)]
    for key, label in (("all", "全量表"), ("filtered", "筛后表")):
        matches = hits.get(key)
        if matches is not None:
            ordinal = matches[0] if len(matches) == 1 else None
            selection.append(fact(label, f"同一标识匹配 {len(matches)} 条", tables[key].source(ordinal)))
    selection += fields_from(row, {"Filter Reason": "筛选原因", "Filter Status": "原表筛选状态"}, source)
    origin = fields_from(row, ORIGIN, source)
    support = fields_from(row, SUPPORT, source)
    scores = fields_from(row, SCORES, source)
    ties = tie_facts(report, branch, row)
    qc = sample_quality(report)
    limitations = []
    if not any(entry["label"] == "筛选原因" for entry in selection):
        limitations.append("文件未记录逐步筛选原因，不能从最终分数反推具体规则。")
    if not support:
        limitations.append("此记录没有可显示的读段或表达支持字段。")
    if status == "ambiguous" or any(indices and len(indices) > 1 for indices in hits.values()):
        limitations.append("同一标识对应多条记录，不能唯一关联两张表中的具体行。")
    if kind == "filtered" and hits.get("all") == []:
        limitations.append("筛后表中有此记录，但在全量表中未找到同一标识。")
    if "all" not in tables or "filtered" not in tables:
        limitations.append("全量表或筛后表缺失，无法核对两张表的成员关系。")
    sections = [section("selection", "筛选记录", selection), section("origin", "候选来源", origin),
                section("support", "读段与表达支持", support), section("scores", "原表评分", scores),
                section("ties", "HLA 并列记录", ties), section("quality", "样本质控（病例级）", qc)]
    title = " · ".join(str(item["value"]) for item in origin if item["label"] in ("基因", "融合事件", "短肽"))
    notes = {"retained": "该候选出现在筛后表中。", "excluded": "该候选只出现在全量表中。"}
    decision = {"retained": "为什么入选？", "excluded": "为什么没有入选？"}
    questions = [decision.get(status, "能确认入选状态吗？"), "这条记录来自哪里？"]
    result = {
        "case_id": report.case, "title": title or f"候选记录 {number}", "demo": False,
        "branch": BRANCH_NAMES[branch], "status": status, "summary": notes.get(status, STATUS[status] + "。"),
        "sections": [part for part in sections if part["items"]], "limitations": limitations, "questions": questions,
    }
    if support:
        questions.append("有哪些读段和表达证据？")
    if scores:
        questions.append("有哪些评分？")
    if other:
        if report.case != other.case:
            raise ValueError("Cannot compare different cases")
        unique = len(hits.get(kind) or []) == 1
        result["comparison"] = {"title": "同病例版本对照", "items": _comparison(
            report, other, branch, kind, row, status, unique, source)}
        questions.insert(1, "与对照版有什么差异？")
    return result


def demo_evidence(case: str, attempt: str, candidate: dict, tasks: dict, kept_count: int) -> dict:
    """Only follow identifiers recorded by the selected published demo attempt."""
    name = candidate["id"]
    kept = candidate["passed"]
    number = candidate.get("rank")
    variant = candidate.get("variant_id")
    status = "retained" if kept else "excluded"
    decision = "demo_canonical_filtered.tsv"
    selection = [fact("入选状态", STATUS[status], decision), fact("演示轮次", attempt, "summary.json"),
                 fact("模拟保留数", kept_count, decision)]
    origin = [fact("候选编号", name, "demo_canonical_all.tsv")]
    if number is not None:
        selection.append(fact("演示排名", number, "predict.json · rank"))
    if variant:
        origin.append(fact("来源变异", variant, "predict.json · variant_id"))
        for record in tasks.get("annotate", {}).get("annotations", []):
            if record["variant_id"] == variant:
                origin.append(fact("模拟转录本", record["transcript"], "annotate.json · transcript"))
        for record in tasks.get("phase", {}).get("phases", []):
            if record["variant_id"] == variant:
                origin.append(fact("模拟定相组", record["phase_group"], "phase.json · phase_group"))
        for key, label in (("mutect2", "Mutect2"), ("varscan2", "VarScan2"), ("consensus", "共识表")):
            if variant in tasks.get(key, {}).get("variant_ids", []):
                origin.append(fact(f"{label} 模拟记录", variant, f"{key}.json · variant_ids"))
    summary = f"第 {attempt} 轮模拟筛选中，该候选{STATUS[status]}。"
    if number is not None and (number <= kept_count) == kept:
        summary = f"本轮模拟保留前 {kept_count} 条。该候选排名第 {number}，{STATUS[status]}。"
    return {
        "case_id": case, "title": name, "branch": "常规候选 · 演示", "demo": True,
        "status": status, "summary": summary,
        "sections": [section("selection", "模拟筛选", selection), section("origin", "模拟来源", origin)],
        "limitations": ["演示数据按配置的候选数和保留数生成，没有真实测序证据或预测分数。"],
        "questions": ["为什么入选？" if kept else "为什么没有入选？", "来自哪条变异？", "模拟转录本是什么？"],
    }
