"""Local comparison of normalized observations. No caller execution or truth inference."""

import re
from math import isfinite

from .review_metrics import benchmark, fingerprint


# Only these descriptors can be selected by the planner. The first is the baseline.
def _module(title, tasks, scope, limitation, *methods, numeric=False):
    return {
        "title": title, "tasks": tasks, "scope": scope, "limitation": limitation, "numeric": numeric,
        "methods": [{"id": key, "label": label, "note": note} for key, label, note in methods],
    }


MODULES = {
    "fusion": _module(
        "融合事件", ["rna_chimeric", "arriba_native_evidence"],
        "按方向一致的融合事件编号比较标准化断点标签。",
        "部分方法共用 STAR 比对。基因对相同仍需核查断点。",
        ("arriba", "Arriba", "保留基线事件和断点"),
        ("star_fusion", "STAR-Fusion", "对照另一套融合检测与过滤规则"),
        ("fusioncatcher", "FusionCatcher", "从另一种检测方法补查有争议的融合事件")),
    "hla": _module(
        "HLA 分型", ["hla_dna", "hla_hd_dna", "hla"],
        "按共有位点比较同一分辨率、已排序的分型标签。",
        "请统一参考库和分辨率。工具不支持的位点记为无法评估。",
        ("optitype", "OptiType", "DNA I 类基线"),
        ("hla_hd", "HLA-HD", "对照现有 DNA 分型结果"),
        ("t1k", "T1K", "以另一种模型复核共有位点")),
    "repertoire": _module(
        "RNA 免疫组库", ["tumor_RNA.mixcr"],
        "按统一的链与克隆编号比较同单位的链内丰度。",
        "仅用于 RNA。检出和丰度分别核对，覆盖不足不能视为未检出。",
        ("mixcr", "MiXCR", "克隆检出与丰度基线"),
        ("trust4", "TRUST4", "对照另一种 RNA 组装方法"),
        ("imrep", "ImReP", "补充常规 RNA 数据的克隆检出结果"), numeric=True),
    "expression": _module(
        "基因表达", ["rna_expression_alignment", "rna_expression", "expression_table"],
        "按同版基因编号比较统一汇总到基因层面的 TPM。",
        "转录本分配和有效长度会改变数值。精确差异不代表生物学显著性。",
        ("gene_tpm", "基因计数", "现有外显子重叠计数基线"),
        ("salmon", "Salmon", "对照转录本分配后汇总到基因的结果"),
        ("kallisto", "kallisto", "复核另一种转录本定量结果"), numeric=True),
}
MAX_KEYS = 500
KEY = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:+/-]{0,119}")
_DEMO_INDEX = {method["id"]: i for module in MODULES.values() for i, method in enumerate(module["methods"])}


def evidence_template(plan: dict, demo: bool, scenario: str | None = "mixed") -> dict:
    """One example per method. Leave real inputs blank so fixtures cannot get promoted."""
    examples = (
        [[8.2, 1.2, 3.8, None], [8.2, False, 3.7, 1.0], [8.2, False, 3.6, 1.0]]
        if plan["numeric"] else
        [["A", "B", "C", None], ["A", False, "D", "E"], ["A", False, "C", "E"]]
    )
    evidence = {}
    for method in plan["methods"]:
        # The same method must retain the same synthetic observations in every subset and order.
        calls = {}
        if demo:
            sample = examples[_DEMO_INDEX[method["id"]]]
            calls = {f"DEMO-{i}": v for i, v in enumerate(sample, 1)}
        evidence[method["id"]] = {
            "case_id": "DEMO" if demo else "", "scope": "DEMO" if demo else "",
            "version": "demo" if demo else "", "calls": calls,
        }
    if demo:
        # Both scenarios use exactly the same labels. Only the method observations change.
        expected = [8.1, 1.2, 3.7, 1.0] if plan["numeric"] else ["T", "B", "D", "E"]
        labels = {f"DEMO-{i}": v for i, v in enumerate(expected, 1)}
        if scenario == "matched":
            for record in evidence.values():
                record["calls"] = labels.copy()
        evidence["reference"] = {
            "case_id": "DEMO", "scope": "DEMO", "source": "内置合成标签", "version": "demo-v1",
            "calls": labels,
        }
    return evidence


def _label(value, limit=100):
    return isinstance(value, str) and 0 < len(value) <= limit and value == value.strip() and value.isprintable()


def validate_evidence(plan: dict, evidence: dict) -> None:
    if not isinstance(evidence, dict) or set(evidence) - {"reference"} != {m["id"] for m in plan["methods"]}:
        raise ValueError("请按计划提供每种方法的结果，不能增删或替换方法。")
    scopes, keys = set(), set()
    for name, record in evidence.items():
        fields = {"case_id", "scope", "version", "calls"}
        if name == "reference":
            fields.add("source")
            if not isinstance(record, dict) or not _label(record.get("source"), 200):
                raise ValueError("参考标签必须标明来源 source。")
        if (not isinstance(record, dict) or set(record) != fields
                or not isinstance(record["calls"], dict)):
            raise ValueError("每种方法都需要 case_id、scope、version 和 calls。")
        if not all(_label(record[k]) for k in ("case_id", "scope", "version")):
            raise ValueError("病例、比较口径和版本须为 1 至 100 字的有效标签。")
        if record["case_id"] == "DEMO" or record["scope"] == "DEMO" or record["version"] == "demo":
            raise ValueError("请勿将演示记录导入正式对照。")
        scopes.add((record["case_id"], record["scope"]))
        for key, value in record["calls"].items():
            if not isinstance(key, str) or not KEY.fullmatch(key):
                raise ValueError("事件编号须以字母或数字开头，最长 120 字符。")
            keys.add(key)
            if value is False or value is None:
                continue
            if plan["numeric"]:
                if type(value) not in (int, float) or not 0 <= value <= 2**53 - 1 or not isfinite(value):
                    raise ValueError("定量结果须为有限非负数，未检出用 false，无法评估用 null。")
            elif not _label(value, 200):
                raise ValueError("分类结果须为 1 至 200 字的标签，未检出用 false，无法评估用 null。")
    if len(scopes) != 1:
        raise ValueError("不同病例或不同口径的结果不能合并。")
    if len(keys) > MAX_KEYS:
        raise ValueError(f"一次最多比较 {MAX_KEYS} 个事件。")


def compare(plan: dict, evidence: dict) -> dict:
    """Missing keys never mean negative. Classify exact observations, never infer accuracy."""
    methods = [m["id"] for m in plan["methods"]]
    first = evidence[methods[0]]
    keys = sorted({key for result in evidence.values() for key in result["calls"]})
    rows = []
    by_method = {name: {"missing": 0, "unique": 0} for name in methods}
    counts = dict.fromkeys(("shared", "single", "partial", "conflict", "negative", "unassessed"), 0)
    for key in keys:
        values = {method: evidence[method]["calls"].get(key) for method in methods}
        observed = [v for v in values.values() if v is not False and v is not None]
        for name, value in values.items():
            if value is None:
                by_method[name]["missing"] += 1
        if len(set(observed)) > 1:
            # A third method with no coverage must not hide two discordant observations.
            status = "conflict"
        elif None in values.values():
            status = "unassessed"
        elif not observed:
            status = "negative"
        elif len(observed) == len(methods):
            status = "shared"
        elif len(observed) == 1:
            status = "single"
            name = next(method for method, value in values.items() if value is not False)
            by_method[name]["unique"] += 1
        else:
            status = "partial"
        counts[status] += 1
        rows.append({"key": key, "status": status, "values": values})
    differences = counts["single"] + counts["partial"] + counts["conflict"]
    if differences:
        verdict = "differences"
    elif not counts["shared"] or counts["unassessed"]:
        verdict = "insufficient"
    else:
        verdict = "agreement"
    reference = evidence.get("reference")
    comparison = benchmark(plan, rows, reference) if reference else None
    return {
        "case_id": first["case_id"], "scope": first["scope"],
        "benchmark": comparison, "evidence_sha256": fingerprint(evidence), "policy_version": "comparison-v2",
        "versions": {m: evidence[m]["version"] for m in methods},
        "verdict": verdict, "counts": counts, "rows": rows, "by_method": by_method,
        "summary": (f"共 {len(rows)} 项，检出且取值相同 {counts['shared']} 项，有差异 {differences} 项，"
                    f"均未检出 {counts['negative']} 项，无法评估 {counts['unassessed']} 项。"
                    + ("参考标签另行核对，未确认其独立性。" if comparison else "仅评价方法间一致性，未核验独立真值。")),
    }
