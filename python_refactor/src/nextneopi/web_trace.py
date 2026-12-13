"""Summarize published task artifacts for the user-facing workflow view."""

from pathlib import Path

from .application import read_json


STAGES = (
    ("样本与质控", (
        ("reference", "参考资源"), ("intervals", "目标区间"),
        ("reads_tumor", "肿瘤读段"), ("qc_tumor", "肿瘤质控"),
        ("reads_normal", "正常读段"), ("qc_normal", "正常质控"),
    )),
    ("比对与校准", (
        ("align_tumor", "肿瘤比对"), ("markdup_tumor", "肿瘤重复标记"),
        ("bqsr_tumor_1", "肿瘤校准分片 1"), ("bqsr_tumor_2", "肿瘤校准分片 2"), ("bqsr_tumor", "肿瘤校准汇合"),
        ("align_normal", "正常比对"), ("markdup_normal", "正常重复标记"),
        ("bqsr_normal_1", "正常校准分片 1"), ("bqsr_normal_2", "正常校准分片 2"), ("bqsr_normal", "正常校准汇合"),
    )),
    ("变异发现与共识", (
        ("mutect2", "Mutect2 候选"), ("normalize_mutect2", "Mutect2 标准化"),
        ("varscan2", "VarScan2 候选"), ("normalize_varscan2", "VarScan2 标准化"),
        ("consensus", "共识变异"), ("germline", "胚系背景"),
    )),
    ("注释与定相", (("annotate", "变异注释"), ("phase", "定相记录"))),
    ("HLA 与纯度", (
        ("hla_evidence", "HLA 证据"), ("hla_calls", "HLA 分型"),
        ("hla_resolve", "HLA 共识"), ("purity", "肿瘤纯度"),
    )),
    ("候选生成与筛选", (("predict", "新抗原候选"),)),
    ("病例报告", (("report", "病例摘要"),)),
)


def previews(task: str, payload: dict) -> list[dict]:
    if task in {"mutect2", "varscan2", "consensus"} and "variant_ids" in payload:
        return [{"title": "变异列表", "columns": ["变异编号"], "rows": [[value] for value in payload["variant_ids"]]}]
    if task == "annotate" and "annotations" in payload:
        return [{"title": "模拟注释", "columns": ["变异编号", "转录本"], "rows": [
            [entry["variant_id"], entry["transcript"]] for entry in payload["annotations"]
        ]}]
    if task == "phase" and "phases" in payload:
        return [{"title": "模拟定相", "columns": ["变异编号", "定相组"], "rows": [
            [entry["variant_id"], entry["phase_group"]] for entry in payload["phases"]
        ]}]
    if task == "purity" and "value" in payload:
        return [{"title": "模拟肿瘤纯度", "columns": ["纯度"], "rows": [[f"{payload['value']:.0%}"]]}]
    if task == "predict" and "all_ids" in payload:
        columns = ["候选编号"]
        by_id = {entry["id"]: entry for entry in payload.get("candidates", [])}
        if by_id:
            columns = ["候选编号", "来源变异", "演示排序"]
        tables = []
        for title, key in (("筛选前候选", "all_ids"), ("筛选后入选", "filtered_ids")):
            rows = [[value, by_id[value]["variant_id"], by_id[value]["rank"]] if value in by_id else [value]
                    for value in payload[key]]
            tables.append({"title": title, "columns": columns, "rows": rows})
        return tables
    return []


def case_trace(case: dict, attempt_dir: Path, download_base: str) -> list[dict]:
    tasks = {task["task"]: task for task in case["tasks"]}
    stages = []
    for title, definitions in STAGES:
        entries = []
        for name, label in definitions:
            if name not in tasks:
                continue
            task = tasks[name]
            path = (attempt_dir / "tasks" / case["case_id"] / f"{name}.json").resolve()
            record = read_json(path) if path.is_relative_to(attempt_dir) and path.is_file() else None
            entries.append({
                "name": name, "label": label, "state": task["state"], "artifact_status": task["artifact_status"],
                "upstream": list(record.get("parent_execution_ids", {})) if record else [],
                "download": f"{download_base}/{name}" if record else None,
                "tables": previews(name, record.get("payload", {})) if record else [],
            })
        if entries:
            stages.append({"title": title, "tasks": entries})
    return stages
