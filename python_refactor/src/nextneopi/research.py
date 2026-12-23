"""Join the reviewed public survey and one sealed, aggregate-only historical receipt."""

import csv
import json
import re
from collections import Counter
from functools import lru_cache
from io import StringIO
from pathlib import Path

from .method_review import MODULES
from .workflow_catalog import workflow_map

DATA = Path(__file__).with_name("research_data")
LABELS = {
    "VERIFIED_IN_SCOPE": "限定范围通过",
    "INDIRECT_ONLY": "仅有间接证据",
    "EMPTY_CASE": "仅覆盖空结果",
    "MODEL_ONLY": "仅有模型复核",
    "MIXCR_DIFFERENT": "克隆表未通过",
    "TIE_DIFFERENCE": "并列代表有差异",
    "MINOR_NUMERIC": "评分有微差",
    "MINOR_ROWS": "少量行有差异",
}
ADVICE = {
    "INDIRECT_ONLY": "原始链接失效。完整性检查只能支持文件可读，不能确认与原输入完全相同。",
    "EMPTY_CASE": "这次只验证了空表处理，阳性结果的准确性仍缺证据。",
    "MODEL_ONLY": "原任务缺少可比产物。模型复核一致只说明计算可重复，还缺独立参照。",
    "TIE_DIFFERENCE": "核对并列集合及排序规则。区分代表项变化与分类变化，本次归档记录的分类一致。",
    "MINOR_ROWS": "先核对 17 行的链方向及关联字段，再看下游是否引用了这些行。当前记录无法证明没有影响。",
}
METHOD_REPOS = {
    "arriba": "suhrig/arriba", "star_fusion": "STAR-Fusion/STAR-Fusion",
    "fusioncatcher": "ndaniel/fusioncatcher", "optitype": "FRED-2/OptiType", "t1k": "mourisl/T1K",
    "mixcr": "milaboratory/mixcr", "trust4": "liulab-dfci/TRUST4", "imrep": "mandricigor/imrep",
    "salmon": "COMBINE-lab/salmon", "kallisto": "pachterlab/kallisto",
}


def _comment(task, result, notes):
    if task == "pvacseq":
        data = result["comparison"]
        full, filtered = data["all"], data["filtered"]
        return (
            f"I 类全表 {full['changed_rows']:,}/{full['rows_current']:,} 行评分有差异，"
            f"最大绝对差 {full['max_abs']}。筛后 {filtered['changed_rows']}/{filtered['rows_current']} 行有差异，"
            f"最大绝对差 {filtered['max_abs']}。全表跨阈值 {full['threshold_crossing_count']} 行，"
            f"入选集合变化 {data['changed_selection']} 项。按本次筛选规则评估，保留数值差异记录。"
        )
    if result["acceptance"] == "MIXCR_DIFFERENT":
        data = result["comparison"]
        note = ("原表的 98.454% 来自后续单模块记录，与本次整例分开看。"
                if task == "tumor_RNA.mixcr" else "")
        return (f"整例参考 {data['reference']:,} 项，重构 {data['rewrite']:,} 项，"
                f"匹配 {data['TP']:,} 项，读数一致 {data['count']:,} 项。"
                f"{note}按 AIRR 字段定义分别核对克隆、丰度和完整字段。")
    if result["acceptance"] == "VERIFIED_IN_SCOPE":
        return notes[task]
    return ADVICE[result["acceptance"]]


def _sources(repositories, known):
    by_task = {key: [] for key in known}
    index = {}
    for repo in repositories:
        key = repo["id"]
        if (not re.fullmatch(r"[\w-][.\w-]*/[\w-][.\w-]*", key, re.ASCII)
                or key in index or repo["url"] != "https://github.com/" + key
                or repo["source"] != repo["url"] + "#readme"):
            raise ValueError(f"仓库来源不一致 {key}")
        index[key] = repo
        if repo["supplement"]:
            if not repo.get("task_ids"):
                raise ValueError(f"补充仓库未绑定任务 {key}")
            for task in repo["task_ids"]:
                if task not in known or key in by_task[task]:
                    raise ValueError(f"仓库和任务对应关系错误 {key} {task}")
                by_task[task].append(key)
    if len({key.casefold() for key in index}) != len(index):
        raise ValueError("仓库名大小写不同，指向同一来源。")
    if any(repo.get("related") and repo["related"] not in index for repo in repositories):
        raise ValueError("补充调研引用了清单外的关联仓库。")
    return index, by_task


def _insights(tasks):
    groups = {}
    for row in tasks:
        groups.setdefault(row["acceptance"], []).append(row["id"])
    speed = Counter(row["speed"] for row in tasks if row["time_scope"] == "SINGLE_PROCESS")
    scores = next(row for row in tasks if row["id"] == "pvacseq")
    return [
        {"title": "优先核对三份克隆表", "task_ids": groups["MIXCR_DIFFERENT"],
         "text": "三项均有完整字段差异。RNA 整例克隆 F1 为 92.88%，后续单模块记录为 98.454%。两版的分母和证据应各自保留。"},
        {"title": "区分评分误差与入选变化", "task_ids": ["pvacseq"], "text": scores["comment"]},
        {"title": "六项缺少直接对照或阳性样本",
         "task_ids": groups["INDIRECT_ONLY"] + groups["EMPTY_CASE"] + groups["MODEL_ONLY"],
         "text": "三份输入仅做了间接检查，两项只覆盖空结果，一项缺少原任务产物。这些记录不足以证明完整的准确性。"},
        {"title": "两项需追踪差异的下游影响", "task_ids": ["regtools", "protein_matches"],
         "text": "一项有 17 行链方向及关联字段差异。另一项 II 类 66/81 行选择了不同的并列代表，候选和分类一致。"},
        {"title": "只在相同计时口径下比较速度",
         "task_ids": [row["id"] for row in tasks if row["time_scope"] == "SINGLE_PROCESS" and row["speed"] == "慢"],
         "text": f"可单项比较的 {speed.total()} 项中，{speed['不慢']} 项不慢，{speed['慢']} 项较慢。其余项仅有组合时间或缺少同口径基准。"},
    ]


def _load(folder):
    validation = json.loads((folder / "validation.json").read_bytes())
    repos = json.loads((folder / "repositories.json").read_bytes())
    recommendations = json.loads((folder / "recommendations.json").read_bytes())
    notes = json.loads((folder / "review_notes.json").read_bytes())
    known = {node["id"] for node in workflow_map()["tasks"]}
    if set(validation["tasks"]) != known or not validation["source"].startswith("acb2f72e"):
        raise ValueError("任务图、整例和原调研表版本不匹配。")
    index, extra = _sources(repos, known)
    modules = {task: key for key, spec in MODULES.items() for task in spec["tasks"]}
    with (folder / "survey.csv").open(encoding="utf-8-sig", newline="") as handle:
        header, *rows = csv.reader(handle)
    if len(header) != 13:
        raise ValueError("调研表字段数量不符。")
    tasks, seen, original = [], set(), set()
    for number, row in enumerate(rows, 1):
        if len(row) != 13 or row[0] != str(number) or row[2] not in known or row[2] in seen:
            raise ValueError(f"原调研表第 {number} 项无法唯一对应。")
        _, stage, task, label, action, baseline, alternatives, benefit, limitations, usage, *urls = row
        ids = alternatives.split("、")
        links = [link for link in urls if link]
        if (len(set(ids)) != len(ids) or links != [index.get(k, {}).get("url") for k in ids]
                or any(index[k]["supplement"] for k in ids)):
            raise ValueError(f"仓库与原调研表不一致 {task}")
        original.update(ids)
        seen.add(task)
        record = validation["tasks"][task]
        code = record["acceptance"]
        tasks.append({
            "number": number, "id": task, "label": label, "stage": stage, "action": action,
            "baseline": baseline, "alternatives": alternatives, "benefit": benefit, "limitations": limitations,
            "usage": usage, "urls": links, "repo_ids": ids + extra[task], "module": modules.get(task),
            **record, "verified": code == "VERIFIED_IN_SCOPE", "acceptance_label": LABELS[code],
            "comment": _comment(task, record, notes),
        })
    if seen != known or original != {key for key in index if not index[key]["supplement"]}:
        raise ValueError("原调研表缺少任务或仓库。")
    if recommendations.keys() != MODULES.keys():
        raise ValueError("调研建议与已登记模块不匹配。")
    for key, recommendation in recommendations.items():
        primary = next((t for t in tasks if t["id"] == recommendation["focus_task"]), None)
        method = recommendation["preferred"]
        repo = METHOD_REPOS.get(method)
        if (not primary or primary["module"] != key or repo not in primary["repo_ids"]
                or index[repo]["archived"] or method not in {m["id"] for m in MODULES[key]["methods"][1:]}):
            raise ValueError(f"调研建议不可用于当前模块 {key}")
    verified = sum(task["verified"] for task in tasks)
    roles = Counter(repo["role"] for repo in repos if repo["supplement"])
    labels = {"同功能": "同功能方法", "资料校验": "资料校验工具或规范", "结果复核": "结果复核工具"}
    breakdown = "、".join(f"{count} 个{labels.get(role, role)}" for role, count in roles.items())
    return {
        "version": validation["source"][:8], "observed": validation["observed"],
        "source": validation["source"], "file_hashes": validation["file_hashes"],
        "summary": {
            "total": len(tasks), "succeeded": sum(task["execution"] == "SUCCEEDED" for task in tasks),
            "verified": verified, "attention": len(tasks) - verified, "repositories": len(repos),
            "supplements": len(repos) - len(original), "archived": sum(r["archived"] for r in repos),
            "supplement_roles": dict(roles),
        },
        "tasks": tasks, "repositories": repos, "insights": _insights(tasks), "recommendations": recommendations,
        "survey_header": header,
        "methodology": (f"按任务名关联原表的 {len(original)} 个仓库与 acb2f72e 整例验收记录。"
                        f"Codex 查阅公开 GitHub 资料，逐库核对地址与归档状态。补充调研包括 {breakdown}。"
                        "本页只读取历史摘要，未运行候选仓库。通过范围仅限本例已核对的字段。"),
    }


@lru_cache(maxsize=1)
def research():
    return _load(DATA)


def planning_context(module):
    """Only include curated public method notes. Never forward the historical case to a model."""
    data = research()
    repos = {repo["id"]: repo for repo in data["repositories"]}
    tasks = [row for row in data["tasks"] if row["module"] == module]
    methods = {}
    for method in MODULES[module]["methods"]:
        repo = repos.get(METHOD_REPOS.get(method["id"]))
        if repo:
            methods[method["id"]] = {"id": repo["id"], "url": repo["url"], "note": repo["note"]}
    return {
        **data["recommendations"][module],
        "version": data["version"], "task_ids": [row["id"] for row in tasks], "methods": methods,
        "limitations": [row["limitations"] for row in tasks],
        "supplements": sorted({key for row in tasks for key in row["repo_ids"] if repos[key]["supplement"]}),
    }


def _cell(value):
    # Also guard future curated free text when the CSV is opened in a spreadsheet.
    if isinstance(value, str) and value.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def research_csv():
    data = research()
    repos = {repo["id"]: repo for repo in data["repositories"]}
    out = StringIO(newline="")
    writer = csv.writer(out)
    writer.writerow([*data["survey_header"], "整例版本", "归档时间", "执行状态", "验收范围", "历史验收依据", "耗时（秒）",
                     "速度对照", "Codex 复核建议", "补充仓库", "补充证据链接", "各仓库用途与限制", "已归档仓库",
                     "仓库核对日期", "对应编排模块", "Codex 推荐依据", "模块验收重点"])
    for task in data["tasks"]:
        row = [task[key] for key in ("number", "stage", "id", "label", "action", "baseline", "alternatives",
                                     "benefit", "limitations", "usage")]
        row.extend(task["urls"] + [""] * (3 - len(task["urls"])))
        related = [repos[key] for key in task["repo_ids"]]
        extra = [repo for repo in related if repo["supplement"]]
        advice = data["recommendations"].get(task["module"], {})
        cells = [*row, data["version"], data["observed"], task["execution"], task["acceptance_label"],
                 task["evidence"], task["seconds"], task["speed"], task["comment"],
                 "、".join(r["id"] for r in extra), "\n".join(r["source"] for r in extra),
                 "\n".join(f"{r['id']}（{r['origin']}） {r['description']}。{r['note']}" for r in related),
                 "、".join(r["id"] for r in related if r["archived"]),
                 "、".join(sorted({r["checked"] for r in related})),
                 MODULES[task["module"]]["title"] if task["module"] else "",
                 advice.get("reason", ""), advice.get("review_focus", "")]
        writer.writerow(map(_cell, cells))
    return out.getvalue().encode("utf-8-sig")
