"""Read the frozen, label-blind Codex predictions. Serving these routes never runs a model."""

import csv
import json
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from io import StringIO

from .research import DATA, _cell, research

CHANGES = {
    "hold": "原通过，盲审未支持",
    "release": "原待核查，盲审支持",
    "both_hold": "均未支持",
    "both_accept": "均支持",
}
DECISIONS = {"supported", "review", "different", "insufficient"}


def _hash(obj):
    value = json.dumps(obj, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    return sha256(value.encode()).hexdigest()


def compare_snapshot(snapshot, history):
    """Compare the predeclared binary split, keeping both sides' native labels and evidence."""
    seal = snapshot["seal"]
    protocol = snapshot["protocol"]
    reference = {task["id"]: task for task in history["tasks"]}
    rows = snapshot["reviews"]
    if (len(rows) != len(reference) or len(rows) != seal["total"]
            or {r["task"] for r in rows} != reference.keys() or len({r["id"] for r in rows}) != len(rows)
            or history["source"] != snapshot["source"] or _hash(protocol) != seal["protocol_sha256"]
            or protocol["collapse"] != {k: "accept" if k == "supported" else "hold" for k in DECISIONS}):
        raise ValueError("盲测任务、来源或分组方式不符。")
    answers = {row["id"]: {k: row[k] for k in ("id", "decision", "reason", "followup", "refs")} for row in rows}
    cards = {row["id"]: row["facts"] for row in rows}
    canonical = json.dumps(cards, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    prompt_hash = sha256((protocol["rubric"] + canonical).encode()).hexdigest()
    index = {"mapping": {row["id"]: row["task"] for row in rows}, "protocol_sha256": seal["protocol_sha256"],
             "request_sha256": prompt_hash, "archive": snapshot["source"],
             "prepared": snapshot["prepared"], "inputs": snapshot["inputs"]}
    if (_hash(answers) != snapshot["canonical_sha256"] or prompt_hash != seal["request_sha256"]
            or _hash(index) != seal["index_sha256"]):
        raise ValueError("盲审答卷、输入或编号发生变化。")
    counts = Counter()
    tasks = []
    for row in rows:
        key = row["task"]
        old = reference[key]
        if (row["previous"] != old["acceptance"] or row["decision"] not in DECISIONS
                or not row["refs"] or not set(row["sources"]) <= snapshot["inputs"].keys()
                or any(type(i) is not int or not 1 <= i <= len(row["facts"]) for i in row["refs"])):
            raise ValueError(f"对照或引用证据不匹配 {key}")
        accepted = row["decision"] == "supported"
        if old["verified"]:
            change = "both_accept" if accepted else "hold"
        else:
            change = "release" if accepted else "both_hold"
        counts[change] += 1
        tasks.append({
            **row, "number": old["number"], "label": old["label"], "stage": old["stage"],
            "original_label": old["acceptance_label"], "original_evidence": old["evidence"],
            "decision_label": snapshot["grades"][row["decision"]], "change": change, "change_label": CHANGES[change],
        })
    summary = {
        "total": len(tasks), **{k: counts[k] for k in CHANGES},
        "original_supported": counts["both_accept"] + counts["hold"],
        "blind_supported": counts["both_accept"] + counts["release"],
        "agree": counts["both_accept"] + counts["both_hold"],
        "changed": counts["hold"] + counts["release"],
        "grades": dict(Counter(r["decision"] for r in rows)),
    }
    return {
        "version": history["version"], "observed": history["observed"], "summary": summary,
        "tasks": sorted(tasks, key=lambda row: row["number"]), "changes": CHANGES, "grades": snapshot["grades"],
        "prepared": snapshot["prepared"], "revealed": snapshot["revealed"], "seal": seal,
        "inputs": snapshot["inputs"], "rubric": protocol["rubric"], "comparison": protocol["comparison"],
    }


@lru_cache(maxsize=1)
def blind_review():
    snapshot = json.loads((DATA / "blind.json").read_bytes())
    notes = json.loads((DATA / "blind_notes.json").read_bytes())
    if (sha256((DATA / "validation.json").read_bytes()).hexdigest() != snapshot["original_sha256"]
            or snapshot["seal"]["answer_sha256"] != notes["answer_sha256"]):
        raise ValueError("复核笔记或历史记录属于另一批次。")
    report = compare_snapshot(snapshot, research())
    known = {t["task"] for t in report["tasks"]}
    if any(not set(note["tasks"]) <= known for note in notes["findings"]):
        raise ValueError("复核笔记含未知任务。")
    changes = {row["task"] for row in report["tasks"] if row["change"] in {"hold", "release"}}
    if changes != notes["checks"].keys():
        raise ValueError("分歧复查记录不完整。")
    for row in report["tasks"]:
        row["recheck"] = notes["checks"].get(row["task"])
    return {**report, "findings": notes["findings"], "projects": notes["projects"]}


def blind_csv():
    report = blind_review()
    out = StringIO(newline="")
    writer = csv.writer(out)
    writer.writerow(["序号", "任务", "名称", "阶段", "匿名编号", "历史结论", "盲审结论", "放行对照",
                     "历史依据", "Codex 理由", "建议复核", "引用序号", "匿名输入", "证据文件", "揭盲后复查",
                     "整例版本", "模型", "封存时间", "首次答卷 SHA-256"])
    for row in report["tasks"]:
        observations = "\n".join(f"{i}. {fact}" for i, fact in enumerate(row["facts"], 1))
        checks = "\n".join(n["text"] for n in report["findings"] if row["task"] in n["tasks"])
        if extra := row["recheck"]:
            checks = f"{extra['text']}（{extra['file']}）"
        cells = [row[k] for k in ("number", "task", "label", "stage", "id", "original_label", "decision_label",
                                   "change_label", "original_evidence", "reason", "followup")]
        cells.extend([", ".join(map(str, row["refs"])), observations, "\n".join(row["sources"]), checks,
                      report["version"], report["seal"]["model"], report["seal"]["sealed"],
                      report["seal"]["answer_sha256"]])
        writer.writerow(map(_cell, cells))
    return out.getvalue().encode("utf-8-sig")
