"""Serve a frozen paired comparison. No model client or pipeline is imported here."""

import json
from functools import lru_cache
from hashlib import sha256

from .blind_review import _hash, blind_review
from .research import DATA


def validates_refs(answer, key, size, grades):
    refs = answer["refs"]
    return (answer["id"] == key and answer["decision"] in grades and refs
            and all(type(n) is int and 1 <= n <= size for n in refs) and len(set(refs)) == len(refs))


def comparison(snapshot, memory, blind):
    """Count only changes accompanied by a cited, checked and matching new observation."""
    cohort = {row["id"]: row for row in blind["tasks"] if row["decision"] == "insufficient"}
    checksum = _hash({k: v for k, v in snapshot.items() if k != "content_sha256"})
    seals = snapshot["seals"]
    if (snapshot["content_sha256"] != checksum or snapshot["memory_sha256"] != _hash(memory)
            or snapshot["blind_sha256"] != blind["seal"]["answer_sha256"]
            or any(snapshot[field].keys() != cohort.keys() for field in ("requests", "control", "review", "receipts"))
            or set(seals) != {"control", "plan", "review"} or len({s["model"] for s in seals.values()}) != 1
            or not seals["plan"]["model"]):
        raise ValueError("对照记录与盲审、取证方法或引擎不一致。")
    packets = {"control": {}, "review": {}}
    rows = []
    for key, old in cohort.items():
        request, receipt = snapshot["requests"][key], snapshot["receipts"][key]
        before, after = snapshot["control"][key], snapshot["review"][key]
        fact, n = receipt["fact"], len(old["facts"])
        if (request["id"] != key or request["recipe"] not in memory
                or not validates_refs(before, key, n, blind["grades"])
                or not validates_refs(after, key, n + int(bool(fact)), blind["grades"])
                or (not fact and receipt["consistent"]) or bool(fact) == bool(receipt["gap"])):
            raise ValueError("取证请求、回执或引用超出了本次证据范围。")
        packets["control"][key] = old["facts"]
        packets["review"][key] = old["facts"] + ([fact] if fact else [])
        cited = bool(fact) and n + 1 in after["refs"]
        changed = before["decision"] != after["decision"]
        credit = changed and cited and receipt["consistent"] is True and after["decision"] == "supported"
        rows.append({
            **{k: old[k] for k in ("id", "task", "number", "label", "stage", "facts")},
            "first_reason": old["reason"], "request": request, "receipt": receipt,
            "control": before, "review": after, "changed": changed, "cited": cited, "credit": credit,
        })
    for stage, cards in packets.items():
        prompt = blind["rubric"] + json.dumps(cards, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
        if sha256(prompt.encode()).hexdigest() != seals[stage]["request_sha256"]:
            raise ValueError("模型输入与展示的证据不一致。")
    summary = {
        "total": len(rows), "original_total": blind["summary"]["total"],
        "hits": sum(bool(t["receipt"]["fact"]) for t in rows),
        "before": sum(t["control"]["decision"] == "supported" for t in rows),
        "after": sum(t["review"]["decision"] == "supported" for t in rows),
        "cited": sum(t["cited"] for t in rows), "credited": sum(t["credit"] for t in rows),
        "unchanged_input_changes": sum(t["changed"] and not t["receipt"]["fact"] for t in rows),
    }
    return {"tasks": rows, "summary": summary, "version": blind["version"], "grades": blind["grades"],
            "memory": memory, "seals": seals, "checksum": checksum}


@lru_cache(maxsize=1)
def agent_effect():
    snapshot = json.loads((DATA / "agent_effect.json").read_bytes())
    memory = json.loads((DATA / "project_memory.json").read_bytes())
    return comparison(snapshot, memory, blind_review())
