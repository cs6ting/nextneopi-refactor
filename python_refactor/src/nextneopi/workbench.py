"""Bind a user goal to versioned, anonymous software checks. No analysis runner."""

import json
import math
import re
from collections import Counter
from functools import lru_cache

from .agent_effect import agent_effect
from .blind_review import blind_review
from .codex_review import encode, isolated_codex
from .research import DATA, research

SAMPLE = "复核 BC009 的 67 项历史结果，找出有分歧的任务，看看项目记忆能补回哪些证据。"
STRATEGIES = {
    "compare": "逐项对照摘要与参照，区分主内容差异和附加差异",
    "gaps": "先回查缺失证据，再对照原摘要与新增记录",
    "risk": "先核对超界、增减和空结果，再复核其他任务",
}
INTENTS = {
    "review": "核对全部所选证据，列出需人工处理的分歧",
    "methods": "重点解释比较口径、采用的查证方法及其限制",
    "memory": "重点区分补充证据能解决和仍然不能解决的问题",
    "conflicts": "重点辨别实际不一致、口径差异和证据空缺",
    "threshold": "重点核查数值差异是否越过已给定的边界，不能猜测容差",
}


OUTPUT_CHECKS = {
    "VERIFIED_IN_SCOPE": "一致",
    "MIXCR_DIFFERENT": "未通过",
    "MINOR_ROWS": "局部差异",
    "TIE_DIFFERENCE": "局部差异",
    "MINOR_NUMERIC": "局部差异",
    "MODEL_ONLY": "证据有限",
    "INDIRECT_ONLY": "证据有限",
    "EMPTY_CASE": "证据有限",
}

# Reviewed BC009 exceptions only. A new partial result still needs an impact review.
BC009_NOTES = {
    **{role + step: "仅有数值微差，双端 22/22 项质控判断一致。"
       for role in ("normal_DNA", "tumor_DNA", "tumor_RNA") for step in (".fastqc", ".trimmed.fastqc")},
    "multiqc": "120 项均匹配，新增 9 项。插入长度图最大差 0.0294 个百分点，未改变本例质控结论。",
    "hla_dna": "目标值和覆盖图有微差，6/6 个分型及支持读数一致。",
    "hla_rna": "目标值和覆盖图有微差，6/6 个分型及支持读数一致。",
    "hla": "14 个标签排序不同，影响并列代表名。筛后 II 类候选 24/24 一致。",
    "ascat_inputs": "BAF 方向不同，按互补值核对后最大差约 10⁻¹⁵。最终 4 张表一致。",
    "ascat_corrected": "与官方 3.2.0 校正表最大差 3.89×10⁻¹³。老师未留校正表，最终 4 张表一致。",
    "ascat_segmented": "分段数值最大差约 10⁻¹⁴，分段起点相同。最终 4 张表一致。",
    "ascat": "原始分段有数值微差，图像尺寸不同。拷贝数等 4 张最终表逐字节一致。",
    "sequenza": "5 张表最大差 2.01×10⁻¹³，附图有差异。行数和离散字段一致。",
    "ccf": "110/283 行数值有微差，最大约 10⁻¹⁵。克隆位点 35/35 一致。",
    "immunogenicity": "原程序复算 8/8 个 IGS 评分一致。仅两列上游 BigMHC 评分有微差，最大 2×10⁻⁸。",
    "regtools": "历史表差 1 行、12 格。同一 BAM 下 6,510 行一致，930 个候选键及顺序一致。",
    "pvacseq": "I 类 7 行评分有微差，筛后 32 个候选及发布排名一致。",
    "protein_matches": "评分及克隆概率最大差 10⁻⁷，候选、匹配与分类一致，无已核阈值跨越。",
}


def _timing_verdict(clock, date, observed):
    measured = clock["retest"] if clock["retest"] is not None else clock["full"]
    timed_on = clock["retest_date"] if clock["retest"] is not None else observed
    stale = timed_on < date
    if clock["basis"] == "GROUP_ONLY":
        verdict, reason = "组合参考", "老师版仅有多个作业的组合耗时，不作单项判定。"
    elif clock["basis"] != "SINGLE_PROCESS":
        verdict, reason = "缺可比基准", "缺少同口径的老师版单项计时。"
    elif stale:
        verdict, reason = "缺可比基准", "尚无本版单项计时。"
    elif measured > clock["teacher"]:
        verdict, reason = "慢于原版", "单项耗时超过老师版。"
    else:
        verdict, reason = "通过", "单项耗时不超过老师版。"
    if stale:
        reason += "所列时间为修复前记录。"
    return {"verdict": verdict, "reason": reason, "stale": stale}


def _result_verdict(accuracy, clock, date, observed):
    """Preserve the strict joint release check for existing callers outside the results UI."""
    if accuracy != "一致":
        return accuracy, {
            "未通过": "关键输出有缺失、新增或计数差异",
            "局部差异": "有数值、顺序或部分输出差异",
            "证据有限": "原始输入、对照产物或阳性样本不足",
        }[accuracy]
    timing = _timing_verdict(clock, date, observed)
    if timing["stale"]:
        return "证据有限", "输出复核后尚未重新计时"
    if clock["basis"] != "SINGLE_PROCESS":
        return "证据有限", ("仅有组合计时，缺单项对照" if clock["basis"] == "GROUP_ONLY"
                          else "缺同口径的老师版计时")
    if timing["verdict"] == "慢于原版":
        return "慢于原版", "输出一致，耗时超过老师版"
    return "限定通过", "核对的输出完全一致，单项耗时不超过老师版"


def result_index(report, supplement):
    """Display layer only. Never add a later verdict to anonymous model input or a sealed session."""
    if (supplement["source"] != report["source"]
            or supplement["original"] != report["file_hashes"]["full-status.json"]):
        raise ValueError("专项复核与整例来源不匹配。")
    results = {}
    if set(supplement["times"]) != {row["id"] for row in report["tasks"]}:
        raise ValueError("计时记录与整例任务不匹配。")
    for row in report["tasks"]:
        task = row["id"]
        update = supplement["tasks"].get(task, {})
        retest = "passed" in update
        if retest != task.endswith(".mixcr") or (retest and type(update["passed"]) is not bool):
            raise ValueError(f"单模块复测范围不匹配 {task}")
        accuracy = OUTPUT_CHECKS[row["acceptance"]]
        if retest:
            counts = update["clones"]
            same_counts = (counts["reference"] == counts["reported"] == counts["matched"]
                           == counts["equal_counts"] and not counts["missing"] and not counts["extra"])
            if update["passed"] and not (same_counts and counts["full35"] == counts["reference"]
                                         and counts["matched_files"] == counts["teacher_files"] > 0):
                raise ValueError(f"导出与验收状态矛盾 {task}")
            accuracy = "一致" if update["passed"] else ("局部差异" if same_counts else "未通过")
        elif task == "immunogenicity" and row["acceptance"] == "MODEL_ONLY" and update.get("official_replay"):
            accuracy = "局部差异"
        elif update.get("partial") and accuracy not in ("证据有限", "未通过"):
            accuracy = "局部差异"
        note = BC009_NOTES.get(task) if accuracy == "局部差异" and not retest and (
            update.get("partial") or update.get("official_replay")) else None
        if accuracy == "一致" or note:
            verdict = "通过"
        elif accuracy == "局部差异":
            verdict = "未通过" if retest else "证据有限"
        else:
            verdict = accuracy
        clock = supplement["times"][task]
        teacher = clock["teacher"]
        if (clock["basis"] != row["time_scope"] or (teacher is None) != (clock["basis"] == "MISSING_OR_DIFFERENT")
                or any(n <= 0 or not math.isfinite(n) for n in (clock["full"], teacher, clock["retest"]) if n is not None)
                or abs(clock["full"] - row["seconds"]) > .001
                or (clock["retest"] is None) != (clock["retest_date"] is None)
                or (retest and (clock["retest"] is None or clock["retest_date"] != update["date"]))):
            raise ValueError(f"计时范围或复测日期不匹配 {task}")
        measured = clock["retest"] or clock["full"]
        date = update.get("date", report["observed"][:10])
        category, reason = _result_verdict(accuracy, clock, date, report["observed"][:10])
        results[task] = {
            "category": category,
            "accuracy": accuracy,
            "accuracy_verdict": verdict,
            "accuracy_note": note,
            "accuracy_gap": update.get("gap") if verdict == "证据有限" else None,
            "reason": reason,
            "execution": row["execution"],
            "scope": update.get("scope", "单模块复测" if retest else "整例复查" if update else "历史整例"),
            "version": update.get("version", report["version"]),
            "date": update.get("reviewed_on", date),
            "timing": {**clock, **_timing_verdict(clock, date, report["observed"][:10]),
                       "ratio": teacher / measured if teacher is not None else None},
            "clones": update.get("clones"),
            "evidence": update.get("evidence", row["evidence"]),
            "detail": update.get("detail", row["comment"]),
            "downstream": update.get("downstream"),
            "ref": update.get("ref", "validation.json"),
        }
    if supplement["tasks"].keys() - results.keys():
        raise ValueError("专项复核存在未登记任务。")
    return results


def timing_overview(results, groups):
    """One comparison per common scope. A shared clock never becomes an individual measurement."""
    units = {}
    covered = set()
    for task, row in results.items():
        clock = row["timing"]
        if clock["basis"] == "SINGLE_PROCESS":
            units[task] = dict(tasks=[task], jobs=1, teacher=clock["teacher"], full=clock["full"],
                               scope=clock["scope"], combined=False)
            covered.add(task)
    for key, group in groups.items():
        members = group["tasks"]
        if (not members or len(set(members)) != len(members) or not set(members) <= results.keys()
                or key in units or covered.intersection(members) or group["jobs"] < 1
                or not all(0 < group[f] < math.inf for f in ("teacher", "full"))):
            raise ValueError(f"计时分组范围不匹配 {key}")
        if len(members) > 1 and any(results[t]["timing"]["retest"] is not None for t in members):
            raise ValueError(f"不能用单个成员复测替换组合耗时 {key}")
        covered.update(members)
        units[key] = dict(group, combined=True)
    if any(r["timing"]["basis"] == "GROUP_ONLY" and t not in covered for t, r in results.items()):
        raise ValueError("组合计时缺失")
    for key, unit in units.items():
        members = unit["tasks"]
        first = results[members[0]]["timing"]
        if len(members) == 1 and (abs(first["full"] - unit["full"]) > .001 or
                (first["teacher"] is not None and abs(first["teacher"] - unit["teacher"]) > .001)):
            raise ValueError(f"组合与单项时钟不匹配 {key}")
        stale = any(results[t]["timing"]["stale"] for t in members)
        retest = first["retest"] if len(members) == 1 else None
        measured = retest if retest is not None else unit["full"]
        teacher = unit["teacher"]
        if stale:
            verdict = "待复测"
        elif key == "splice_empty":
            verdict = "仅空例"
        else:
            verdict = "通过" if measured <= teacher else "慢于原版"
        unit.update(retest=retest, retest_date=first["retest_date"] if retest is not None else None,
                    latest=measured, ratio=teacher / measured, verdict=verdict,
                    long=max(teacher, measured) > 1200, stale=stale)
        for task in members:
            clock = results[task]["timing"]
            clock["unit"] = key
            if not unit["combined"]:
                continue
            if clock["basis"] == "MISSING_OR_DIFFERENT":
                clock["basis"] = "GROUP_SHARED"
            status = {"通过": "组合通过", "慢于原版": "组合较慢"}.get(verdict, verdict)
            clock["verdict"] = status
            clock["reason"] = f'按老师 {unit["jobs"]} 个作业与新版 {len(members)} 项整体比较，组内并行时间只计一次。'
            if stale:
                clock["reason"] += "所列时间为修复前记录。"
            if key == "splice_empty":
                clock["reason"] += "本例无候选，不据此判断非空样本速度。"
    return units


@lru_cache(maxsize=1)
def library():
    report, audit, proof = research(), blind_review(), agent_effect()
    supplement = json.loads((DATA / "result_updates.json").read_bytes())
    results = result_index(report, supplement)
    units = timing_overview(results, supplement["groups"])
    gaps = {row["id"]: row for row in proof["tasks"]}
    studies = {r["id"]: r for r in report["tasks"]}
    rows = {}
    for item in audit["tasks"]:
        row = studies[item["task"]]
        if row["number"] != item["number"]:
            raise ValueError("历史任务编号不匹配。")
        rows[item["id"]] = {
            "comparison": results[item["task"]],
            **{k: item[k] for k in ("id", "number", "label", "task", "stage", "facts", "sources",
                                     "original_label", "original_evidence", "change", "decision",
                                     "reason", "followup", "refs")},
            **{k: row[k] for k in ("action", "verified", "baseline", "alternatives", "benefit",
                                    "limitations", "repo_ids", "usage")},
            "trial": {k: gaps[item["id"]][k] for k in ("request", "receipt", "control", "review")}
            if item["id"] in gaps else None,
        }
    return {"rows": rows, "timing_units": units, "version": audit["version"], "grades": audit["grades"], "wall": supplement["wall"],
            "source": proof["checksum"], "recipes": proof["memory"], "strategies": STRATEGIES,
            "repositories": report["repositories"], "intents": INTENTS, "sample": SAMPLE,
            "original": audit["summary"], "observed": report["observed"]}


def interpret(goal, scope, rows):
    """Only local IDs and a fixed vocabulary cross the inference boundary."""
    text = goal.casefold()
    intent = "review"
    for pattern, value in [(r"数值|阈值|误差|容差", "threshold"), (r"方法|仓库|策略|github", "methods"),
                           (r"记忆|补证|补回|回执", "memory"), (r"分歧|冲突|争议|不一致", "conflicts")]:
        if re.search(pattern, text):
            intent = value
            break
    keys = list(rows)
    if scope == "auto":
        found = {key for key, t in rows.items() if key.casefold() in text or t["label"].casefold() in text
                 or re.search(r"(?<![a-z0-9_.])" + re.escape(t["task"].casefold()) + r"(?![a-z0-9_.])", text)}
        numbers = re.findall(r"(?:第\s*|#|节点\s*|编号\s*)(\d{1,3})(?!\d)", text)
        numbers += re.findall(r"(?<!\d)(\d{1,3})\s*号(?:任务|节点)?", text)
        if text.isdecimal():
            numbers.append(text)
        for m in numbers:
            if not 1 <= int(m) <= len(rows):
                raise ValueError("未找到这个节点，请输入 1 到 67 之间的编号。")
            found.update(key for key, t in rows.items() if t["number"] == int(m))
        if any(k.upper() not in rows for k in re.findall(r"(?<![a-z0-9])b\d{3}(?!\d)", text)):
            raise ValueError("未找到该匿名编号，请检查输入。")
        if re.search(r"只看|只查|仅复核|仅看|只复核", text) and found:
            keys = [key for key in rows if key in found]
            scope = "named"
        elif re.search(r"全流程|全量|67\s*项|整例", text):
            scope = "all"
        elif found:
            keys = [key for key in rows if key in found]
            scope = "named"
        elif re.search(r"证据不足|缺证|13\s*项", text):
            scope = "missing"
        elif re.search(r"10\s*项|分歧|争议|冲突", text):
            scope = "conflict"
        elif re.search(r"12\s*项|原.{0,3}待核", text):
            scope = "open"
        elif re.search(r"(?<!\d)3\s*项|补证成功|改判", text):
            scope = "changed"
        elif "rna" in text:
            keys = [key for key, t in rows.items() if "RNA" in t["label"] or t["stage"].startswith("RNA")]
            scope = "named"
        else:
            scope = "all"
    filters = {"missing": lambda t: t["trial"] is not None, "open": lambda t: not t["verified"],
               "conflict": lambda t: t["change"] in {"release", "hold"},
               "changed": lambda t: t["trial"] and t["trial"]["review"]["decision"] == "supported"}
    if scope in filters:
        keys = [k for k in rows if filters[scope](rows[k])]
    elif scope in rows:
        keys = [scope]
    elif scope not in {"named", "all"}:
        raise ValueError("请选择已有任务范围。")
    if not keys:
        raise ValueError("没有匹配的历史记录。")
    return intent, keys


def preview(goal, scope):
    if (not isinstance(goal, str) or not 0 < len(goal.strip()) <= 500
            or not all(c.isprintable() or c in "\n\r\t" for c in goal)
            or not isinstance(scope, str) or scope == "named"):
        raise ValueError("请输入 1 至 500 字的复核目标并选择任务范围。")
    intent, ids = interpret(goal.strip(), scope, library()["rows"])
    return {"intent": intent, "ids": ids}


def _schema(**fields):
    return {"type": "object", "additionalProperties": False, "required": list(fields), "properties": fields}


def _array(schema):
    return {"type": "array", "items": schema}


def _enum(items):
    return {"type": "string", "enum": list(items)}


def _sentence(text, required=True):
    if (not isinstance(text, str) or not text.isprintable() or len(text) > 480 or re.search(r"https?://|[<>]", text)
            or (required and not text.strip())):
        raise ValueError("模型返回的说明不完整。")
    return text.strip()


def _ask(prompt, payload, schema):
    packet = prompt.encode() + encode(payload)
    if re.search(rb"(?i)bc009|[/\\](?:users|data|home|tmp)|https?:|VERIFIED_IN_SCOPE|[a-f0-9]{32}", packet):
        raise ValueError("匿名审核输入中存在标识。")
    raw, seal = isolated_codex(packet, schema)
    return json.loads(raw), seal


def choose(state):
    data = library()
    rows, ids = data["rows"], state["ids"]
    gaps = [key for key in ids if rows[key]["trial"]]
    enabled = state["enabled"]
    if state["engine"] == "archive":
        chosen = {key: rows[key]["trial"]["request"] for key in gaps
                  if rows[key]["trial"]["request"]["recipe"] in enabled}
        return {"strategy": "gaps" if chosen else "compare", "focus": (list(chosen) or ids)[:3],
                "reason": "按原始编号关联盲审和补证记录，保留当时选择的方法及理由。", "choices": chosen,
                "seal": None}
    schema = _schema(strategy=_enum(STRATEGIES), reason={"type": "string"}, focus=_array(_enum(ids)),
                     requests=_array(_schema(id=_enum(gaps or ids), recipe=_enum([*enabled, "skip"]),
                                             why={"type": "string"})))
    payload = {"goal": INTENTS[state["intent"]], "strategies": STRATEGIES, "targets": gaps,
               "memory": {k: data["recipes"][k] for k in enabled}, "cards": {k: rows[k]["facts"] for k in ids}}
    value, seal = _ask(
        "你是软件复现审计的编排 Agent。仅查看匿名观测事实。不要使用工具、访问文件或联网。"
        "为全部 cards 选一种现有验收策略，reason 用一两句通俗中文说明基于哪些观察选择该策略，"
        "focus 选出最值得说明的 1 到 3 个编号，不可重复。"
        "只有 targets 内的编号可回查原回执，requests 必须恰好覆盖 targets，每个编号选一个最匹配的记忆 recipe。"
        "没有合适查法则选 skip。why 用一句简短中文解释需要补查什么。不要预测结论或假设存在其他材料。\n",
        payload, schema)
    focus = value["focus"]
    if (value["strategy"] not in STRATEGIES or not isinstance(focus, list)
            or not 1 <= len(focus) <= 3 or len(set(focus)) != len(focus) or set(focus) - set(ids)):
        raise ValueError("编排超出本次选择范围。")
    choices = {}
    for req in value["requests"]:
        key = req["id"]
        if key not in gaps or key in choices or req["recipe"] not in [*enabled, "skip"]:
            raise ValueError("查证请求超出目录。")
        choices[key] = {"id": key, "recipe": req["recipe"], "why": _sentence(req["why"])}
    if set(choices) != set(gaps):
        raise ValueError("查证请求未覆盖全部可补证项。")
    return {"strategy": value["strategy"], "reason": _sentence(value["reason"]), "focus": focus,
            "choices": choices, "seal": seal}


def collect(state):
    """The archived, hash-checked index can only yield the requested task × recipe pair."""
    rows, plan = library()["rows"], state["plan"]
    found = {}
    for key, request in plan["choices"].items():
        trial = rows[key]["trial"]
        if request["recipe"] == "skip":
            continue
        if request["recipe"] == trial["request"]["recipe"]:
            found[key] = trial["receipt"]
        else:
            found[key] = {"fact": None, "consistent": False, "gap": "该任务没有按所选查法封存的回执。"}
    return found


def _validate_answers(values, cards):
    answers = {}
    for answer in values:
        key = answer["id"]
        refs = answer["refs"]
        if (key not in cards or key in answers or answer["decision"] not in library()["grades"]
                or not isinstance(refs, list) or not refs or len(set(refs)) != len(refs)
                or any(type(i) is not int or i < 1 or i > len(cards[key]) for i in refs)):
            raise ValueError("验收编号或证据引用不合法。")
        answers[key] = {"decision": answer["decision"], "reason": _sentence(answer["reason"]), "refs": refs}
    if set(answers) != set(cards):
        raise ValueError("验收结果未覆盖全部任务。")
    return answers


def assess(state):
    ledger = library()
    cards = {}
    receipts, ids = state["receipts"], state["ids"]
    for key in ids:
        extra = receipts.get(key, {}).get("fact")
        cards[key] = ledger["rows"][key]["facts"] + ([extra] if extra else [])
    if state["engine"] == "archive":
        values = []
        for key in ids:
            row = ledger["rows"][key]
            if row["trial"]:
                row = row["trial"]["review" if key in receipts and receipts[key].get("fact") else "control"]
            values.append(row)
        return {"answers": _validate_answers(values, cards), "seal": None,
                "summary": "逐项读取已封存的判断。可补证的任务按本次选项读取对照组或补证组记录。"}
    schema = _schema(summary={"type": "string"}, reviews=_array(_schema(
        id=_enum(ids), decision=_enum(ledger["grades"]), refs=_array({"type": "integer"}), reason={"type": "string"})))
    plan = state["plan"]
    payload = {"goal": INTENTS[state["intent"]], "strategy": STRATEGIES[plan["strategy"]],
               "重点编号": plan["focus"], "cards": cards}
    text = (
        "你是独立的软件复现验收 Agent。请按照已选策略，独立逐条判断所有匿名 cards。只用给定的观测数字与对照事实。"
        "不要执行计算任务、访问文件、联网或调用工具。不得假设数据来源或补造阈值。"
        "每个编号输出一条 reviews，字段 id、decision、refs、reason。refs 为支持判断的事实序号数组，从 1 开始。"
        "reason 只用一句简洁中文，写明范围。summary 用两句中文说明重要的证据边界和仍需人工关注的事项，不报统计总数。"
        "编号优先级、查证策略和执行成功都不能作为通过依据。\n")
    # Use the sealed rubric, excluding its original response format.
    text += blind_review()["rubric"].split("每个编号只返回")[0] + "\n"
    value, seal = _ask(text, payload, schema)
    return {"answers": _validate_answers(value["reviews"], cards), "seal": seal, "summary": _sentence(value["summary"])}


def summarize(state):
    rows, answers = library()["rows"], state["assessment"]["answers"]
    counts = Counter()
    details = {}
    for key in state["ids"]:
        row, answer = rows[key], answers[key]
        receipt = state["receipts"].get(key, {})
        hit = bool(receipt.get("fact"))
        cited = hit and len(row["facts"]) + 1 in answer["refs"]
        prior = row["decision"] == "supported"
        current = answer["decision"] == "supported"
        backed = current and not prior and cited and receipt["consistent"] is True
        blocked = current and (not prior and not backed or hit and receipt["consistent"] is not True)
        supported = current and not blocked
        status = "guard" if blocked else "gained" if backed else "supported" if supported else "hold"
        details[key] = {"status": status, "hit": hit, "cited": cited, "change": row["decision"] != answer["decision"]}
        counts.update(total=1, supported=int(supported), initial=int(prior), guard=int(blocked),
                      held=int(not supported), gained=int(backed), retrieved=int(hit),
                      disputed=int(prior != row["verified"]), different=int(answer["decision"] == "different"),
                      insufficient=int(answer["decision"] == "insufficient"), review=int(answer["decision"] == "review"),
                      queried=int(key in state["receipts"]), lost=int(prior and not current))
    return {"counts": dict(counts), "details": details}


def precheck(state):
    plan, data = state["plan"], library()
    ids = state["ids"]
    if not set(ids) <= data["rows"].keys() or not set(plan["focus"]) <= set(ids):
        raise ValueError("计划超出复核范围。")
    if any(req["recipe"] not in [*state["enabled"], "skip"] or key not in ids
           for key, req in plan["choices"].items()):
        raise ValueError("计划请求了未启用的记忆。")
    return {"rules": {"facts": sum(len(data["rows"][key]["facts"]) for key in ids),
                      "targets": sum(bool(data["rows"][key]["trial"]) for key in ids)}}
