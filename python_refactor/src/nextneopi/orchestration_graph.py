"""LangGraph nodes for planning and reviewing existing observations, with a human input boundary."""

import re
from typing import TypedDict

from langgraph.checkpoint.sqlite import SqliteSaver
from langgraph.graph import END, START, StateGraph
from langgraph.types import interrupt

from .agent_decisions import Model, decide
from .application import time_now
from .method_review import MODULES, compare
from .research import planning_context
from .review_metrics import revision_changes
from .workflow_catalog import VERSION


class SessionSaver(SqliteSaver):
    """The caller commits checkpoint, resume writes and session summary as a unit."""

    def cursor(self, transaction: bool = True):
        # Keep the saver's thread lock, but defer its default per-cursor commit.
        return super().cursor(transaction=False)


class ReviewState(TypedDict, total=False):
    id: str
    module: str
    title: str
    goal: str
    demo: bool
    scenario: str | None
    comparisons: list[str] | None
    status: str
    revision: int
    created_at: str
    updated_at: str
    plan: dict
    evidence: dict | None
    review: dict | None


def plan_methods(state: ReviewState, model: Model) -> dict:
    spec = MODULES[state["module"]]
    survey = planning_context(state["module"])
    baseline, *alternatives = spec["methods"]
    by_id = {m["id"]: m for m in alternatives}
    goal = state["goal"].casefold()
    named = [key for key, m in by_id.items() if m["label"].casefold() in goal or key in goal]
    one = re.search(r"(?:只|仅)(?:需|要|再|能)?(?:增加|选择|挑选|补充|加入|用|选|加|挑)?\s*[一1][种个项组]"
                    r"|[一1][种个]对照|两种方法|only one", goal)
    all_methods = any(word in goal for word in ("全部", "所有方法", "三种", "三路", "all methods"))
    if state.get("comparisons"):
        mode, chosen, trace = "manual", state["comparisons"], None
    else:
        # Constrain the options themselves. A single choice can represent the complete pair.
        options = {key: f"{m['label']} {m['note']}" for key, m in by_id.items()}
        default = named[0] if named else survey["preferred"]
        if not one:
            options["both"] = "两种对照同时使用，全面检查"
            if all_methods or "全面" in goal or len(named) == len(by_id):
                default = "both"
        if all_methods and not one:
            options = {"both": "同时使用 " + " 和 ".join(m["label"] for m in alternatives)}
        mode, chosen, trace = decide(
            model, "planner", {"baseline": baseline["label"], "goal": state["goal"],
                               "research": {"limitations": survey["limitations"],
                                            "methods": {k: v["note"] for k, v in survey["methods"].items()}}},
            options, [default], state["demo"],
        )
        if chosen == ["both"]:
            chosen = list(by_id)
    methods = [baseline, *(by_id[key] for key in chosen)]
    rationale = f"保留 {baseline['label']} 作为基线。" + "".join(
        f"{m['label']} 用于{m['note']}。" for m in methods[1:])
    if mode == "rules" and not named and chosen == [survey["preferred"]]:
        rationale = "采用已保存的 Codex 调研建议。" + survey["reason"]
    return {
        "plan": {**spec, "methods": methods, "mode": mode, "model": str(model) if model else None,
                 "agent": trace, "rationale": rationale, "research": survey,
                 "workflow_version": VERSION},
        "status": "awaiting_evidence", "revision": 1, "updated_at": time_now(), "review": None,
    }


def await_evidence(state: ReviewState) -> dict:
    # LangGraph re-enters this node on resume. Keep model calls and all writes out of it.
    payload = interrupt({"session": state["id"], "revision": state["revision"]})
    if payload["action"] == "close":
        return {"status": "closed", "revision": state["revision"] + 1, "updated_at": time_now()}
    return {"evidence": payload["evidence"], "status": "comparing"}


def verify(state: ReviewState) -> dict:
    result = compare(state["plan"], state["evidence"])
    if prior := state.get("review"):
        result["change"] = revision_changes(prior, result, state["revision"])
    return {"review": result, "evidence": None}


def review_facts(review: dict) -> list[str]:
    """Send counts as short observations, without event labels or a precomputed verdict."""
    labels = {"shared": "共同检出且取值相同", "single": "单一方法检出", "partial": "部分方法检出",
              "conflict": "取值冲突", "unassessed": "无法评估", "negative": "均未检出"}
    facts = [f"共有 {len(review['rows'])} 项。"]
    facts.extend(f"{label} {n} 项。" for key, label in labels.items() if (n := review["counts"][key]))
    if ref := review.get("benchmark"):
        facts.append(f"{ref['labeled']} 项有参考标签，其中 {ref['common']} 项可以完整对照。")
        if ref["different"]:
            facts.append(f"有 {ref['different']} 项与参考有差异，其中 {ref['shared_mismatch']} 项方法间一致但偏离参考。")
        elif ref["common"] and ref["common"] == len(review["rows"]):
            facts.append("所有方法与参考值完全匹配。")
    return facts


def analyze(state: ReviewState, model: Model) -> dict:
    review = state["review"]
    counts = review["counts"]

    def method_notes(field):
        return "、".join(f"{m['label']} {n} 项" for m in state["plan"]["methods"]
                        if (n := review["by_method"][m["id"]][field]))

    hints = {
        "conflict": "对照取值不同的记录，检查单位、参考版本与原始依据。",
        "unassessed": f"缺少可比结果的方法有 {method_notes('missing')}。请先检查覆盖和适用范围。",
        "single": f"单方法独有记录包括 {method_notes('unique')}。请核查其他方法是否过滤了这些事件。",
        "partial": "逐一核对部分方法未检出的原因，避免用票数替代证据。",
        "negative": "共同未检出只说明当前结果一致，判断检出能力还需要阳性对照。",
        "shared": "用独立参考数据复核共同检出项，排除共享上游偏差。",
    }
    applicable = {key: text for key, text in hints.items() if counts[key] or
                  (key == "unassessed" and method_notes("missing"))}
    reference = review.get("benchmark")
    if reference and reference["shared_mismatch"]:
        applicable = {
            "common_error": f"有 {reference['shared_mismatch']} 项各方法取值一致却与参考不符，先核对来源及共同上游。",
            **applicable,
        }
    if reference and reference["common"] < len(review["rows"]):
        applicable["coverage"] = "指标只使用各方均可评估且有参考标签的记录，注意核查未纳入的部分。"
    if not applicable:
        applicable["empty"] = "两侧均无可比记录。补充有已知结果的独立对照后再评估。"
    # Exclude identifiers, input paths, versions, free text, raw observations and the final decision.
    if reference and reference["common"] == len(review["rows"]) and not reference["different"] and counts["shared"]:
        applicable["shared"] = "共同检出项与所给标签相符。确认标签是否独立后再评估方法效果。"
    topics = {"shared": "观察到一致结果", "common_error": "共同偏差", "conflict": "方法间取值有冲突",
              "single": "单方法独有", "partial": "部分方法未检出", "unassessed": "缺失",
              "negative": "均未检出", "coverage": "覆盖不足", "empty": "无可用证据"}
    context = {"module": state["title"], "facts": review_facts(review)}
    options = {key: topics[key] for key in applicable}
    mode, order, trace = decide(model, "analyst", context, options, list(applicable), state["demo"])
    # Do not let the model suppress a conflicting or missing observation.
    guidance = [applicable[key] for key in dict.fromkeys([*order, *applicable])]
    if focus := state["plan"].get("research", {}).get("review_focus"):
        guidance.append(focus)
    acceptance = check_acceptance(review)
    status = "reviewed" if acceptance["decision"] in ("pass", "agreement_only") else "needs_review"
    return {
        "review": {**review, "mode": mode, "model": str(model) if model else None, "guidance": guidance,
                   "agent": trace, "acceptance": acceptance},
        "revision": state["revision"] + 1, "status": status, "updated_at": time_now(),
    }


def check_acceptance(review: dict) -> dict:
    """Decision refers to this submitted set only. Model text cannot authorize a pass."""
    ref = review["benchmark"]
    total = len(review["rows"])
    reasons = []
    if ref and ref["different"]:
        reasons.append(f"{ref['different']} 项至少有一种方法与参考不符，其中 {ref['shared_mismatch']} 项各方法取值一致。")
    if review["verdict"] == "differences":
        reasons.append("不同方法的检出情况或取值存在分歧。")
    missing = bool(ref and ref["common"] < total)
    if missing:
        reasons.append(f"{total - ref['common']} 项缺少完整的观测或参考标签。")
    if review["verdict"] == "insufficient":
        reasons.append("缺少共同检出的阳性记录，或存在无法评估的项。")
    if review["verdict"] == "differences" or (ref and ref["different"]):
        decision = "review"
    elif missing or review["verdict"] == "insufficient":
        decision = "insufficient"
    elif ref:
        decision = "pass"
        reasons.append(f"{total} 项都有完整观测，方法间取值一致，且与所给标签相符。")
    else:
        decision = "agreement_only"
        reasons.append("仅确认方法间一致，未提供外部参考。")
    return {"decision": decision, "reasons": reasons}


def build_graph(checkpointer, model: Model):
    graph = StateGraph(ReviewState)
    graph.add_node("planner", lambda state: plan_methods(state, model))
    graph.add_node("await_evidence", await_evidence)
    graph.add_node("verify", verify)
    graph.add_node("analyst", lambda state: analyze(state, model))
    graph.add_edge(START, "planner")
    graph.add_edge("planner", "await_evidence")
    graph.add_conditional_edges("await_evidence", lambda s: END if s["status"] == "closed" else "verify")
    graph.add_edge("verify", "analyst")
    graph.add_conditional_edges("analyst", lambda s: "await_evidence" if s["status"] == "needs_review" else END)
    return graph.compile(checkpointer=checkpointer)
