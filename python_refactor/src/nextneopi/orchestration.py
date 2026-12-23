"""Persistent, local-only sessions for the optional LangGraph extension."""

import json
import re
import sqlite3
from contextlib import closing, contextmanager
from importlib.util import find_spec
from pathlib import Path
from uuid import uuid4

from .agent_decisions import Model
from .application import time_now
from .method_review import MODULES, evidence_template, validate_evidence
from .research import planning_context
from .review_metrics import fingerprint
from .workflow_catalog import workflow_map


class RevisionConflict(Exception):
    """Evidence cannot be attached to a stale or completed plan."""


def available() -> bool:
    try:
        return find_spec("langgraph.graph") is not None and find_spec("langgraph.checkpoint.sqlite") is not None
    except ModuleNotFoundError:
        return False


class Orchestration:
    """Keep checkpoints independent of compute run IDs and the run/resume API."""

    def __init__(self, output: Path, model: Model = None):
        self.folder = output / ".orchestration"
        self.model = model

    def catalog(self) -> dict:
        recent = sorted(self.folder.glob("plan-*/checkpoints.sqlite3"), key=lambda path: path.stat().st_mtime_ns,
                        reverse=True)
        sessions = []
        for db in recent:
            if db.is_symlink() or db.parent.is_symlink():
                continue
            with closing(sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True)) as conn:
                if not conn.execute("SELECT 1 FROM sqlite_master WHERE name='summary'").fetchone():
                    continue  # A plan is being created, or creation was interrupted.
                row = conn.execute("SELECT session FROM summary WHERE id = 1").fetchone()
                if row:
                    sessions.append(json.loads(row[0]))
                    if len(sessions) == 20:
                        break
        return {
            "enabled": available(), "model": str(self.model) if self.model else None,
            "features": ["method_selection", "reference", "review_export", "demo_scenario", "agent_trace"],
            "workflow_map": workflow_map(),
            "modules": [{"id": key, **spec, "research": planning_context(key)} for key, spec in MODULES.items()],
            "sessions": sessions,
        }

    @contextmanager
    def _graph(self, session_id, *, create=False, write=False):
        # Lazy imports preserve the existing pipeline and website without this extra.
        from langsmith import tracing_context

        from .orchestration_graph import SessionSaver, build_graph

        if not re.fullmatch(r"plan-[a-f0-9]{32}", session_id):
            raise LookupError("未找到编排记录。")
        folder = self.folder / session_id
        if create:
            folder.mkdir(mode=0o700, parents=True, exist_ok=False)
        db = folder / "checkpoints.sqlite3"
        if not create and (folder.is_symlink() or db.is_symlink() or not db.is_file()):
            raise LookupError("未找到编排记录。")
        with closing(sqlite3.connect(db, timeout=30, check_same_thread=False)) as conn, tracing_context(enabled=False):
            saver = SessionSaver(conn)
            saver.setup()
            with conn:
                # Only writers on this one plan serialize. Check the revision after taking the lock.
                conn.execute("BEGIN IMMEDIATE" if write else "BEGIN")
                if create:
                    conn.execute("CREATE TABLE summary (id INTEGER PRIMARY KEY, session TEXT NOT NULL)")
                yield build_graph(saver, self.model), {"configurable": {"thread_id": session_id}}, conn

    @staticmethod
    def _publish(conn, view):
        fields = ("id", "module", "title", "goal", "demo", "status", "revision", "updated_at")
        metadata = {key: view[key] for key in fields}
        metadata["scenario"] = view.get("scenario")
        metadata["plan_mode"] = view["plan"]["mode"]
        metadata["review_mode"] = (view.get("review") or {}).get("mode")
        record = json.dumps(metadata, ensure_ascii=False)
        conn.execute("INSERT OR REPLACE INTO summary VALUES (1, ?)", (record,))

    @staticmethod
    def _snapshot(graph, config) -> dict:
        state = graph.get_state(config)
        if not state.values or state.values.get("id") != config["configurable"]["thread_id"]:
            raise RuntimeError("缺少本地检查点。")
        view = dict(state.values)
        view.pop("evidence", None)
        view["template"] = evidence_template(view["plan"], view["demo"], view.get("scenario", "mixed"))
        return view

    def create(self, body: dict) -> dict:
        if set(body) - {"comparisons", "scenario"} != {"module", "goal", "demo"} or type(body["demo"]) is not bool:
            raise ValueError("请指定模块、目标和是否演示。")
        if "scenario" in body and (not body["demo"] or body["scenario"] not in ("mixed", "matched")):
            raise ValueError("只能为演示计划选择内置数据情景。")
        module, goal = body["module"], body["goal"]
        if not isinstance(module, str) or module not in MODULES:
            raise ValueError("未登记的编排模块。")
        if not isinstance(goal, str) or not 1 <= len(goal.strip()) <= 300:
            raise ValueError("请输入 1 至 300 字的分析目标。")
        if "comparisons" in body:
            chosen = body["comparisons"]
            choices = {m["id"] for m in MODULES[module]["methods"][1:]}
            if (not isinstance(chosen, list) or not 1 <= len(chosen) <= len(choices)
                    or any(not isinstance(key, str) or key not in choices for key in chosen)
                    or len(set(chosen)) != len(chosen)):
                raise ValueError("请指定当前模块中不重复的对照方法。")
        session_id = "plan-" + uuid4().hex
        initial = {
            "id": session_id, "module": module, "title": MODULES[module]["title"],
            "demo": body["demo"], "goal": goal.strip(), "created_at": time_now(),
            "comparisons": body.get("comparisons"),
            "scenario": body.get("scenario", "mixed") if body["demo"] else None,
        }
        with self._graph(session_id, create=True, write=True) as (graph, config, conn):
            graph.invoke(initial, config, durability="sync")
            view = self._snapshot(graph, config)
            self._publish(conn, view)
            return view

    def detail(self, session_id: str) -> dict:
        with self._graph(session_id) as (graph, config, _):
            return self._snapshot(graph, config)

    def advance(self, session_id: str, action: str, body: dict) -> dict:
        from langgraph.types import Command

        if action not in ("review", "close"):
            raise LookupError("未找到编排操作。")
        with self._graph(session_id, write=True) as (graph, config, conn):
            current = self._snapshot(graph, config)
            if type(body.get("revision")) is not int:
                raise ValueError("缺少有效的计划版本。")
            if body["revision"] != current["revision"] or current["status"] not in ("awaiting_evidence", "needs_review"):
                raise RevisionConflict("版本已更新或记录已结束，请刷新后查看。")
            expected = {"revision"}
            if action == "review" and not current["demo"]:
                expected.add("evidence")
            if set(body) != expected:
                raise ValueError("提交字段与本次编排要求不符。")
            payload = {"action": action}
            if action == "review":
                if current["demo"]:
                    if current["review"]:
                        raise RevisionConflict("本轮演示已完成。")
                    payload["evidence"] = current["template"]
                else:
                    data = body["evidence"]
                    validate_evidence(current["plan"], data)
                    previous = current["review"]
                    if previous and any(record[k] != previous[k] for k in ("case_id", "scope")
                                        for record in data.values()):
                        raise RevisionConflict("补交结果必须与上一轮的病例和比较口径一致。")
                    if previous:
                        locked = (previous.get("benchmark") or {}).get("sha256")
                        supplied = fingerprint(data["reference"]) if "reference" in data else None
                        if locked != supplied:
                            raise ValueError("复核期间不能变更参考标签或来源。请沿用第一轮的参考，或新建计划。")
                        keys = {key for record in data.values() for key in record["calls"]}
                        if any(row["key"] not in keys for row in previous["rows"]):
                            raise ValueError("补交时请保留上一轮的全部事件。无法评估的记录用 null 标记。")
                    payload["evidence"] = data
            graph.invoke(Command(resume=payload), config, durability="sync")
            view = self._snapshot(graph, config)
            self._publish(conn, view)
            return view
