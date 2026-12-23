"""Local, resumable LangGraph stages for historical review, isolated from workflow submission."""

import json
import re
from pathlib import Path
from subprocess import SubprocessError
from threading import Lock, Thread
from typing import TypedDict
from uuid import uuid4

from .codex_review import encode, now
from .workbench import assess, choose, collect, library, precheck, preview, summarize

STAGES = ("scope", "plan", "rules", "receipts", "assessment", "result")
ACTIVE = {"working", "pausing"}


class Review(TypedDict, total=False):
    ids: list[str]
    intent: str
    engine: str
    enabled: list[str]
    plan: dict
    rules: dict
    receipts: dict
    assessment: dict
    result: dict


def graph(start):
    from langgraph.graph import END, START, StateGraph

    flow = StateGraph(Review)
    steps = {"plan": choose, "rules": lambda state: precheck(state)["rules"], "receipts": collect,
             "assessment": assess, "result": summarize}
    prior = START
    for name in STAGES[STAGES.index(start):]:
        def run(state, key=name):
            return {key: steps[key](state)}

        flow.add_node(name, run)
        flow.add_edge(prior, name)
        prior = name
    flow.add_edge(prior, END)
    return flow.compile()


class ReviewDesk:
    def __init__(self, root: Path, live=False):
        self.directory = root / ".review-desk"
        self.live = live
        self.lock = Lock()
        self.busy = set()

    def _path(self, key):
        if not isinstance(key, str) or not re.fullmatch("[0-9a-f]{32}", key):
            raise ValueError("任务编号不合法。")
        return self.directory / (key + ".json")

    def _write(self, data):
        self.directory.mkdir(mode=0o700, parents=True, exist_ok=True)
        data["updated"] = now()
        path = self._path(data["id"])
        temp = path.with_suffix(".part")
        temp.write_bytes(encode(data))
        temp.chmod(0o600)
        temp.replace(path)

    def _read(self, key):
        data = json.loads(self._path(key).read_bytes())
        if data["source"] != library()["source"]:
            raise ValueError("记录版本已改变，请新建复核。")
        if data["status"] in ACTIVE and key not in self.busy:
            data["status"] = "paused"
        return data

    def read(self, key):
        with self.lock:
            return self._read(key)

    def recent(self):
        rows = []
        with self.lock:
            for path in sorted(self.directory.glob("*.json"), key=lambda p: p.stat().st_mtime, reverse=True)[:80]:
                try:
                    data = self._read(path.stem)
                except (OSError, ValueError, KeyError):
                    continue
                rows.append({k: data[k] for k in ("id", "goal", "engine", "status", "updated", "stage", "ids")})
        return rows

    def create(self, body):
        if set(body) != {"goal", "engine", "scope", "enabled", "confirm"}:
            raise ValueError("请提供任务目标、复核范围、使用的记忆和确认方式。")
        text, engine, scope, enabled = (body[k] for k in ("goal", "engine", "scope", "enabled"))
        if (engine not in ("codex", "archive") or type(body["confirm"]) is not bool
                or not isinstance(enabled, list) or not all(isinstance(k, str) for k in enabled)
                or len(set(enabled)) != len(enabled) or set(enabled) - library()["recipes"].keys()):
            raise ValueError("任务输入或查证选项不合法。")
        selection = preview(text, scope)
        stamp = now()
        job = {**body, "id": uuid4().hex, "goal": text.strip(), "source": library()["source"],
               **selection, "created": stamp, "stage": "plan", "status": "working",
               "events": [{"stage": "scope", "at": stamp}]}
        with self.lock:
            self._start(job)
        return self.read(job["id"])

    def act(self, key, action):
        with self.lock:
            data = self._read(key)
            status = data["status"]
            if action == "pause" and status == "working":
                data["status"] = "pausing"
                self._write(data)
            elif action == "resume" and status in {"paused", "failed", "confirm"}:
                self._start(data)
            else:
                raise ValueError("当前阶段无法进行此操作，请刷新进度。")
        return self.read(key)

    def _start(self, data):
        if data["engine"] == "codex" and not self.live:
            raise ValueError("本机未开启 Codex 复评。可选择封存回放。")
        if data["id"] in self.busy or len(self.busy) >= 4:
            raise ValueError("已有复核正在处理，请稍后重试。")
        if data["engine"] == "codex" and any(self._read(i)["engine"] == "codex" for i in self.busy):
            raise ValueError("另一个 Codex 复核正在进行。可先查看已有任务或使用封存回放。")
        data["status"] = "working"
        data.pop("error", None)
        self._write(data)
        self.busy.add(data["id"])
        Thread(target=self._advance, args=(data["id"],), daemon=True).start()

    def _advance(self, key):
        try:
            task = self.read(key)
            compiled = graph(task["stage"])
            for parts in compiled.stream(task, stream_mode="updates"):
                stage, patch = next(iter(parts.items()))
                with self.lock:
                    state = self._read(key)
                    if stage != state["stage"]:
                        raise ValueError("复评阶段不同步。")
                    state.update(patch)
                    state["events"].append({"stage": stage, "at": now()})
                    if stage == "result":
                        state["status"] = "done"
                    else:
                        state["stage"] = STAGES[STAGES.index(stage) + 1]
                        if state["status"] == "pausing":
                            state["status"] = "paused"
                        elif stage == "rules" and state["confirm"]:
                            state["status"] = "confirm"
                    self._write(state)
                    if state["status"] != "working":
                        return
        except (OSError, RuntimeError, ValueError, TypeError, KeyError, ImportError, SubprocessError) as error:
            with self.lock:
                state = self._read(key)
                state.update(status="failed", error=type(error).__name__)
                self._write(state)
        finally:
            with self.lock:
                self.busy.discard(key)
