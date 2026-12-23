"""Structured Codex CLI calls with anonymous observations in a fresh working directory."""

import json
import re
from datetime import UTC, datetime
from hashlib import sha256
from pathlib import Path
from subprocess import DEVNULL, PIPE, run
from tempfile import TemporaryDirectory


def now():
    return datetime.now(UTC).isoformat(timespec="seconds")


def encode(obj):
    return json.dumps(obj, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def isolated_codex(packet, schema, *, runner=run):
    """Run one structured inference in a fresh directory, without history or search tools."""
    started = now()
    with TemporaryDirectory(prefix="evidence-only-") as tmp:
        cwd = Path(tmp)
        (cwd / "schema.json").write_bytes(encode(schema))
        # No access to the case catalogue, identity map or a local tool from this conversation.
        result = runner([
            "codex", "-a", "never", "exec", "--sandbox", "read-only", "--ephemeral",
            "--no-subagents", "--skip-git-repo-check", "--ignore-user-config",
            "--disable", "shell_tool", "--disable", "unified_exec", "--disable", "apps",
            "-c", 'web_search="disabled"', "--output-schema", "schema.json", "-o", "answers.json", "-",
        ], cwd=cwd, input=packet, stdout=DEVNULL, stderr=PIPE, timeout=900, check=False)
        stderr = result.stderr.decode(errors="replace")
        if result.returncode or not (cwd / "answers.json").is_file():
            raise RuntimeError(f"Codex CLI 没有写出结果，退出码 {result.returncode}。{stderr[-250:]}")
        if re.search(r"(?m)^(web search:|exec$|tool [^ ]+\()", stderr):
            raise RuntimeError("该会话出现额外的工具调用，结果已隔离。")
        reply = (cwd / "answers.json").read_bytes()
    model = re.search(r"(?m)^model: ([\w.-]+)", stderr)
    return reply, {
        "engine": "Codex CLI", "model": model[1] if model else None, "started": started, "sealed": now(),
        "answer_sha256": sha256(reply).hexdigest(), "request_sha256": sha256(packet).hexdigest(),
    }
