"""Install one reviewed release via SSH. No repository credentials are installed remotely."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from nextneopi.web_site import STATIC, validate
from nextneopi.source_provenance import source_digest, source_manifest


REVIEW_FILES = ("__init__", "agent_effect", "blind_review", "codex_review", "method_review",
                "research", "review_metrics", "workbench", "workbench_sessions", "workflow_catalog", "web_site")
ARCHIVES = ("agent_effect.json", "blind.json", "blind_notes.json", "project_memory.json",
            "recommendations.json", "repositories.json", "result_updates.json", "review_notes.json",
            "survey.csv", "validation.json")


def bundle(data, research_data=None):
    meta = json.loads((ROOT / "SOURCE_VERSION.json").read_bytes())
    src = ROOT / "src/nextneopi"
    files = source_manifest(src)
    if source_digest(files) != meta["source_sha256"]:
        raise ValueError("Local source version is stale")
    version = meta["pipeline_sha256"]
    if source_digest({f: v for f, v in files.items() if not f.startswith("research_data/")}) != version:
        raise ValueError("Release version mismatch")
    raw = data.read_bytes()
    info = json.loads(raw)
    validate(info)
    if info["current"]["version"] != version[:12]:
        raise ValueError("The reviewed export does not match the viewer release")
    archive = research_data or src / "research_data"
    payload = {"results.json": raw, "desk.py": Path(__file__).with_name("desk.py").read_bytes(),
               "nextneopi-workbench.service": Path(__file__).with_name("nextneopi-workbench.service").read_bytes()}
    for name in REVIEW_FILES:
        payload[f"nextneopi/{name}.py"] = (src / (name + ".py")).read_bytes()
    for f in STATIC:
        payload["nextneopi/web_ui/" + f] = (src / "web_ui" / f).read_bytes()
    for f in ARCHIVES:
        payload["nextneopi/research_data/" + f] = (archive / f).read_bytes()
    payload["SHA256SUMS"] = "".join(hashlib.sha256(b).hexdigest() + "  " + name + "\n"
                                     for name, b in payload.items()).encode()
    tag = version[:12] + "-" + hashlib.sha256(payload["SHA256SUMS"]).hexdigest()[:16]
    out = io.BytesIO()
    with tarfile.open(fileobj=out, mode="w:gz") as tf:
        for name, body in payload.items():
            entry = tarfile.TarInfo(name)
            entry.size = len(body)
            entry.mode = 0o600
            tf.addfile(entry, io.BytesIO(body))
    return tag, hashlib.sha256(raw).hexdigest(), out.getvalue()


INSTALL = r"""
set -euo pipefail
umask 077
app=nextneopi-workbench
unit=$app.service
dest="$HOME/.local/share/$app"
units="$HOME/.config/systemd/user"
sock="$XDG_RUNTIME_DIR/$app/http.sock"
releases="$dest/releases"
mkdir -p "$units" "$releases"
chmod 700 "$dest" "$releases"
exec 9>"$dest/install.lock"
flock -n 9
tag=__RELEASE__
temp=$(mktemp -d "$dest/.new-XXXXXXXX")
trap 'rm -rf -- "$temp"' EXIT
tar -xzf - -C "$temp" --no-same-owner
(cd "$temp" && sha256sum --status -c SHA256SUMS)
test "$(loginctl show-user "$USER" -p Linger --value)" = yes || loginctl enable-linger "$USER" --no-ask-password
test -x "$dest/runtime/lg-1.3.5-py311/bin/python" || { echo "Missing private LangGraph runtime" >&2; exit 1; }
"$dest/runtime/lg-1.3.5-py311/bin/python" -IB "$temp/desk.py" --data "$temp/results.json" --reviews "$dest/reviews" --check
old=$(readlink "$dest/current" || true)
test ! -e "$dest/current" || test -n "$old"
if test -z "$old" && test -e "$units/$unit"; then
    echo "Existing unrelated service file" >&2
    exit 2
fi
if test -d "$releases/$tag"; then
    (cd "$releases/$tag" && sha256sum --status -c "$temp/SHA256SUMS")
else
    mv "$temp" "$releases/$tag"
fi
switch_release() {
    ln -s "$1" "$dest/.link-$$"
    mv -Tf "$dest/.link-$$" "$dest/current"
    install -m 600 "$dest/current/$unit" "$units/$unit"
    systemctl --user daemon-reload
}
rollback() {
    if test -n "$old"; then
        switch_release "$old"
        systemctl --user restart "$unit"
    else
        systemctl --user disable --now "$unit"
    fi
}
switch_release "releases/$tag"
if ! systemctl --user enable "$unit" || ! systemctl --user restart "$unit"; then
    rollback
    exit 3
fi
for n in {1..30}; do
    if curl -fsS --max-time 2 --unix-socket "$sock" http://localhost/healthz 2>/dev/null | grep -q __CHECKSUM__; then
        systemctl --user is-enabled "$unit"
        systemctl --user is-active "$unit"
        curl -fsS --max-time 4 --unix-socket "$sock" http://localhost/healthz
        echo
        exit 0
    fi
    sleep 1
done
rollback
exit 4
"""


def main():
    import shlex
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", required=True, help="Configured SSH alias")
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--research-data", type=Path, help="Private, verified review archives")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.host):
        parser.error("Use an SSH host alias")
    tag, digest, raw = bundle(args.data, args.research_data)
    command = INSTALL.replace("__RELEASE__", tag).replace("__CHECKSUM__", digest)
    subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=18",
                    "-o", "ServerAliveInterval=15", "-o", "ServerAliveCountMax=3",
                    args.host, "bash -c " + shlex.quote(command)], input=raw, check=True)
    print("Deployed", tag)


if __name__ == "__main__":
    main()
