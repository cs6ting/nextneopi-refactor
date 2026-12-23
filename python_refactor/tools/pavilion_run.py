"""Run native-run on Pavilion with the exact source from this checkout."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from shlex import join
import subprocess
import sys
from tarfile import open as tar_open


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from nextneopi.release_profiles import PROFILES, profile_name
from nextneopi.source_provenance import require_source, source_digest, source_manifest


REMOTE_RUN = r"""
from fcntl import LOCK_EX, flock
import os
from pathlib import Path
import subprocess
import sys
from tarfile import open as tar_open
from tempfile import TemporaryDirectory

expected, rustc, background, *args = sys.argv[1:]
if rustc and (not Path(rustc).is_file() or not os.access(rustc, os.X_OK)):
    raise SystemExit(f"Pavilion Rust compiler is not executable: {rustc}")
base = Path.home() / ".cache" / "nextneopi-pavilion" / "source"
base.mkdir(parents=True, exist_ok=True)
snapshot = base / expected

def environment(root):
    env = {**os.environ, "PYTHONPATH": str(root), "PYTHONNOUSERSITE": "1", "PYTHONSAFEPATH": "1",
           "NEXTNEOPI_EXPECTED_SOURCE_SHA256": expected}
    if rustc:
        env["RUSTC"] = rustc
    return env

def verify(root):
    actual = subprocess.check_output(
        [sys.executable, "-P", "-m", "nextneopi.source_provenance", str(root / "nextneopi")],
        env=environment(root), text=True,
    ).strip()
    if actual != expected:
        raise SystemExit(f"Pavilion source mismatch: expected {expected}, loaded {actual}")

with TemporaryDirectory(prefix=".upload-", dir=base) as temp:
    staged = Path(temp) / "src"
    staged.mkdir()
    with tar_open(fileobj=sys.stdin.buffer, mode="r|*") as archive:
        archive.extractall(staged, filter="data")
    verify(staged)
    with (base / ".publish.lock").open("ab") as lock:
        flock(lock, LOCK_EX)
        if snapshot.exists():
            verify(snapshot)
        else:
            staged.rename(snapshot)

print(f"Pavilion source sha256 {expected}", file=sys.stderr, flush=True)
command = [sys.executable, "-P", "-m", "nextneopi.cli", "native-run", *args]
env = environment(snapshot)
if any(a == "--profile" or a.startswith("--profile=") for a in args):
    # The measured CPU profiles use process pools with single-threaded numeric libraries.
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
if not background:
    os.execve(sys.executable, command, env)

# A server-side session survives the client going offline during a long run.
# Exclusive log creation also prevents a duplicate launch in the same directory.
work = Path(background)
work.mkdir(parents=True, exist_ok=True)
tmp = work / "tmp"
tmp.mkdir(exist_ok=True)
env.update(PATH=str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", ""),
           TMPDIR=str(tmp), APPTAINER_TMPDIR=str(tmp), NUMBA_CACHE_DIR=str(work / "numba-cache"),
           OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PYTHONUNBUFFERED="1")
if (work / "runtime-tools").is_dir():
    env["APPTAINERENV_PREPEND_PATH"] = str(work / "runtime-tools")
with (work / "workflow.log").open("xb") as log:
    process = subprocess.Popen(command, cwd=work, env=env, stdin=subprocess.DEVNULL, stdout=log,
                               stderr=subprocess.STDOUT, start_new_session=True)
(work / "workflow.pid").write_text(str(process.pid) + "\n")
print(f"Pavilion PID {process.pid}, log {work / 'workflow.log'}", flush=True)
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--host", default="pavilion", help="Configured SSH host alias")
    parser.add_argument("--hostname", help="Override the route while retaining the SSH host alias")
    parser.add_argument("--remote-python", help="Absolute path of Pavilion's Python interpreter")
    parser.add_argument("--remote-rustc", help="Absolute path of Pavilion's Rust compiler for native BWA acceleration")
    parser.add_argument("--background-dir", help="Launch a detached job with an exclusive log in this absolute remote directory")
    parser.add_argument("--expected-source", help="Exact package SHA-256 or 'current' for the pinned workspace release")
    parser.add_argument("--check-only", action="store_true", help="Verify and print the local source SHA-256 without SSH")
    parser.add_argument("workflow", nargs=argparse.REMAINDER, help="Native-run arguments after --")
    args = parser.parse_args()
    workflow = args.workflow[1:] if args.workflow[:1] == ["--"] else args.workflow
    if args.background_dir and (not Path(args.background_dir).is_absolute() or args.check_only or "--plan-only" in workflow):
        parser.error("Use --background-dir with an absolute path and a real workflow run")
    if args.check_only and workflow:
        parser.error("--check-only does not run workflow arguments")
    if not args.check_only and (not workflow or not args.remote_python or not Path(args.remote_python).is_absolute()):
        parser.error("Provide an absolute remote Python path and native-run arguments after --")
    if args.remote_rustc and not Path(args.remote_rustc).is_absolute():
        parser.error("Provide an absolute remote Rust compiler path")
    archived = REPO / ".pavilion-archive"
    modes = [i for i, a in enumerate(workflow) if a == "--profile" or a.startswith("--profile=")]
    if not args.check_only and (modes or (REPO / "SOURCE_VERSION.json").is_file()):
        if len(modes) != 1:
            parser.error("Select one profile after --: --profile single-thread or --profile multi-thread")
        index = modes[0]
        profile = (workflow[index].partition("=")[2] if "=" in workflow[index]
                   else next(iter(workflow[index + 1:]), ""))
        canonical = profile_name(profile)
        if canonical not in PROFILES:
            parser.error("Unknown release profile. Choose single-thread or multi-thread.")
        if profile != canonical:
            if "=" in workflow[index]:
                workflow[index] = "--profile=" + canonical
            else:
                workflow[index + 1] = canonical
        args.expected_source = args.expected_source or "current"
    if archived.is_file():
        parser.error(f"This checkout is archived for Pavilion. Use {archived.read_text().strip()}")
    if (REPO / ".git").is_file() and not args.check_only and not args.expected_source:
        parser.error("A linked worktree requires --expected-source with the locally verified SHA-256")

    package = REPO / "src" / "nextneopi"
    manifest = source_manifest(package)
    if not manifest:
        parser.error(f"No nextNEOpi source files in {package}")
    expected = source_digest(manifest)
    if args.expected_source == "current" or modes:
        try:
            current = json.loads((REPO / "SOURCE_VERSION.json").read_bytes())
        except (OSError, ValueError) as error:
            parser.error(f"Cannot read current release identity: {error}")
        if (not isinstance(current, dict) or current.get("channel") != "current"
                or current.get("source_directory") != "src/nextneopi" or not current.get("source_sha256")):
            parser.error("SOURCE_VERSION.json does not identify a current release")
        if args.expected_source not in ("current", current["source_sha256"]):
            parser.error("Requested source is not the current release")
        for filename, key in (("tools/pavilion_run.py", "launcher_sha256"), ("pyproject.toml", "pyproject_sha256"),
                              ("uv.lock", "lock_sha256")):
            if key in current:
                path = REPO / filename
                if not path.is_file() or sha256(path.read_bytes()).hexdigest() != current[key]:
                    parser.error(f"Release file changed: {filename}")
        args.expected_source = current["source_sha256"]
    if args.expected_source is not None and args.expected_source != expected:
        parser.error(f"Local source mismatch: expected {args.expected_source}, found {expected}")
    if args.check_only:
        print(expected)
        return 0
    payload = BytesIO()
    with tar_open(fileobj=payload, mode="w:gz") as archive:
        for name in manifest:
            archive.add(package / name, arcname=f"nextneopi/{name}", recursive=False)
    require_source(expected, source_digest(source_manifest(package)))

    ssh = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10"]
    if args.hostname:
        ssh.extend(["-o", f"HostName={args.hostname}", "-o", f"HostKeyAlias={args.host}"])
    command = join([args.remote_python, "-P", "-c", REMOTE_RUN, expected, args.remote_rustc or "", args.background_dir or "", *workflow])
    return subprocess.run([*ssh, "--", args.host, command], input=payload.getvalue(), check=False).returncode


if __name__ == "__main__":
    raise SystemExit(main())
