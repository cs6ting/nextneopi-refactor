"""Read-only viewer for a verified workbench export. Python standard library only."""
import argparse
from base64 import b64encode
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import socketserver
import stat
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlencode, urlsplit

RESULTS = "/workbench?view=results"
STATIC = ("workbench.html", "workbench.js", "workbench-entry.js", "review-panels.js",
          "workbench-results.js", "workbench.css")
UI = Path(__file__).resolve().parent / "web_ui"


def canonical(path, params, *, live=False):
    """Older bookmarks resolve only to the new viewer, retaining the selected task."""
    page = path.rstrip("/") or "/"
    view = params.get("view", [""])[0]
    task = params.get("task", [""])[0][:180]
    mode = params.get("mode", [""])[0]
    if page in {"/main", "/main.html", "/admin", "/index.html", "/workbench.html", "/inputs"}:
        return "/workbench"
    if page in {"/", "/workbench"}:
        if "session" in params and not live:
            args = {"view": "results"}
            if task:
                args["task"] = task
                if params.get("tab") == ["memory"]:
                    args["mode"] = "agent"
            return "/workbench?" + urlencode(args)
        if view == "projects" and not live:
            return "/workbench"
        if view == "results" and mode in {"time", "timeline"} and set(params).intersection(
                {"unit", "range", "q", "clock", "sort", "time", "group"}):
            return RESULTS + "&mode=" + mode + ("&" + urlencode({"task": task}) if task else "")
        if "run" not in params and view in {"", "results", "home", "history", "methods", "review", "projects", "sessions", "memory"}:
            if path == "/workbench":
                return None
            return "/workbench" + ("?" + urlencode(params, doseq=True) if params else "")
    if page in {"/", "/workbench", "/orchestration", "/orchestration.html", "/reports", "/single",
                "/paired", "/analysis", "/analysis.html", "/original.html"} or page.startswith(("/examples/", "/original/")):
        args = {"view": "results"}
        if view in {"tasks", "time", "timeline"}:
            args["mode"] = view
        if task:
            args["task"] = task
        return "/workbench?" + urlencode(args)
    return None


def trial_records(source):
    records = []
    for row in source["rows"].values():
        trial = row.get("trial")
        if not trial:
            continue
        request, receipt = trial["request"], trial["receipt"]
        records.append(dict(task=row["task"], label=row["label"],
                            method=source["recipes"][request["recipe"]], action=request["why"],
                            proof=receipt.get("fact") if receipt.get("consistent") else "",
                            cited=trial["review"]["decision"] == "supported" and bool(receipt.get("consistent")),
                            decision=source["grades"][trial["review"]["decision"]], reason=trial["review"]["reason"]))
    return {"records": records}


def display_library(data):
    """Keep the direct review console usable with archives that predate timed runs."""
    if "tests" in data:
        return data
    rows = {}
    for key, row in data["rows"].items():
        rows[key] = dict(row, parents=[], children=[], outputs=0,
                         verified=row["comparison"]["accuracy_verdict"] == "通过")
    return dict(data, rows=rows, date=max(r["comparison"]["date"] for r in rows.values()),
                workbench="本地", release="本地验收", tests=[], edges=0, outputs=0,
                evidence_version=data["version"])


def export_checks(data):
    out = io.StringIO()
    writer = csv.writer(out)
    writer.writerow(["编号", "任务", "名称", "准确性验收", "核对结果", "结论说明", "依赖任务", "计划输出数", "计划版本"])
    version = data["evidence_version"] if data.get("history", {}).get("runs") else data["version"]
    for key, row in sorted(data["rows"].items(), key=lambda item: item[1]["number"]):
        check = row["comparison"]
        writer.writerow([row["number"], key, row["label"], check["accuracy_verdict"], check["evidence"],
                         check["detail"], ", ".join(row["parents"]), row["outputs"], version])
    return out.getvalue().encode("utf-8-sig")


def encoded(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def validate_run_pair(current, previous):
    """Keep each wall clock, per-task record and evidence set bound to its own run."""
    if "runs" not in current.get("history", {}):
        raise ValueError("The completed run needs its own clocks")
    h = current["history"]
    rows, runs = current["rows"], h["runs"]
    if (not previous or previous["rows"].keys() != rows.keys() or runs.keys() != rows.keys()
            or previous.get("project") != current.get("project")
            or h["priorDate"] != previous["history"]["date"] or h["date"] < h["priorDate"]
            or h["wall"]["prior"] != previous["history"]["wall"]["full"]
            or h["record"] == h["priorRecord"] or h["reportTask"] not in runs):
        raise ValueError("The completed runs have different scopes or the wrong baseline")

    def finite(x):
        return type(x) in (int, float) and math.isfinite(x) and x >= 0

    for key in ("prior", "full"):
        if not finite(h["wall"][key]) or not h["wall"][key]:
            raise ValueError("Invalid run duration")
    for key, row in rows.items():
        old = previous["rows"][key]
        if (any(row[field] != old[field] for field in ("task", "number", "parents", "children", "outputs"))
                or row["comparison"]["execution"] != "SUCCEEDED"
                or row["verified"] != (row["comparison"]["accuracy_verdict"] == "通过")
                or h["versions"][key] != h["version"] or not current["evidence_version"].startswith(h["version"])):
            raise ValueError("Task graph or reviewed evidence does not match its run")
        t = runs[key]
        if (not all(finite(t[field]) for field in ("start", "start_before", "after", "before", "wait"))
                or min(t["before"], t["after"]) <= 0 or t["wait"] > t["start"] + 0.001
                or t["start"] + t["after"] > h["wall"]["full"] + 0.001
                or t["start_before"] + t["before"] > h["wall"]["prior"] + 0.001):
            raise ValueError("Invalid task duration or offset")


def validate(bundle):
    current, library = bundle["current"], bundle["library"]
    if bundle["format"] != 1 or not current["rows"] or current["version"] != current["workbench"]:
        raise ValueError("Missing or incompatible workbench export")
    if any(library.get(k) != v for k, v in current.items() if k != "rows"):
        raise ValueError("Library and report differ")
    mapped = {item["task"]: item for item in library["rows"].values()}
    if mapped.keys() != current["rows"].keys() or len(mapped) != len(library["rows"]):
        raise ValueError("Task identifiers differ")
    for key, row in current["rows"].items():
        if (row["task"] != key or any(mapped[key].get(k) != v for k, v in row.items())
                or not set(row["parents"] + row["children"]).issubset(mapped)):
            raise ValueError("Task graph or evidence mismatch")
    if "previous" in library or "runs" in current.get("history", {}):
        validate_run_pair(current, library.get("previous"))
    totals = sorted((t["task"], t["before"], t["after"]) for t in current["benchmarks"]["rows"])
    if totals != sorted((t["task"], t["before"], t["after"]) for t in current["tests"]):
        raise ValueError("Benchmark records differ")
    for t in current["tests"]:
        if (t["task"] not in mapped or not 0 < t["after"] < t["before"]
                or not math.isclose(t["before"] / t["after"], t["speedup"], rel_tol=1e-7)):
            raise ValueError("Invalid speedup")
    if any(t["task"] not in mapped for t in bundle["trials"]["records"]):
        raise ValueError("Unknown trial reference")


VIEWER_SCRIPTS = ("review-panels.js", "workbench-results.js", "workbench.js")


def inline_policy(files):
    """Authorize only the exact code distributed in this build, never the report data."""
    def digest(name):
        digest = hashlib.sha256(files["/" + name][0]).digest()
        return "'sha256-" + b64encode(digest).decode("ascii") + "'"
    return ("default-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'self'; "
            "img-src 'self' data:; style-src " + digest("workbench.css") + "; script-src " +
            " ".join(map(digest, VIEWER_SCRIPTS)))


def standalone(files):
    """One compressed response for the high-latency private connection."""
    html = files["/workbench"][0]
    head, assets = html.split(b"<!-- viewer assets -->")
    _, rest = assets.split(b"<!-- end viewer assets -->")
    css = files["/workbench.css"][0]
    scripts = []
    for name in VIEWER_SCRIPTS:
        code = files["/" + name][0]
        if b"</script" in code.lower() or b"</style" in css.lower():
            raise ValueError("Unsafe inline asset")
        scripts.append(b'<script data-source="' + name.encode() + b'">' + code + b'</script>')
    # The JSON is a non-executable data block. No archived text may terminate it.
    payload = b'{"library":' + files["/api/desk/library"][0] + b',"trials":' + files["/api/current/trials"][0] + b'}'
    if "/api/desk/source" in files:
        payload = payload[:-1] + b',"source":' + files["/api/desk/source"][0] + b"}"
    snapshot = b'<script id="snapshot" type="application/json">' + payload.replace(b"<", b"\\u003c") + b'</script>'
    body, end = rest.split(b"</body>")
    return head + b"<style>" + css + b"</style>" + body + snapshot + b"".join(scripts) + b"</body>" + end


def assets(bundle):
    validate(bundle)
    current = bundle["current"]
    health = dict(status="ok", version=current["version"], evidence=current["evidence_version"],
                  tasks=len(current["rows"]), tests=len(current["tests"]),
                  data_sha256=hashlib.sha256(encoded(bundle)).hexdigest())
    docs = {"/api/desk": {"live": False, "available": False, "recent": []},
            "/api/current": current, "/api/current/trials": bundle["trials"],
            "/api/desk/library": bundle["library"], "/healthz": health}
    if "review_source" in bundle:
        docs["/api/desk/source"] = bundle["review_source"]
    pages = {k: (encoded(v), "application/json") for k, v in docs.items()}
    pages["/api/current/export.csv"] = (export_checks(current), "text/csv")
    for file in STATIC:
        route = "/workbench" if file == "workbench.html" else "/" + file
        mime = {".html": "text/html", ".css": "text/css", ".js": "text/javascript"}[Path(file).suffix]
        pages[route] = ((UI / file).read_bytes(), mime)
    pages["/workbench"] = (standalone(pages), "text/html")
    return pages


class Viewer(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    timeout = 20

    def log_message(self, *args):
        # Do not retain task names or query strings.
        pass

    def reply(self, status, body=b"", mime="text/plain", **headers):
        self.send_response(status)
        self.send_header("Content-Type", mime + "; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Content-Security-Policy", inline_policy(self.server.pages) +
                         "; connect-src 'self' http://127.0.0.1:18767"
                         if mime == "text/html" else "default-src 'none'; frame-ancestors 'none'")
        for k, v in headers.items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD" and body:
            self.wfile.write(body)

    def do_GET(self):
        host = self.headers.get("Host", "").split(":", 1)[0].lower()
        if host not in ("localhost", "127.0.0.1"):
            return self.reply(403)
        try:
            url = urlsplit(self.path)
            query = parse_qs(url.query, keep_blank_values=True, max_num_fields=32)
        except ValueError:
            return self.reply(400)
        dest = canonical(url.path, query, live=getattr(self.server, "reviews", False))
        if dest:
            return self.reply(302, Location=dest)
        if url.path == "/favicon.ico":
            return self.reply(204)
        if url.path not in self.server.pages:
            return self.reply(404)
        extra = {"Content-Disposition": 'attachment; filename="acceptance.csv"'} if url.path.endswith(".csv") else {}
        body, mime = self.server.pages[url.path]
        if len(body) > 1000:
            extra["Vary"] = "Accept-Encoding"
            accepts = {x.strip().lower() for x in self.headers.get("Accept-Encoding", "").split(",")}
            if "gzip" in accepts and hasattr(self.server, "compressed"):
                body = self.server.compressed[url.path]
                extra["Content-Encoding"] = "gzip"
        self.reply(200, body, mime, **extra)

    do_HEAD = do_GET


class PrivateServer(socketserver.ThreadingUnixStreamServer):
    daemon_threads = True


def serve(bundle, *, port=8765, socket_path=None, handler=Viewer, setup=None):
    pages = assets(bundle)
    if socket_path:
        sock = Path(socket_path)
        parent = sock.parent.stat()
        if parent.st_uid != os.getuid() or parent.st_mode & 0o077:
            raise ValueError("Socket directory must be owned by this account and private")
        if sock.exists():
            if not stat.S_ISSOCK(sock.lstat().st_mode):
                raise ValueError("Refusing to overwrite a non-socket")
            # Only stale sockets left by a failed process may be replaced.
            import socket
            with socket.socket(socket.AF_UNIX) as probe:
                try:
                    probe.connect(str(sock))
                except ConnectionRefusedError:
                    sock.unlink()
                else:
                    raise OSError("Socket is already serving requests")
        server = PrivateServer(str(sock), handler)
        sock.chmod(0o600)
    else:
        server = ThreadingHTTPServer(("127.0.0.1", port), handler)
    with server:
        server.pages = pages
        if setup is not None:
            setup(server)
        server.compressed = {k: gzip.compress(v[0], compresslevel=6, mtime=0)
                             for k, v in pages.items() if len(v[0]) > 1000}
        print("Workbench ready", server.server_address, flush=True)
        server.serve_forever()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    addr = parser.add_mutually_exclusive_group()
    addr.add_argument("--port", type=int, default=8765)
    addr.add_argument("--socket", type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    serve(json.loads(args.data.read_bytes()), port=args.port, socket_path=args.socket)


if __name__ == "__main__":
    main()
