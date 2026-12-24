"""Private portal and optional loopback-only review service for the user's own Codex."""
import argparse
import gzip
import json
import os
from pathlib import Path
import shutil
import sys
from urllib.parse import urlsplit

# Works both from the development tree and the reduced, private server package.
HERE = Path(__file__).resolve()
if __name__ == "__main__":
    parent = HERE.parent
    sys.path.insert(0, str(parent if (parent / "nextneopi").is_dir() else HERE.parents[2] / "src"))

from nextneopi import web_site, workbench
from nextneopi.workbench_sessions import ReviewDesk

PREFIX = "/api/desk"


class Portal(web_site.Viewer):
    """Keep the result export immutable. Only the desk owns a writable directory."""
    def allowed(self):
        host = self.headers.get("Host", "")
        if host.split(":")[0].lower() not in ("127.0.0.1", "localhost"):
            return False
        origin = self.headers.get("Origin")
        if self.server.companion:
            return (host == "127.0.0.1:" + str(self.server.server_port)
                    and origin in self.server.origins)
        return origin is None or origin == "http://" + host

    def end_headers(self):
        if self.server.companion and self.allowed():
            self.send_header("Access-Control-Allow-Origin", self.headers["Origin"])
            self.send_header("Vary", "Origin")
            if self.command == "OPTIONS":
                self.send_header("Access-Control-Allow-Headers", "Content-Type, X-Review-Desk")
                self.send_header("Access-Control-Allow-Methods", "GET, POST")
                self.send_header("Access-Control-Max-Age", "600")
        super().end_headers()

    def do_OPTIONS(self):
        if not self.server.companion or not self.allowed() or not self.path.startswith(PREFIX):
            return self.reply(403)
        self.reply(204)

    def send_data(self, data, status=200):
        body = web_site.encoded(data)
        if len(body) > 1000 and "gzip" in self.headers.get("Accept-Encoding", "").split(", "):
            return self.reply(status, gzip.compress(body, mtime=0), "application/json",
                              **{"Content-Encoding": "gzip", "Vary": "Accept-Encoding"})
        self.reply(status, body, "application/json")

    def do_GET(self):
        try:
            path = urlsplit(self.path).path
        except ValueError:
            return self.reply(400)
        if path == PREFIX or (path.startswith(PREFIX + "/") and path != PREFIX + "/library"):
            if not self.allowed():
                return self.reply(403)
            desk = self.server.desk
            if path in (PREFIX, PREFIX + "/context"):
                response = dict(live=desk.live, available=True, recent=desk.recent())
                if path.endswith("/context"):
                    response["library"] = workbench.library()
                return self.send_data(response)
            try:
                return self.send_data(desk.read(path[len(PREFIX) + 1:]))
            except (FileNotFoundError, ValueError):
                return self.send_data({"error": "未找到本次复核记录。"}, 404)
        if self.server.companion:
            return self.reply(404)
        super().do_GET()

    def do_HEAD(self):
        self.do_GET()

    def do_POST(self):
        self.close_connection = True
        if (not self.allowed() or self.headers.get("X-Review-Desk") != "1"
                or self.headers.get_content_type() != "application/json"
                or self.headers.get("Transfer-Encoding") is not None):
            return self.reply(403)
        try:
            size = int(self.headers.get("Content-Length", "0"))
            if not 0 < size <= 16384:
                return self.reply(413)
            body = json.loads(self.rfile.read(size))
            if not isinstance(body, dict):
                raise ValueError("请提供复核参数。")
            desk = self.server.desk
            if self.path == PREFIX + "/preview" and set(body) == {"goal", "scope"}:
                return self.send_data(workbench.preview(body["goal"], body["scope"]))
            if self.path == PREFIX:
                return self.send_data(desk.create(body), 202)
            if self.path.startswith(PREFIX + "/") and not body:
                parts = self.path[len(PREFIX) + 1:].split("/")
                if len(parts) == 2 and parts[1] in ("pause", "resume"):
                    return self.send_data(desk.act(*parts))
        except (ValueError, TypeError, RecursionError) as error:
            message = str(error) if type(error) is ValueError else "请检查任务目标、范围和当前阶段。"
            return self.send_data({"error": message}, 400)
        except FileNotFoundError:
            return self.send_data({"error": "未找到本次复核记录。"}, 404)
        self.reply(404)


def configure(server, directory, *, companion=False, origins=(), live=False):
    from langgraph.graph import StateGraph
    if not StateGraph or not workbench.library()["rows"]:
        raise RuntimeError("No review catalogue")
    server.companion = companion
    server.origins = frozenset(origins)
    server.desk = ReviewDesk(directory, live=live)
    server.reviews = True


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reviews", required=True, type=Path)
    ap.add_argument("--data", type=Path)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--socket", type=Path)
    ap.add_argument("--companion", action="store_true")
    ap.add_argument("--codex", action="store_true")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    os.umask(0o077)
    if args.companion:
        if args.socket or args.data or args.port == 8765:
            ap.error("Use a separate loopback port for the local review service")
        origins = ("http://127.0.0.1:8765", "http://localhost:8765")
        with web_site.ThreadingHTTPServer(("127.0.0.1", args.port), Portal) as server:
            configure(server, args.reviews, companion=True, origins=origins,
                      live=args.codex and bool(shutil.which("codex")))
            server.serve_forever()
        return
    if not args.data:
        ap.error("Specify the verified result export")
    bundle = json.loads(args.data.read_bytes())
    rows = workbench.library()["rows"]
    # A completed rerun can supersede the desk's evidence without rewriting its review sessions.
    catalogue = bundle["library"]
    archived = catalogue.get("previous")
    comparisons = archived["rows"] if archived else bundle["current"]["rows"]
    if (workbench.library()["source"] != bundle["review_source"] or
            {key: r["task"] for key, r in rows.items()} !=
            {key: r["task"] for key, r in bundle["library"]["rows"].items()} or
            any(r["comparison"].get(k) != v for r in rows.values()
                for k, v in comparisons[r["task"]]["comparison"].items())):
        raise ValueError("Review catalogue and history differ")
    if args.check:
        from nextneopi.workbench_sessions import graph
        graph("plan")
        web_site.assets(bundle)
        return

    def setup(server):
        configure(server, args.reviews, live=args.codex and bool(shutil.which("codex")))
    web_site.serve(bundle, port=args.port, socket_path=args.socket, handler=Portal, setup=setup)


if __name__ == "__main__":
    main()
