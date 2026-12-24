"""Anonymous fixtures for the standalone, read-only workbench."""
import http.client
import json
import threading
import unittest
from urllib.parse import parse_qs, urlsplit

from nextneopi import web_site as site


def report():
    record = dict(task="example", label="Example", number=1, outputs=1, children=[], parents=[],
                  comparison=dict(accuracy_verdict="通过", evidence="ok", detail="ok"))
    current = dict(version="demo", workbench="demo", evidence_version="test", rows={"example": record},
                   tests=[], benchmarks=dict(rows=[]))
    return dict(format=1, current=current, library=dict(current, rows={"k": record}), trials={"records": []})


class ViewerTests(unittest.TestCase):
    def test_separate_run_versions_and_safe_clocks(self):
        from copy import deepcopy
        data = report()
        current, library = data["current"], data["library"]
        current["rows"]["example"]["comparison"]["execution"] = "SUCCEEDED"
        current["rows"]["example"]["verified"] = True
        prior = library["previous"] = deepcopy(current)
        prior["history"] = {"date": "2025-01-01", "wall": {"full": 90}}
        current["history"] = library["history"] = {
            "wall": {"prior": 90, "full": 80}, "date": "2025-01-02", "priorDate": "2025-01-01",
            "runs": {"example": dict(start_before=5, before=85, start=3, after=76, wait=2)},
            "versions": {"example": "test"}, "version": "test", "record": "new", "priorRecord": "old",
            "reportTask": "example",
        }
        site.validate(data)
        self.assertIn("test", site.export_checks(current).decode("utf-8-sig"))
        for field, value in [("start", 5), ("before", 89), ("wait", 10), ("after", float("nan")),
                             ("before", -1), ("after", 0)]:
            bad = deepcopy(data)
            bad["current"]["history"]["runs"]["example"][field] = value
            with self.assertRaises(ValueError):
                site.validate(bad)
        prior["rows"]["example"]["outputs"] += 1
        with self.assertRaises(ValueError):
            site.validate(data)
        prior["rows"]["example"]["outputs"] -= 1
        prior["history"]["wall"]["full"] = 95
        with self.assertRaises(ValueError):
            site.validate(data)


    def test_retired_views(self):
        for page in ["/reports", "/orchestration?view=acceptance", "/orchestration?view=blind", "/main"]:
            old = urlsplit(page)
            target = site.canonical(old.path, parse_qs(old.query))
            self.assertTrue(target.startswith("/workbench"))
            self.assertIsNone(site.canonical(urlsplit(target).path, parse_qs(urlsplit(target).query)))
        self.assertEqual(site.canonical("/orchestration", dict(task=["a&b"])), site.RESULTS+"&task=a%26b")
        self.assertIsNone(site.canonical("/workbench", dict(view=["results"], mode=["tasks"])))
        self.assertFalse((site.UI/"blind-review.js").exists())
        for file in site.STATIC:
            code = (site.UI/file).read_text()
            self.assertNotIn("/orchestration", code)
            self.assertNotIn("view=acceptance", code)

    def test_unmatched_sources(self):
        bundle = report()
        bundle["library"]["version"] = "wrong"
        with self.assertRaises(ValueError):
            site.assets(bundle)
        bundle = report()
        bundle["library"]["rows"].clear()
        with self.assertRaises(ValueError):
            site.validate(bundle)

    def test_single_request_viewer(self):
        bundle = report()
        project = "</script><script>alert(1)</script>"
        bundle["library"]["project"] = project
        files = site.assets(bundle)
        html = files["/workbench"][0].decode()
        self.assertNotIn(project, html)
        payload = html.split('id="snapshot" type="application/json">')[1].split("</script>")[0]
        self.assertEqual(json.loads(payload), {"library": bundle["library"], "trials": bundle["trials"]})
        self.assertNotIn('rel="preload"', html)
        self.assertNotIn('src="/workbench.js"', html)
        for name in site.VIEWER_SCRIPTS:
            self.assertEqual(html.count('data-source="' + name + '"'), 1)
        policy = site.inline_policy(files)
        self.assertEqual(policy.count("sha256-"), len(site.VIEWER_SCRIPTS) + 1)
        self.assertNotIn("unsafe-inline", policy)
        bundle["library"]["project"] = "changed"
        self.assertEqual(site.inline_policy(site.assets(bundle)), policy)

    def test_two_distinct_destinations(self):
        page = site.assets(report())["/workbench"][0].decode()
        self.assertIn('href="/workbench" id="research-tab"', page)
        self.assertIn('href="/workbench?view=history" id="history-tab"', page)
        self.assertIn('id="research-menu"', page)
        self.assertIn('id="history-menu"', page)
        for query in ("", "view=history", "view=projects", "view=methods", "view=memory",
                      "view=sessions", "session=123", "view=results&mode=history"):
            self.assertIsNone(site.canonical("/workbench", parse_qs(query), live=True))

    def test_companion_and_private_server_permissions(self):
        from unittest.mock import Mock
        from tools.current_workbench.desk import Portal
        desk = Mock()
        desk.create.return_value = {"status": "working"}
        origin = "http://127.0.0.1:8765"
        with site.ThreadingHTTPServer(("127.0.0.1", 0), Portal) as server:
            server.desk = desk
            server.companion = True
            server.origins = {origin}
            server.pages = site.assets(report())
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                def request(method, path, source):
                    c = http.client.HTTPConnection("127.0.0.1", server.server_port, timeout=2)
                    try:
                        c.request(method, path, "{}", {"Content-Type": "application/json", "Origin": source,
                                                       "X-Review-Desk": "1"})
                        r = c.getresponse()
                        return r.status, r.getheader("Access-Control-Allow-Origin"), r.read()
                    finally:
                        c.close()

                for other in ("null", "https://foreign.invalid", origin + "0"):
                    self.assertEqual(request("OPTIONS", "/api/desk", other)[:2], (403, None))
                    self.assertEqual(request("POST", "/api/desk", other)[:2], (403, None))
                desk.create.assert_not_called()
                self.assertEqual(request("OPTIONS", "/api/desk", origin)[:2], (204, origin))
                status, cors, payload = request("POST", "/api/desk", origin)
                self.assertEqual((status, cors, json.loads(payload)), (202, origin, {"status": "working"}))
                self.assertEqual(request("POST", "/api/current", origin)[0], 404)
                self.assertEqual(request("POST", "/api/runs", origin)[0], 404)
                self.assertEqual(request("GET", "/api/desk/library", origin)[0], 404)
                server.companion = False
                self.assertEqual(request("POST", "/api/desk", "https://foreign.invalid")[0], 403)
                desk.create.assert_called_once()
            finally:
                server.shutdown()
                thread.join(timeout=3)

    def test_only_reads(self):
        with site.ThreadingHTTPServer(("127.0.0.1", 0), site.Viewer) as server:
            server.pages = site.assets(report())
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                for method, path, status in [
                    ("GET", "/healthz", 200), ("GET", "/workbench", 200),
                    ("GET", "/api/current/export.csv", 200), ("GET", "/api/current", 200),
                    ("GET", "/workbench.js", 200), ("GET", "/orchestration.js", 404),
                    ("GET", "/api/runs", 404), ("GET", "/api/blind-review", 404),
                    ("GET", "/../private.json", 404), ("POST", "/api/desk", 501),
                ]:
                    c = http.client.HTTPConnection(*server.server_address, timeout=3)
                    c.request(method, path)
                    response = c.getresponse()
                    self.assertEqual(response.status, status, path)
                    if path == "/workbench":
                        self.assertEqual(response.getheader("Cache-Control"), "no-store")
                        expected_policy = site.inline_policy(server.pages) + "; connect-src 'self' http://127.0.0.1:18767"
                        self.assertEqual(response.getheader("Content-Security-Policy"), expected_policy)
                    response.read()
                    c.close()
            finally:
                server.shutdown()
                thread.join(timeout=5)


if __name__ == "__main__":
    unittest.main()
