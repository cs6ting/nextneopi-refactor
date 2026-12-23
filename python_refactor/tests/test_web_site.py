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
                        self.assertEqual(response.getheader("Content-Security-Policy"), site.inline_policy(server.pages))
                    response.read()
                    c.close()
            finally:
                server.shutdown()
                thread.join(timeout=5)


if __name__ == "__main__":
    unittest.main()
