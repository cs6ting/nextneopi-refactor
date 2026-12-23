from contextlib import redirect_stderr, redirect_stdout
from io import BytesIO, StringIO
import json
from pathlib import Path
import sys
from tarfile import open as tar_open
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from tools import pavilion_run


class PavilionSourceTest(TestCase):
    def setUp(self):
        self.repo = Path(self.enterContext(TemporaryDirectory()))
        (self.repo / ".git").write_text("gitdir: example")
        self.module = self.repo / "src" / "nextneopi" / "sample.py"
        self.module.parent.mkdir(parents=True)
        self.module.write_text("version = 1\n")
        self.enterContext(patch.object(pavilion_run, "REPO", self.repo))
        self.run_command = self.enterContext(patch.object(pavilion_run.subprocess, "run"))
        self.run_command.return_value.returncode = 0
        self.workflow = ["--remote-python", "/example/bin/python", "--", "--plan-only"]

    def invoke(self, *args):
        with patch.object(sys, "argv", ["pavilion_run.py", *args]), redirect_stderr(StringIO()):
            return pavilion_run.main()

    def local_digest(self):
        with redirect_stdout(StringIO()) as out:
            self.assertEqual(self.invoke("--check-only"), 0)
        self.run_command.assert_not_called()
        return out.getvalue().strip()

    def test_worktree_requires_verified_source_and_rejects_drift(self):
        digest = self.local_digest()
        self.assertEqual(len(digest), 64)
        with self.assertRaises(SystemExit):
            self.invoke(*self.workflow)
        self.module.write_text("version = 2\n")
        for args in (self.workflow, ["--check-only"]):
            with self.assertRaises(SystemExit):
                self.invoke("--expected-source", digest, *args)
        self.run_command.assert_not_called()

    def test_pinned_worktree_packages_only_verified_sources(self):
        digest = self.local_digest()
        self.assertEqual(self.invoke("--expected-source", digest, *self.workflow), 0)
        self.run_command.assert_called_once()
        call = self.run_command.call_args
        self.assertIn(digest, call.args[0][-1])
        with tar_open(fileobj=BytesIO(call.kwargs["input"]), mode="r:gz") as archive:
            self.assertEqual(archive.getnames(), ["nextneopi/sample.py"])
            self.assertEqual(archive.extractfile("nextneopi/sample.py").read(), self.module.read_bytes())

    def test_background_mode_requires_real_run_and_absolute_directory(self):
        digest = self.local_digest()
        prefix = ("--expected-source", digest, "--remote-python", "/example/bin/python", "--background-dir")
        for path, extra in (("relative", []), ("/case", ["--plan-only"])):
            with self.assertRaises(SystemExit):
                self.invoke(*prefix, path, "--", *extra)
        self.run_command.assert_not_called()
        self.assertEqual(self.invoke(*prefix, "/case", "--", "--output", "/case/result"), 0)
        self.assertIn("/case", self.run_command.call_args.args[0][-1])
        compile(pavilion_run.REMOTE_RUN, "remote", "exec")

    def test_current_rejects_historical_metadata_and_drift_before_connecting(self):
        pin = self.repo / "SOURCE_VERSION.json"
        identity = {"source_directory": "src/nextneopi", "source_sha256": self.local_digest()}
        for content in ("{", "[]", json.dumps(identity), json.dumps({"channel": "current"})):
            pin.write_text(content)
            with self.assertRaises(SystemExit):
                self.invoke("--expected-source", "current", *self.workflow)
        pin.write_text(json.dumps(dict(identity, channel="current")))
        with redirect_stdout(StringIO()) as out:
            self.assertEqual(self.invoke("--expected-source", "current", "--check-only"), 0)
        self.assertEqual(out.getvalue().strip(), identity["source_sha256"])
        self.module.write_text("version = 2\n")
        with self.assertRaises(SystemExit):
            self.invoke("--expected-source", "current", *self.workflow)
        self.run_command.assert_not_called()

    def test_archive_marker_still_blocks_pinned_worktree(self):
        digest = self.local_digest()
        (self.repo / ".pavilion-archive").write_text("archived")
        with self.assertRaises(SystemExit):
            self.invoke("--expected-source", digest, *self.workflow)
        self.run_command.assert_not_called()

    def test_profile_is_explicit_and_verified_before_ssh(self):
        digest = self.local_digest()
        pin = self.repo / "SOURCE_VERSION.json"
        identity = {"channel": "current", "source_directory": "src/nextneopi", "source_sha256": digest}
        pin.write_text(json.dumps(identity))
        for switches in ([], ["--profile", "old"], ["--profile", "accuracy", "--profile=accelerated"]):
            with self.assertRaises(SystemExit):
                self.invoke(*self.workflow, *switches)
        with self.assertRaises(SystemExit):
            self.invoke("--expected-source", "0" * 64, *self.workflow, "--profile=accuracy")
        pin.write_text(json.dumps(dict(identity, launcher_sha256="bad")))
        with self.assertRaises(SystemExit):
            self.invoke(*self.workflow, "--profile=accuracy")
        self.run_command.assert_not_called()
        pin.write_text(json.dumps(identity))
        for name in ("single-thread", "multi-thread"):
            self.assertEqual(self.invoke(*self.workflow, "--profile", name), 0)
            command = self.run_command.call_args.args[0][-1]
            self.assertIn(digest, command)
            self.assertTrue(command.endswith("--profile " + name))
        for old, current in ((["--profile", "accuracy"], "--profile single-thread"),
                             (["--profile=accelerated"], "--profile=multi-thread")):
            with self.assertWarns(FutureWarning):
                self.assertEqual(self.invoke(*self.workflow, *old), 0)
            self.assertTrue(self.run_command.call_args.args[0][-1].endswith(current))
