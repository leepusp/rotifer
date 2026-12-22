"""Tests for stop_checks.py. Run: python -m unittest discover -s .claude/hooks"""

import io
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import stop_checks


class ChangedFiles(unittest.TestCase):
    def test_lists_committed_and_untracked_changes_from_the_root(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            def git(*args):
                subprocess.run(["git", "-C", tmp, *args], check=True, capture_output=True)

            git("init", "-q", "-b", "main")
            git("config", "user.email", "t@example.org")
            git("config", "user.name", "t")
            (root / "sub").mkdir()
            (root / "sub" / "kept.py").write_text("x = 1\n")
            git("add", ".")
            git("commit", "-q", "-m", "base")
            (root / "sub" / "kept.py").write_text("x = 2\n")
            (root / "sub" / "new.py").write_text("y = 1\n")
            self.assertEqual(stop_checks.changed_files(root), ["sub/kept.py", "sub/new.py"])


class Main(unittest.TestCase):
    def run_main(self, event):
        with mock.patch("sys.stdin", io.StringIO(event)):
            return stop_checks.main()

    def test_does_nothing_when_already_continuing(self):
        with mock.patch.object(stop_checks.subprocess, "run") as run:
            self.assertEqual(self.run_main('{"stop_hook_active": true}'), 0)
        run.assert_not_called()

    def test_failing_checks_block_the_stop(self):
        failed = subprocess.CompletedProcess([], 1, stdout="detect private key...Failed\n", stderr="")
        with mock.patch.object(stop_checks.shutil, "which", return_value="/bin/pre-commit"), \
             mock.patch.object(stop_checks, "changed_files", return_value=["a.py"]), \
             mock.patch.object(stop_checks.subprocess, "run", return_value=failed), \
             mock.patch("sys.stderr", io.StringIO()) as err:
            self.assertEqual(self.run_main("{}"), 2)
        self.assertIn("Failed", err.getvalue())

    def test_passing_checks_allow_the_stop(self):
        passed = subprocess.CompletedProcess([], 0, stdout="", stderr="")
        with mock.patch.object(stop_checks.shutil, "which", return_value="/bin/pre-commit"), \
             mock.patch.object(stop_checks, "changed_files", return_value=["a.py"]), \
             mock.patch.object(stop_checks.subprocess, "run", return_value=passed):
            self.assertEqual(self.run_main("{}"), 0)


if __name__ == "__main__":
    unittest.main()
