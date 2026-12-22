"""Tests for commit_rules.py. Run: python -m unittest discover -s .github/scripts"""

import os
import subprocess
import tempfile
import unittest
from pathlib import Path

from commit_rules import ai_coauthors, changed_paths, check, main, protected_changes

AGENT = {"pr_author": "rotifer-agent[bot]", "agent_login": "rotifer-agent[bot]",
         "agent_email": "maintainer@example.org"}


class AiCoauthors(unittest.TestCase):
    def test_finds_ai_trailers(self):
        message = ("Fix parser\n\nCo-Authored-By: Claude Opus <noreply@anthropic.com>\n"
                   "co-authored-by: Copilot <175728472+Copilot@users.noreply.github.com>\n")
        found = ai_coauthors(message)
        self.assertEqual(len(found), 2)
        self.assertEqual(found[0], "Co-Authored-By: Claude Opus <noreply@anthropic.com>")

    def test_ignores_human_coauthors_and_body_text(self):
        message = ("Explain how claude.md works\n\n"
                   "Co-Authored-By: Ana Silva <ana@example.org>\n"
                   "Co-Authored-By: Devin Smith <devin@example.org>\n")
        self.assertEqual(ai_coauthors(message), [])

    def test_finds_indented_trailers_and_bot_accounts(self):
        message = ("x\n\n  Co-authored-by: jules <google-labs-jules[bot]@users.noreply.github.com>\n"
                   "Co-authored-by: Aider <noreply@aider.chat>\n")
        self.assertEqual(len(ai_coauthors(message)), 2)


class ProtectedChanges(unittest.TestCase):
    def test_matches_prefix_and_exact_path_only(self):
        paths = ["pkg/private/a.py", "pkg/private", "pkg/privateer.py", "other.py"]
        self.assertEqual(protected_changes(paths, ["pkg/private/", ""]),
                         ["pkg/private/a.py", "pkg/private"])

    def test_no_prefixes_protects_nothing(self):
        self.assertEqual(protected_changes(["a.py"], []), [])


class Check(unittest.TestCase):
    def test_clean_pull_request_passes(self):
        commits = [("a" * 40, "maintainer@example.org", "Add x\n")]
        self.assertEqual(check(commits, ["lib/x.py"], **AGENT, protected=["bin"]), [])

    def test_ai_trailer_fails(self):
        commits = [("a" * 40, "x@example.org", "Add x\n\nCo-Authored-By: Claude <c@a.com>\n")]
        errors = check(commits, [])
        self.assertEqual(len(errors), 1)
        self.assertIn("aaaaaaaaaaaa", errors[0])

    def test_agent_commit_by_someone_else_fails(self):
        commits = [("b" * 40, "bot@example.org", "Add x\n")]
        self.assertEqual(len(check(commits, [], **AGENT)), 1)

    def test_author_rule_applies_only_to_the_agent(self):
        commits = [("b" * 40, "someone@example.org", "Add x\n")]
        rules = {**AGENT, "pr_author": "a-human"}
        self.assertEqual(check(commits, [], **rules), [])

    def test_author_rule_skipped_when_unset(self):
        commits = [("b" * 40, "someone@example.org", "Add x\n")]
        self.assertEqual(check(commits, [], pr_author="rotifer-agent[bot]"), [])

    def test_protected_path_fails_with_generic_message(self):
        errors = check([], ["bin/tool"], protected=["bin"])
        self.assertEqual(errors, ["bin/tool is a maintainer-only path. "
                                  "Ask the maintainer before changing it."])


class ChangedPaths(unittest.TestCase):
    def git(self, *args):
        subprocess.run(["git", "-C", self.repo, *args], check=True, capture_output=True)

    def test_renames_and_non_ascii_names_are_seen(self):
        with tempfile.TemporaryDirectory() as self.repo:
            self.git("init", "-q", "-b", "main")
            self.git("config", "user.email", "t@example.org")
            self.git("config", "user.name", "t")
            (Path(self.repo) / "guarded").mkdir()
            (Path(self.repo) / "guarded" / "a.txt").write_text("a\n")
            self.git("add", ".")
            self.git("commit", "-q", "-m", "base")
            self.git("mv", "guarded/a.txt", "moved.txt")
            (Path(self.repo) / "guarded" / "é.txt").write_text("b\n")
            self.git("add", ".")
            self.git("commit", "-q", "-m", "head")
            cwd = os.getcwd()
            os.chdir(self.repo)
            try:
                paths = changed_paths("HEAD~1", "HEAD")
            finally:
                os.chdir(cwd)
        self.assertEqual(protected_changes(paths, ["guarded"]),
                         ["guarded/a.txt", "guarded/é.txt"])


class MessageFile(unittest.TestCase):
    def run_hook(self, message):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as handle:
            handle.write(message)
        try:
            return main(["--message-file", handle.name])
        finally:
            os.unlink(handle.name)

    def test_hook_rejects_ai_trailer(self):
        self.assertEqual(self.run_hook("x\n\nCo-Authored-By: Claude <c@a.com>\n"), 1)

    def test_hook_accepts_plain_message(self):
        self.assertEqual(self.run_hook("x\n"), 0)

    def test_bad_arguments_exit_2(self):
        self.assertEqual(main([]), 2)


if __name__ == "__main__":
    unittest.main()
