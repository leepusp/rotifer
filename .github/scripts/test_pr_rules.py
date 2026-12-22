"""Tests for pr_rules.py. Run with: python -m unittest discover -s .github/scripts"""

import json
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest import mock

import pr_rules

TEMPLATE = (Path(__file__).parents[1] / "pull_request_template.md").read_text(
    encoding="utf-8"
)

GOOD = """\
Closes #52

## Changed

Adds the PR template.

## Interface changes

None

## Review focus

The regular expressions.

Assisted by Claude
"""


def event(body, base="release/0.2.0", head="chore/52-x", head_repo="leepusp/rotifer"):
    repo = None if head_repo is None else {"full_name": head_repo}
    return {
        "pull_request": {
            "body": body,
            "base": {"ref": base, "repo": {"full_name": "leepusp/rotifer"}},
            "head": {"ref": head, "repo": repo},
        }
    }


class ClosedIssuesTest(unittest.TestCase):
    def test_every_github_keyword_counts(self):
        for keyword in ("close", "Closes", "closed", "fix", "FIXES", "fixed",
                        "resolve", "resolves", "Resolved", "Closes:"):
            with self.subTest(keyword=keyword):
                self.assertEqual(pr_rules.closed_issues(f"{keyword} #7"), {7})

    def test_plain_mentions_do_not_count(self):
        self.assertEqual(pr_rules.closed_issues("See #7 and closes#8"), set())

    def test_comments_are_ignored(self):
        self.assertEqual(pr_rules.closed_issues("<!-- Closes #7 -->"), set())

    def test_repeated_issue_counts_once(self):
        self.assertEqual(pr_rules.closed_issues("Closes #7. Fixes #7."), {7})


class SectionTextTest(unittest.TestCase):
    def test_section_stops_at_next_heading_of_same_level(self):
        body = "## Changed\n\nA\n\n### Detail\n\nB\n\n## Review focus\n\nC"
        self.assertEqual(pr_rules.section_text(body, "Changed"),
                         "A\n\n### Detail\n\nB")

    def test_missing_section_is_none(self):
        self.assertIsNone(pr_rules.section_text("## Changed\n\nA", "Review focus"))

    def test_comment_only_section_is_empty(self):
        body = "## Changed\n\n<!-- hint -->\n\n## Review focus\n\nC"
        self.assertEqual(pr_rules.section_text(body, "Changed"), "")

    def test_heading_match_ignores_case_and_trailing_hashes(self):
        self.assertEqual(pr_rules.section_text("## review FOCUS ##\nC", "Review focus"), "C")

    def test_headings_inside_fenced_code_are_ignored(self):
        body = "```\n## Review focus\nexample\n```\n\n## Review focus\n\n"
        self.assertEqual(pr_rules.section_text(body, "Review focus"), "")

    def test_fenced_code_counts_as_content_and_has_no_headings(self):
        body = "## Changed\n\n~~~python\n# a comment\nx = 1\n~~~\n\n## Review focus\nC"
        self.assertEqual(pr_rules.section_text(body, "Changed"), "(code block)")

    def test_indented_heading_is_recognised(self):
        self.assertEqual(pr_rules.section_text("   ## Changed\nA", "Changed"), "A")

    def test_changed_does_not_match_interface_changes(self):
        self.assertIsNone(pr_rules.section_text("## Interface changes\nNone", "Changed"))


class CheckTest(unittest.TestCase):
    def test_good_pull_request_passes(self):
        self.assertEqual(pr_rules.check_event(event(GOOD)), [])

    def test_unfilled_template_fails_every_content_rule(self):
        errors = pr_rules.check_event(event(TEMPLATE))
        self.assertEqual(len(errors), 4, errors)
        self.assertIn("exactly one issue", errors[0])
        for title in pr_rules.SECTIONS:
            self.assertTrue(any(f'"## {title}" section is empty' in e for e in errors))

    def test_empty_body_fails(self):
        errors = pr_rules.check_event(event(None))
        self.assertEqual(len(errors), 4, errors)
        self.assertTrue(all("missing" in e for e in errors[1:]))

    def test_two_closed_issues_fail(self):
        errors = pr_rules.check_event(event(GOOD + "\nCloses #53\n"))
        self.assertEqual(len(errors), 1)
        self.assertIn("(found: #52, #53)", errors[0])

    def test_feature_branch_into_master_fails(self):
        errors = pr_rules.check_event(event(GOOD, base="master"))
        self.assertEqual(len(errors), 1)
        self.assertIn("Only release/*", errors[0])

    def test_release_branch_into_master_needs_no_closing_line(self):
        body = GOOD.replace("Closes #52", "Release 0.2.0")
        self.assertEqual(
            pr_rules.check_event(event(body, base="master", head="release/0.2.0")), [])

    def test_release_branch_from_a_fork_into_master_fails(self):
        errors = pr_rules.check_event(
            event(GOOD, base="master", head="release/0.2.0", head_repo="someone/rotifer"))
        self.assertEqual(len(errors), 1)
        self.assertIn("Only release/*", errors[0])

    def test_deleted_fork_into_master_fails(self):
        errors = pr_rules.check_event(
            event(GOOD, base="master", head="release/0.2.0", head_repo=None))
        self.assertEqual(len(errors), 1)
        self.assertIn("Only release/*", errors[0])

    def test_release_pull_request_still_needs_filled_sections(self):
        errors = pr_rules.check_event(event("", base="master", head="release/0.2.0"))
        self.assertEqual(len(errors), 3, errors)
        self.assertTrue(all("missing" in e for e in errors))

    def test_windows_line_endings_pass(self):
        self.assertEqual(pr_rules.check_event(event(GOOD.replace("\n", "\r\n"))), [])


class MainTest(unittest.TestCase):
    def run_main(self, payload):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "event.json")
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(payload, handle)
            out = StringIO()
            with mock.patch.dict(os.environ, {"GITHUB_EVENT_PATH": path}), redirect_stdout(out):
                status = pr_rules.main()
        return status, out.getvalue()

    def test_passing_event_exits_zero(self):
        status, out = self.run_main(event(GOOD))
        self.assertEqual(status, 0)
        self.assertNotIn("::error", out)

    def test_failing_event_prints_annotations_and_exits_one(self):
        status, out = self.run_main(event(TEMPLATE))
        self.assertEqual(status, 1)
        self.assertEqual(out.count("::error title=PR rules::"), 4)


if __name__ == "__main__":
    unittest.main()
