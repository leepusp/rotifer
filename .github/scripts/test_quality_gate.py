"""Tests for quality_gate.py.

Run: python -m unittest discover -s .github/scripts
"""

import contextlib
import io
import json
import unittest
from collections.abc import Callable
from unittest import mock

import quality_gate
from quality_gate import (
    changed_lines,
    diff_size,
    escapes,
    filter_findings,
    main,
    new_files,
    size_verdict,
    stray_files,
)

DIFF_CHANGE = """diff --git a/lib/a.py b/lib/a.py
--- a/lib/a.py
+++ b/lib/a.py
@@ -1 +1 @@
-old
+new
"""

DIFF_NEW = """diff --git a/new.py b/new.py
--- /dev/null
+++ b/new.py
@@ -0,0 +1 @@
+hello
"""

DIFF_DELETED = """diff --git a/gone.py b/gone.py
--- a/gone.py
+++ /dev/null
@@ -1 +0,0 @@
-goodbye
"""

DIFF_DEL_LINES = """diff --git a/f.py b/f.py
--- a/f.py
+++ b/f.py
@@ -1,2 +0,0 @@
-a
-b
"""

DIFF_TRICKY = """diff --git a/t.py b/t.py
--- /dev/null
+++ b/t.py
@@ -0,0 +1,2 @@
+++ hello
+world
"""

DIFF_NO_NEWLINE = r"""diff --git a/n.py b/n.py
--- /dev/null
+++ b/n.py
@@ -0,0 +1 @@
+hello
\ No newline at end of file
"""

DIFF_SPACE = """diff --git a/my file.py b/my file.py
--- a/my file.py
+++ b/my file.py\t
@@ -1 +1 @@
-old
+new
"""

DIFF_MULTI_HUNK = """diff --git a/m.py b/m.py
--- a/m.py
+++ b/m.py
@@ -1,2 +0,0 @@
-a
-b
@@ -10,0 +11,2 @@
+c
+d
"""

DIFF_SUPPRESSIONS = """diff --git a/lib/a.py b/lib/a.py
--- a/lib/a.py
+++ b/lib/a.py
@@ -1 +1,5 @@
-x
+# noqa: E501
+y  # type: ignore
+z  # pragma: no cover
+w  # pragma: no mutate
+v  # nosec
"""

EXCLUDED_NUMSTAT = (
    "1\t0\ttest/x.py\n"
    "1\t0\tdocs/x.md\n"
    "1\t0\tchangelog.d/x\n"
    "1\t0\ty.lock\n"
    "1\t0\ty.md\n"
    "1\t0\tok.py\n"
)


def make_finding(path: str, line: int) -> dict:
    """Build a realistic ruff check finding with an absolute path."""
    return {
        "code": "E501",
        "filename": f"/repo/{path}",
        "location": {"row": line, "column": 1},
        "message": "Line too long",
    }


def make_format_finding(path: str) -> dict:
    """Build a realistic ruff format finding with an absolute path."""
    return {
        "code": "unformatted",
        "filename": f"/repo/{path}",
        "location": {"row": 1, "column": 2},
        "message": "File would be reformatted",
    }


def gate_runner(
    diff: str,
    name_status: str,
    numstat: str,
    check: tuple[int, str] = (0, "[]"),
    fmt: tuple[int, str] = (0, "[]"),
) -> Callable[..., mock.Mock]:
    """Return a fake subprocess.run for the gate commands."""

    def run(cmd: list[str], **kwargs: object) -> mock.Mock:
        """Answer the git and ruff commands with canned results."""
        if cmd[0] == "git":
            stdout = {
                "-U0": diff,
                "--name-status": name_status,
                "--numstat": numstat,
                "rev-parse": "/repo\n",
            }
            for flag, text in stdout.items():
                if flag in cmd:
                    return mock.Mock(returncode=0, stdout=text.encode(), stderr=b"")
        if cmd[0] == "ruff":
            code, output = check if cmd[1] == "check" else fmt
            return mock.Mock(returncode=code, stdout=output, stderr="")
        raise AssertionError(f"unexpected command: {cmd}")

    return run


def ruff_called(runner: mock.Mock) -> bool:
    """Return whether the runner was asked to run ruff."""
    return any(call.args[0][0] == "ruff" for call in runner.call_args_list)


class ChangedLinesTest(unittest.TestCase):
    """Tests for changed_lines."""

    def test_omitted_count(self) -> None:
        """An omitted count in a hunk header means one."""
        self.assertEqual(changed_lines(DIFF_CHANGE), {"lib/a.py": {1}})

    def test_deleted_file(self) -> None:
        """A file deleted by the diff is not in the result."""
        self.assertEqual(changed_lines(DIFF_DELETED), {})

    def test_deletion_only_hunk(self) -> None:
        """A hunk with no added line adds nothing."""
        self.assertEqual(changed_lines(DIFF_DEL_LINES), {"f.py": set()})

    def test_several_files(self) -> None:
        """Line numbers are collected per file."""
        result = changed_lines(DIFF_CHANGE + DIFF_NEW)
        self.assertEqual(result, {"lib/a.py": {1}, "new.py": {1}})

    def test_added_line_starting_with_prefix(self) -> None:
        """An added line that starts with ``++`` is not a file header."""
        self.assertEqual(changed_lines(DIFF_TRICKY), {"t.py": {1, 2}})

    def test_no_newline_marker(self) -> None:
        """A no-newline marker line does not shift the counts."""
        self.assertEqual(changed_lines(DIFF_NO_NEWLINE), {"n.py": {1}})

    def test_tab_after_path_with_space(self) -> None:
        """The tab git appends to a path with a space is stripped."""
        self.assertEqual(changed_lines(DIFF_SPACE), {"my file.py": {1}})

    def test_hunk_counts(self) -> None:
        """A deletion hunk does not shift the next hunk's line numbers."""
        self.assertEqual(changed_lines(DIFF_MULTI_HUNK), {"m.py": {11, 12}})


class NewFilesTest(unittest.TestCase):
    """Tests for new_files."""

    def test_only_status_a(self) -> None:
        """Only the files with status ``A`` are new."""
        result = new_files("A\tx.py\nM\ty.py\nD\tz.py\n")
        self.assertEqual(result, {"x.py"})

    def test_empty_input(self) -> None:
        """An empty input has no new files."""
        self.assertEqual(new_files(""), set())


class FilterFindingsTest(unittest.TestCase):
    """Tests for filter_findings."""

    def test_changed_line_is_kept(self) -> None:
        """A finding on a changed line is kept and relativized."""
        changed = {"lib/a.py": {1}}
        finding = make_finding("lib/a.py", 1)
        kept = filter_findings([finding], changed, set(), "/repo")
        self.assertEqual(kept[0]["filename"], "lib/a.py")

    def test_new_file_is_kept(self) -> None:
        """A finding in a new file is kept."""
        finding = make_finding("new.py", 1)
        kept = filter_findings([finding], {}, {"new.py"}, "/repo")
        self.assertEqual(kept[0]["filename"], "new.py")

    def test_unchanged_line_is_dropped(self) -> None:
        """A finding on a line that did not change is dropped."""
        finding = make_finding("lib/a.py", 9)
        kept = filter_findings([finding], {"lib/a.py": {1}}, set(), "/repo")
        self.assertEqual(kept, [])

    def test_unknown_file_is_dropped(self) -> None:
        """A finding in a file that did not change is dropped."""
        finding = make_finding("other.py", 1)
        kept = filter_findings([finding], {}, set(), "/repo")
        self.assertEqual(kept, [])


class DiffSizeTest(unittest.TestCase):
    """Tests for diff_size."""

    def test_sums_added_and_deleted(self) -> None:
        """The size is the sum of added and deleted lines."""
        self.assertEqual(diff_size("1\t2\ta.py\n"), 3)

    def test_binary_counts_zero(self) -> None:
        """Binary entries count 0."""
        self.assertEqual(diff_size("-\t-\tbin\n1\t0\tok.py\n"), 1)

    def test_excluded_paths(self) -> None:
        """Excluded paths are not counted."""
        self.assertEqual(diff_size(EXCLUDED_NUMSTAT), 1)

    def test_empty_input(self) -> None:
        """An empty input has size 0."""
        self.assertEqual(diff_size(""), 0)

    def test_test_files_anywhere_are_not_counted(self) -> None:
        """Test files outside test/ are not counted."""
        numstat = (
            "50\t0\t.github/scripts/test_x.py\n5\t0\tlib/conftest.py\n2\t0\tx.py\n"
        )
        self.assertEqual(diff_size(numstat), 2)


class SizeVerdictTest(unittest.TestCase):
    """Tests for size_verdict."""

    def test_limits(self) -> None:
        """The boundaries are 400, 800 and 801 lines."""
        self.assertEqual(size_verdict(400, "")[0], "ok")
        self.assertEqual(size_verdict(401, "")[0], "warning")
        self.assertEqual(size_verdict(800, "")[0], "warning")
        self.assertEqual(size_verdict(801, "")[0], "error")

    def test_size_exception_section(self) -> None:
        """A non-empty size exception section turns an error into a warning."""
        verdict, _ = size_verdict(900, "## Size exception\n- too big\n")
        self.assertEqual(verdict, "warning")

    def test_empty_size_exception_section(self) -> None:
        """An empty size exception section does not help."""
        verdict, _ = size_verdict(900, "## Size exception\n")
        self.assertEqual(verdict, "error")

    def test_heading_must_match_exactly(self) -> None:
        """A heading that only starts with the text is not the section."""
        verdict, _ = size_verdict(900, "## Size exception extra\n- too big\n")
        self.assertEqual(verdict, "error")

    def test_html_comment_is_not_a_justification(self) -> None:
        """A template hint alone leaves the section empty."""
        body = "## Size exception\n<!-- Explain why this PR\ncannot be split. -->\n"
        self.assertEqual(size_verdict(900, body)[0], "error")

    def test_crlf_and_trailing_space(self) -> None:
        """CRLF line ends and trailing spaces still match the heading."""
        verdict, _ = size_verdict(900, "## Size exception   \r\n- too big\r\n")
        self.assertEqual(verdict, "warning")


class StrayFilesTest(unittest.TestCase):
    """Tests for stray_files."""

    def test_stray_name_patterns(self) -> None:
        """Basenames matching the stray patterns are strays."""
        new = {
            "Untitled1.py",
            "scratch.py",
            "tmp1.txt",
            "a.orig",
            "b.rej",
            "c.bak",
            "d~",
        }
        expected = [
            "Untitled1.py",
            "a.orig",
            "b.rej",
            "c.bak",
            "d~",
            "scratch.py",
            "tmp1.txt",
        ]
        self.assertEqual(stray_files(new), expected)

    def test_not_stray_files(self) -> None:
        """Allowed root files, lib/ paths and docs/ notebooks are not strays."""
        new = {"README.md", "pyproject.toml", "lib/x.py", "docs/a.ipynb", "test/x.py"}
        self.assertEqual(stray_files(new), [])

    def test_notebook_outside_docs(self) -> None:
        """A notebook outside docs/ is a stray."""
        self.assertEqual(stray_files({"a.ipynb"}), ["a.ipynb"])

    def test_unknown_root_file(self) -> None:
        """A root-level file that is not allowed is a stray."""
        self.assertEqual(stray_files({"newroot.txt"}), ["newroot.txt"])

    def test_root_allowlist(self) -> None:
        """Every allowed root file passes."""
        for name in quality_gate._ROOT_ALLOWED:
            self.assertEqual(stray_files({name}), [], name)

    def test_patterns_inside_lib(self) -> None:
        """The stray patterns also apply inside lib/."""
        new = {"lib/scratch.py", "lib/tmp1.txt", "lib/a.orig", "lib/b~"}
        self.assertEqual(
            stray_files(new),
            ["lib/a.orig", "lib/b~", "lib/scratch.py", "lib/tmp1.txt"],
        )


class EscapesTest(unittest.TestCase):
    """Tests for escapes."""

    def test_markers_in_added_lines(self) -> None:
        """Each suppression marker in an added line is reported."""
        found = escapes(DIFF_SUPPRESSIONS)
        expected = [
            ("lib/a.py", 1, "# noqa"),
            ("lib/a.py", 2, "# type: ignore"),
            ("lib/a.py", 3, "# pragma: no cover"),
            ("lib/a.py", 4, "# pragma: no mutate"),
            ("lib/a.py", 5, "# nosec"),
        ]
        self.assertEqual(found, expected)

    def test_no_marker(self) -> None:
        """An added line without a marker is not reported."""
        diff = "diff --git a/a.py b/a.py\n--- a/a.py\n+++ b/a.py\n@@ -1 +1 @@\n-x\n+y\n"
        self.assertEqual(escapes(diff), [])


class AnnotateTest(unittest.TestCase):
    """Tests for _annotate."""

    def test_message_and_path_escapes(self) -> None:
        """Percent, CR, LF, colon and comma are escaped where required."""
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            quality_gate._annotate("error", "100% bad\r\nnext", "a:b,c%.py", 3)
        self.assertEqual(
            stdout.getvalue(),
            "::error file=a%3Ab%2Cc%25.py,line=3::100%25 bad%0D%0Anext\n",
        )

    def test_no_path(self) -> None:
        """An annotation without a path has no properties."""
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            quality_gate._annotate("notice", "hello")
        self.assertEqual(stdout.getvalue(), "::notice::hello\n")


class GitTest(unittest.TestCase):
    """Tests for the git helpers."""

    def test_git_failure_raises_with_stderr(self) -> None:
        """A failing git command raises with git's stderr."""
        failed = mock.Mock(
            returncode=128, stdout=b"", stderr=b"fatal: not a repository\n"
        )
        with (
            mock.patch("subprocess.run", return_value=failed),
            self.assertRaises(RuntimeError) as raised,
        ):
            quality_gate._git("diff")
        self.assertIn("fatal: not a repository", str(raised.exception))


class MainTest(unittest.TestCase):
    """Tests for main."""

    def test_bad_arguments(self) -> None:
        """Bad arguments exit 2."""
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            self.assertEqual(main([]), 2)
            self.assertEqual(main(["only-base"]), 2)
        self.assertIn("usage:", stderr.getvalue())

    def test_clean_pass(self) -> None:
        """A clean diff with no Python files exits 0."""
        diff = (
            "diff --git a/docs/a.md b/docs/a.md\n"
            "--- a/docs/a.md\n"
            "+++ b/docs/a.md\n"
            "@@ -1 +1 @@\n"
            "-a\n"
            "+b\n"
        )
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner(diff, "M\tdocs/a.md\n", "1\t0\tdocs/a.md\n"),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 0)
        self.assertIn("::notice::The diff has 0 changed lines.", stdout.getvalue())

    def test_ruff_check_finding_fails(self) -> None:
        """A ruff finding on a changed line fails the gate."""
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner(
                DIFF_CHANGE,
                "M\tlib/a.py\n",
                "1\t1\tlib/a.py\n",
                check=(1, json.dumps([make_finding("lib/a.py", 1)])),
            ),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn(
            "::error file=lib/a.py,line=1::E501 Line too long",
            stdout.getvalue(),
        )

    def test_ruff_exit_code_2_fails(self) -> None:
        """A ruff crash is reported as an error."""
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner(
                DIFF_CHANGE, "M\tlib/a.py\n", "1\t1\tlib/a.py\n", check=(2, "")
            ),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn("::error::ruff check failed with exit code 2", stdout.getvalue())

    def test_ruff_check_exit_code_1_without_findings_fails(self) -> None:
        """An empty finding list with exit code 1 is still an error."""
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner(
                DIFF_CHANGE, "M\tlib/a.py\n", "1\t1\tlib/a.py\n", check=(1, "[]")
            ),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn("::error::ruff check failed with exit code 1", stdout.getvalue())

    def test_git_failure_fails(self) -> None:
        """A git failure is reported and exits 1."""
        stdout = io.StringIO()
        failed = mock.Mock(
            returncode=128, stdout=b"", stderr=b"fatal: not a repository\n"
        )
        with (
            mock.patch("subprocess.run", return_value=failed),
            contextlib.redirect_stdout(stdout),
        ):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn("fatal: not a repository", stdout.getvalue())

    def test_no_python_files_never_calls_ruff(self) -> None:
        """A diff without Python files does not run ruff."""
        runner = mock.Mock(
            side_effect=gate_runner(
                "",
                "M\tdocs/a.md\n",
                "1\t0\tdocs/a.md\n",
            )
        )
        with (
            mock.patch("subprocess.run", runner),
            contextlib.redirect_stdout(io.StringIO()),
        ):
            self.assertEqual(main(["base", "head"]), 0)
        self.assertFalse(ruff_called(runner))

    def test_empty_new_python_file_is_checked(self) -> None:
        """An empty new Python file has no hunk but is given to ruff."""
        runner = mock.Mock(side_effect=gate_runner("", "A\tlib/e.py\n", ""))
        with (
            mock.patch("subprocess.run", runner),
            contextlib.redirect_stdout(io.StringIO()),
        ):
            self.assertEqual(main(["base", "head"]), 0)
        self.assertTrue(ruff_called(runner))

    def test_deleted_python_file_not_checked(self) -> None:
        """A deleted Python file is not given to ruff."""
        runner = mock.Mock(
            side_effect=gate_runner(DIFF_DELETED, "D\tgone.py\n", "0\t1\tgone.py\n")
        )
        with (
            mock.patch("subprocess.run", runner),
            contextlib.redirect_stdout(io.StringIO()),
        ):
            self.assertEqual(main(["base", "head"]), 0)
        self.assertFalse(ruff_called(runner))

    def test_format_error_names_files(self) -> None:
        """A format failure names only the files ruff would reformat."""
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner(
                DIFF_NEW,
                "A\tnew.py\n",
                "1\t0\tnew.py\n",
                fmt=(1, json.dumps([make_format_finding("new.py")])),
            ),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn(
            "::error file=new.py,line=1::unformatted File would be reformatted",
            stdout.getvalue(),
        )

    def test_format_exit_code_1_without_findings_fails(self) -> None:
        """An empty finding list with exit code 1 is still an error."""
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner(
                DIFF_NEW, "A\tnew.py\n", "1\t0\tnew.py\n", fmt=(1, "[]")
            ),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn(
            "::error::ruff format --check failed with exit code 1", stdout.getvalue()
        )

    def test_stray_file_fails(self) -> None:
        """A new root-level file that is not allowed fails the gate."""
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner("", "A\tstray.txt\n", ""),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn(
            "::error file=stray.txt::stray file: stray.txt",
            stdout.getvalue(),
        )

    def test_oversized_diff_fails(self) -> None:
        """A diff larger than 800 lines fails unless the body allows it."""
        stdout = io.StringIO()
        patcher = mock.patch(
            "subprocess.run",
            side_effect=gate_runner("", "", "900\t0\tbig.py\n"),
        )
        with patcher, contextlib.redirect_stdout(stdout):
            code = main(["base", "head"])
        self.assertEqual(code, 1)
        self.assertIn("::error::The diff has 900 changed lines", stdout.getvalue())


if __name__ == "__main__":
    unittest.main()
