"""Quality gate for pull requests (#191).

A pull request passes when:

- every changed Python file passes ``ruff check``;
- every new Python file passes ``ruff format --check``;
- the diff is small enough, unless the PR body has a non-empty
  ``## Size exception`` section;
- no stray file is added.

Suppression comments on added lines are only reported, not a failure.

Usage:

- in GitHub Actions: ``python .github/scripts/quality_gate.py BASE HEAD``,
  with ``PR_BODY`` in the environment.
"""

import fnmatch
import json
import os
import re
import subprocess
import sys
from pathlib import Path

_COMMENT = re.compile(r"<!--.*?-->", re.DOTALL)

_HUNK = re.compile(r"^@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@")

_STRAY_PATTERNS = ("Untitled*", "scratch*", "tmp*", "*.orig", "*.rej", "*.bak", "*~")

_ROOT_ALLOWED = {
    "README.md",
    "CHANGELOG.md",
    "CONTRIBUTING.md",
    "CODE_OF_CONDUCT.md",
    "GOVERNANCE.md",
    "SECURITY.md",
    "LICENSE",
    "MANIFEST.in",
    "pyproject.toml",
    "towncrier.toml",
    "environment.yml",
    "AGENTS.md",
    "CLAUDE.md",
    ".gitignore",
    ".pre-commit-config.yaml",
}

_SUPPRESSIONS = (
    "# noqa",
    "# type: ignore",
    "# pragma: no cover",
    "# pragma: no mutate",
    "# nosec",
)


def _git(*args: str) -> str:
    """Run git and return its stdout.

    Raise ``RuntimeError`` with git's stderr when git fails.
    """
    proc = subprocess.run(
        ["git", "-c", "core.quotePath=false", *args],
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        stderr = proc.stderr.decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"git {' '.join(args)} failed: {stderr}")
    return proc.stdout.decode("utf-8", errors="replace")


def _repo_root() -> str:
    """Return the root directory of the git repository."""
    return _git("rev-parse", "--show-toplevel").strip()


def _relative(path: str, root: str) -> str:
    """Return ``path`` relative to the repository root."""
    try:
        return str(Path(path).relative_to(Path(root)))
    except ValueError:
        return path


def _parse_diff(diff: str) -> tuple[set[str], list[tuple[str, int, str]]]:
    """Return the changed files and the added lines of a ``-U0`` diff.

    The added lines are ``(path, line number, text)``. Deleted files are
    skipped, and the tab git appends to a path with a space is removed.
    """
    files: set[str] = set()
    added: list[tuple[str, int, str]] = []
    path: str | None = None
    new_line = 0
    new_left = 0
    for line in diff.split("\n"):
        if new_left > 0 and line.startswith("+"):
            if path is not None:
                added.append((path, new_line, line[1:]))
            new_line += 1
            new_left -= 1
            continue
        if new_left > 0 and line.startswith(("\\", "-")):
            continue
        new_left = 0
        if line.startswith("+++ "):
            name = line[4:].removesuffix("\t")
            if name == "/dev/null":
                path = None
            else:
                path = name.removeprefix("b/")
                files.add(path)
        elif line.startswith("@@"):
            match = _HUNK.match(line)
            if match is not None:
                new_line = int(match.group(3))
                new_left = int(match.group(4)) if match.group(4) is not None else 1
    return files, added


def changed_lines(diff: str) -> dict[str, set[int]]:
    """Return the changed new-side line numbers per file.

    The diff is the output of ``git diff -U0 --no-renames BASE...HEAD``.
    Deleted files are skipped.
    """
    files, added = _parse_diff(diff)
    changed: dict[str, set[int]] = {path: set() for path in files}
    for path, line, _ in added:
        changed[path].add(line)
    return changed


def new_files(name_status: str) -> set[str]:
    """Return the paths of the files that the diff adds."""
    files: set[str] = set()
    for line in name_status.split("\n"):
        parts = line.split("\t")
        if len(parts) > 1 and parts[0].startswith("A"):
            files.add(parts[1])
    return files


def filter_findings(
    findings: list[dict], changed: dict[str, set[int]], new: set[str], root: str
) -> list[dict]:
    """Return the findings in new files or on changed lines.

    Ruff reports absolute file names; they are made relative to ``root``,
    the repository root.
    """
    kept: list[dict] = []
    for finding in findings:
        path = finding["filename"]
        if Path(path).is_absolute():
            path = _relative(path, root)
        line = finding["location"]["row"]
        if path in new or (path in changed and line in changed[path]):
            item = dict(finding)
            item["filename"] = path
            kept.append(item)
    return kept


def _excluded_path(path: str) -> bool:
    """Return whether the path is excluded from the size count."""
    top = path.split("/", 1)[0]
    if top in {"test", "docs", "changelog.d"}:
        return True
    name = path.rsplit("/", 1)[-1]
    if name.startswith("test_") or name == "conftest.py":
        return True
    return name.endswith(".md") or name.endswith(".lock")


def diff_size(numstat: str) -> int:
    """Return the number of added and deleted lines.

    Paths under ``test/``, ``docs/``, ``changelog.d/``, test files
    (``test_*`` and ``conftest.py``) anywhere, and files ending in ``.md``
    or ``.lock`` are excluded. Binary entries count 0.
    """
    total = 0
    for line in numstat.split("\n"):
        parts = line.split("\t", 2)
        if len(parts) != 3:
            continue
        added, deleted, path = parts
        if added == "-" or deleted == "-":
            continue
        if _excluded_path(path):
            continue
        total += int(added) + int(deleted)
    return total


def _has_size_exception(pr_body: str) -> bool:
    """Return whether ``pr_body`` has a non-empty size exception section.

    HTML comments (template hints) do not count as text.
    """
    lines = _COMMENT.sub("", pr_body.replace("\r\n", "\n")).split("\n")
    for index, line in enumerate(lines):
        if line.rstrip() != "## Size exception":
            continue
        for follow in lines[index + 1 :]:
            if follow.startswith("## "):
                return False
            if follow.strip():
                return True
        return False
    return False


def size_verdict(size: int, pr_body: str) -> tuple[str, str]:
    """Return ``(verdict, message)`` for the diff size.

    A diff of more than 800 lines is an error unless the PR body has a
    non-empty ``## Size exception`` section.
    """
    if size <= 400:
        return ("ok", f"The diff has {size} changed lines.")
    if size <= 800:
        return ("warning", f"The diff has {size} changed lines.")
    if _has_size_exception(pr_body):
        return (
            "warning",
            f"The diff has {size} changed lines; a size exception is set.",
        )
    return ("error", f"The diff has {size} changed lines; add a size exception.")


def _is_stray(name: str) -> bool:
    """Return whether the new file ``name`` looks stray."""
    base = name.rsplit("/", 1)[-1]
    if any(fnmatch.fnmatch(base, pattern) for pattern in _STRAY_PATTERNS):
        return True
    if base.endswith(".ipynb") and not name.startswith("docs/"):
        return True
    return "/" not in name and name not in _ROOT_ALLOWED


def stray_files(new: set[str]) -> list[str]:
    """Return the new files that look stray."""
    return sorted(name for name in new if _is_stray(name))


def escapes(diff: str) -> list[tuple[str, int, str]]:
    """Return the added lines that need a suppression comment."""
    _, added = _parse_diff(diff)
    found: list[tuple[str, int, str]] = []
    for path, line, text in added:
        for marker in _SUPPRESSIONS:
            if marker in text:
                found.append((path, line, marker))
                break
    return found


def _ruff_findings(subcommand: list[str], files: list[str]) -> list[dict]:
    """Run ruff with ``subcommand`` on ``files`` and return its findings.

    Ruff prints a JSON list of findings. Exit code 1 with an empty list is
    still an error, since it means ruff failed without naming anything.
    """
    name = " ".join(subcommand)
    proc = subprocess.run(
        ["ruff", *subcommand, "--force-exclude", "--output-format=json", "--", *files],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode not in (0, 1):
        raise RuntimeError(
            f"ruff {name} failed with exit code {proc.returncode}: "
            f"{proc.stderr.strip()}"
        )
    try:
        findings = json.loads(proc.stdout) if proc.stdout.strip() else []
    except json.JSONDecodeError as exc:
        raise RuntimeError(f"ruff {name} output is not JSON: {exc}") from None
    if not isinstance(findings, list) or not all(
        isinstance(item, dict) for item in findings
    ):
        raise RuntimeError(f"ruff {name} output is not a list of objects")
    if proc.returncode == 1 and not findings:
        raise RuntimeError(
            f"ruff {name} failed with exit code 1: "
            f"{proc.stdout.strip() or proc.stderr.strip()}"
        )
    return findings


def _annotate(level: str, message: str, path: str = "", line: int = 0) -> None:
    """Print a GitHub annotation with its required escapes."""
    message = message.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    if not path:
        print(f"::{level}::{message}")
        return
    path = (
        path.replace("%", "%25")
        .replace("\r", "%0D")
        .replace("\n", "%0A")
        .replace(":", "%3A")
        .replace(",", "%2C")
    )
    location = f"file={path},line={line}" if line else f"file={path}"
    print(f"::{level} {location}::{message}")


def _print_finding(finding: dict) -> None:
    """Print one ruff finding as a GitHub error annotation."""
    message = f"{finding['code']} {finding['message']}"
    _annotate("error", message, finding["filename"], finding["location"]["row"])


def _check_python_files(changed: dict[str, set[int]], new: set[str], root: str) -> bool:
    """Run ruff on the changed and new Python files.

    Return whether a check failed.
    """
    failed = False
    # an empty new file has no hunk, so it is in new but not in changed
    py_files = sorted(path for path in changed.keys() | new if path.endswith(".py"))
    if py_files:
        findings = _ruff_findings(["check"], py_files)
        for finding in filter_findings(findings, changed, new, root):
            _print_finding(finding)
            failed = True
    new_py = sorted(path for path in new if path.endswith(".py"))
    if new_py:
        findings = _ruff_findings(["format", "--check"], new_py)
        for finding in filter_findings(findings, changed, new, root):
            _print_finding(finding)
            failed = True
    return failed


def main(argv: list[str]) -> int:
    """Run the quality gate for the command line in ``argv``."""
    if len(argv) != 2:
        print("usage: quality_gate.py BASE HEAD", file=sys.stderr)
        return 2
    base, head = argv
    try:
        root = _repo_root()
        diff = _git("diff", "-U0", "--no-renames", f"{base}...{head}")
        name_status = _git("diff", "--name-status", "--no-renames", f"{base}...{head}")
        numstat = _git("diff", "--numstat", "--no-renames", f"{base}...{head}")
    except (OSError, RuntimeError) as exc:
        _annotate("error", str(exc))
        return 1
    changed = changed_lines(diff)
    new = new_files(name_status)
    failed = False
    for stray in stray_files(new):
        _annotate("error", f"stray file: {stray}", stray)
        failed = True
    size = diff_size(numstat)
    verdict, message = size_verdict(size, os.environ.get("PR_BODY", ""))
    if verdict == "ok":
        _annotate("notice", message)
    elif verdict == "warning":
        _annotate("warning", message)
    else:
        _annotate("error", message)
        failed = True
    for path, line, marker in escapes(diff):
        _annotate("notice", f"suppression comment: {marker}", path, line)
    try:
        if _check_python_files(changed, new, root):
            failed = True
    except (OSError, RuntimeError) as exc:
        _annotate("error", str(exc))
        return 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
