"""Claude Code Stop hook: run the pre-commit checks on the files changed.

The agent cannot end its turn while a check fails: the hook prints the
failures and exits 2, which sends them back to the agent. It checks the
files changed since the branch left the newest release branch, committed or
not. It does nothing when pre-commit is not installed, when nothing changed,
or when the agent is already continuing because of this hook.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


def git(root: Path, *args: str) -> str:
    """Run git in ``root``; return its output, or "" if it fails."""
    result = subprocess.run(["git", *args], cwd=root, capture_output=True, text=True)
    return result.stdout if result.returncode == 0 else ""


def release_base(root: Path) -> str:
    """Return the merge base with the newest remote release branch, or HEAD."""
    refs = git(root, "for-each-ref", "--sort=-v:refname", "--count=1",
               "--format=%(refname)", "refs/remotes/origin/release/").split()
    base = git(root, "merge-base", "HEAD", refs[0]).strip() if refs else ""
    return base or "HEAD"


def changed_files(root: Path) -> list[str]:
    """Return the existing files changed since the release base, from ``root``."""
    names = git(root, "diff", "--name-only", "-z", release_base(root)).split("\0")
    names += git(root, "ls-files", "--others", "--exclude-standard", "-z").split("\0")
    return sorted({name for name in names if name and (root / name).is_file()})


def main() -> int:
    """Run the checks; return 2 to keep the agent working when one fails."""
    event = json.load(sys.stdin)
    if event.get("stop_hook_active") or shutil.which("pre-commit") is None:
        return 0
    root = Path(os.environ.get("CLAUDE_PROJECT_DIR") or event.get("cwd") or ".")
    files = changed_files(root)
    if not files:
        return 0
    result = subprocess.run(["pre-commit", "run", "--files", *files],
                            cwd=root, capture_output=True, text=True)
    if result.returncode == 0:
        return 0
    print("pre-commit checks fail on the changed files; fix them before "
          "finishing:\n" + result.stdout + result.stderr, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
