"""Check the commits of a pull request against the agent guardrails (#190).

A pull request fails when:

- a commit message has a ``Co-Authored-By:`` trailer that names an AI
  assistant (GOVERNANCE.md: AI help is declared with an "Assisted by" line
  in the pull request, not in commits);
- the pull request comes from the agent identity (repository variable
  ``AGENT_LOGIN``) and a commit is not authored by the maintainer address
  (repository variable ``AGENT_COMMIT_EMAIL``);
- it changes a maintainer-only path (repository secret
  ``PROTECTED_PATHS``, one path prefix per line; a secret, so that the
  list is masked in the public logs).

The variables live in the repository settings, not in this file. A check
whose setting is unset is skipped with a notice.

Usage:

- in GitHub Actions: ``python .github/scripts/commit_rules.py BASE HEAD``,
  with ``PR_AUTHOR``, ``AGENT_LOGIN``, ``AGENT_COMMIT_EMAIL`` and
  ``PROTECTED_PATHS`` in the environment. Prints one ``::error::``
  annotation per broken rule and exits 1 if any rule is broken.
- as a commit-msg hook: ``python .github/scripts/commit_rules.py
  --message-file FILE`` checks one commit message.

It uses the standard library only.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys

# A co-author trailer whose name or address points to an AI assistant: a
# vendor, a product name or a bot account. A human co-author named Claude
# is rejected too; that rare case can be reworded.
_AI_COAUTHOR = re.compile(
    r"^[ \t]*co-authored-by:.*(?:\b(?:claude|anthropic|openai|chatgpt|copilot|"
    r"gemini|codex|kiro|jules|aider|cursoragent|devin-ai)\b|\[bot\]).*$",
    re.IGNORECASE | re.MULTILINE,
)


def ai_coauthors(message: str) -> list[str]:
    """Return the co-author trailer lines of ``message`` that name an AI."""
    return [match.group(0).strip() for match in _AI_COAUTHOR.finditer(message)]


def protected_changes(paths: list[str], prefixes: list[str]) -> list[str]:
    """Return the ``paths`` that fall under one of the ``prefixes``."""
    roots = [p.strip().strip("/") for p in prefixes if p.strip()]
    return [
        path for path in paths
        if any(path == root or path.startswith(root + "/") for root in roots)
    ]


def check(
    commits: list[tuple[str, str, str]],
    paths: list[str],
    pr_author: str = "",
    agent_login: str = "",
    agent_email: str = "",
    protected: list[str] | None = None,
) -> list[str]:
    """Return one message per broken rule; an empty list means the PR passes.

    ``commits`` holds ``(sha, author email, message)`` for each commit of
    the pull request, and ``paths`` the files it changes.
    """
    errors = []
    for sha, email, message in commits:
        for line in ai_coauthors(message):
            errors.append(
                f"Commit {sha[:12]} has an AI co-author trailer ({line}). "
                'Remove it and declare AI help with an "Assisted by" line '
                "in the pull request description."
            )
        if agent_login and agent_email and pr_author == agent_login:
            if email.lower() != agent_email.lower():
                errors.append(
                    f"Commit {sha[:12]} is authored by {email}; commits in "
                    "pull requests from the agent identity must be authored "
                    "by the maintainer."
                )
    for path in protected_changes(paths, protected or []):
        errors.append(
            f"{path} is a maintainer-only path. Ask the maintainer before "
            "changing it."
        )
    return errors


def _git(*args: str) -> str:
    return subprocess.run(
        ["git", *args], capture_output=True, text=True, check=True
    ).stdout


def read_commits(base: str, head: str) -> list[tuple[str, str, str]]:
    """Return ``(sha, author email, message)`` for each commit in base..head."""
    log = _git("log", "--format=%H%x1f%ae%x1f%B%x1e", f"{base}..{head}")
    commits = []
    for record in log.split("\x1e"):
        if record.strip():
            sha, email, message = record.strip("\n").split("\x1f", 2)
            commits.append((sha, email, message))
    return commits


def changed_paths(base: str, head: str) -> list[str]:
    """Return the paths changed since the merge base of base and head.

    Renames count as a deletion plus an addition, so moving a file out of a
    path also counts as changing that path, and names are read unquoted.
    """
    out = _git("diff", "--name-only", "--no-renames", "-z", f"{base}...{head}")
    return [path for path in out.split("\0") if path]


def main(argv: list[str]) -> int:
    """Run the checks for the command line in ``argv``; return the exit code."""
    if len(argv) == 2 and argv[0] == "--message-file":
        with open(argv[1], encoding="utf-8") as handle:
            errors = check([("message", "", handle.read())], [])
    elif len(argv) == 2:
        base, head = argv
        env = os.environ
        for name in ("AGENT_LOGIN", "AGENT_COMMIT_EMAIL", "PROTECTED_PATHS"):
            if not env.get(name):
                print(f"::notice::{name} is not set; its check is skipped.")
        errors = check(
            read_commits(base, head),
            changed_paths(base, head),
            pr_author=env.get("PR_AUTHOR", ""),
            agent_login=env.get("AGENT_LOGIN", ""),
            agent_email=env.get("AGENT_COMMIT_EMAIL", ""),
            protected=env.get("PROTECTED_PATHS", "").splitlines(),
        )
    else:
        print(__doc__, file=sys.stderr)
        return 2
    for error in errors:
        print(f"::error::{error}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
