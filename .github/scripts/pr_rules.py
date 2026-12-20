"""Check a pull request against the PR rule in GOVERNANCE.md.

A pull request fails when:

- its description does not close exactly one issue ("Closes #N");
- a template section (Changed, Interface changes, Review focus) is
  missing or empty;
- it targets ``master`` from anything other than a ``release/*`` branch
  of this repository.

Release pull requests (``release/*`` into ``master``) bundle many issues,
so they are exempt from the "Closes #N" rule only.

Usage in GitHub Actions: ``python .github/scripts/pr_rules.py``. The
script reads the pull_request event from ``$GITHUB_EVENT_PATH``, prints
one ``::error::`` annotation per broken rule and exits 1 if any rule is
broken. It uses the standard library only.
"""

from __future__ import annotations

import json
import os
import re
import sys

SECTIONS = ("Changed", "Interface changes", "Review focus")

_COMMENT = re.compile(r"<!--.*?-->", re.DOTALL)
# Fenced code blocks are replaced by a placeholder, so that "## Changed" or a
# "# comment" inside them is not read as a heading but still counts as content.
_FENCE = re.compile(r"^ {0,3}(```|~~~).*?^ {0,3}\1[^\n]*$", re.DOTALL | re.MULTILINE)
# GitHub's closing keywords, followed by a same-repository issue number.
_CLOSING = re.compile(
    r"\b(?:close[sd]?|fix(?:e[sd])?|resolve[sd]?)\s*:?\s+#(\d+)\b",
    re.IGNORECASE,
)
_HEADING = re.compile(r"^ {0,3}(#{1,6})[ \t]+(.+?)[ \t]*#*[ \t]*$", re.MULTILINE)
TEMPLATE_HINT = "See .github/pull_request_template.md for the expected layout."


def strip_comments(body: str) -> str:
    """Return ``body`` without HTML comments (the template's hints)."""
    return _COMMENT.sub("", body.replace("\r\n", "\n"))


def closed_issues(body: str) -> set[int]:
    """Return the issue numbers that ``body`` closes with a GitHub keyword."""
    return {int(number) for number in _CLOSING.findall(strip_comments(body))}


def section_text(body: str, title: str) -> str | None:
    """Return the text under the heading ``title``, or ``None`` if absent.

    The section ends at the next heading of the same or a higher level.
    Matching is case-insensitive. HTML comments are removed first, and
    headings inside fenced code blocks are ignored.
    """
    body = _FENCE.sub("(code block)", strip_comments(body))
    headings = list(_HEADING.finditer(body))
    for index, match in enumerate(headings):
        if match.group(2).strip().lower() != title.lower():
            continue
        level = len(match.group(1))
        end = len(body)
        for following in headings[index + 1:]:
            if len(following.group(1)) <= level:
                end = following.start()
                break
        return body[match.end():end].strip()
    return None


def is_release_pr(base: str, head: str, same_repo: bool) -> bool:
    """Return True for a release branch of this repository into master."""
    return base == "master" and same_repo and head.startswith("release/")


def check(body: str, base: str, head: str, same_repo: bool) -> list[str]:
    """Return one message per broken rule; an empty list means the PR passes."""
    errors = []
    release = is_release_pr(base, head, same_repo)

    if base == "master" and not release:
        errors.append(
            "Only release/* branches of this repository may target master; "
            "retarget this pull request to the open release branch."
        )

    if not release:
        issues = closed_issues(body)
        if len(issues) != 1:
            found = ", ".join(f"#{n}" for n in sorted(issues)) or "none"
            errors.append(
                "The description must close exactly one issue with a line in "
                f'the form "Closes #N" (found: {found}). {TEMPLATE_HINT}'
            )

    for title in SECTIONS:
        text = section_text(body, title)
        if text is None:
            errors.append(f'The "## {title}" section is missing. {TEMPLATE_HINT}')
        elif not text:
            errors.append(f'The "## {title}" section is empty. {TEMPLATE_HINT}')

    return errors


def check_event(event: dict) -> list[str]:
    """Apply :func:`check` to a GitHub ``pull_request`` event payload."""
    pr = event["pull_request"]
    same_repo = pr["head"]["repo"] is not None and (
        pr["head"]["repo"]["full_name"] == pr["base"]["repo"]["full_name"]
    )
    return check(
        body=pr.get("body") or "",
        base=pr["base"]["ref"],
        head=pr["head"]["ref"],
        same_repo=same_repo,
    )


def main() -> int:
    """Check the event in ``$GITHUB_EVENT_PATH``; return the exit status."""
    with open(os.environ["GITHUB_EVENT_PATH"], encoding="utf-8") as handle:
        errors = check_event(json.load(handle))
    for message in errors:
        print(f"::error title=PR rules::{message}")
    if not errors:
        print("The pull request follows the PR rules.")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
