---
description: Check the definition of done before opening a pull request
---

Check each item and show the evidence (command and output, or file):

1. `python -m pytest` passes.
2. The docs build passes:
   `sphinx-build -b html docs docs/_build/html`.
3. New and changed behavior is covered by tests.
4. Public API has type hints and docstrings.
5. No debug prints, commented-out code, TODOs without an issue, or scratch
   files in the diff (`git diff --stat` and a read of the diff).
6. The diff stays inside the issue's scope and one module or area.
7. Mechanical changes are in their own commits (`git log --oneline`).
8. A changelog fragment exists, or the PR will say "No changelog: <reason>".
9. The independent review (`/review`) is clean.
10. The PR description closes exactly one issue and fills Changed,
    Interface changes and Review focus, and ends with
    `Assisted by <agent names>`.

Report anything that is not done. Do not open the pull request until every
item is done.
