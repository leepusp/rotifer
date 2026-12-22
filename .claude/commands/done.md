---
description: Check the definition of done before opening a pull request
---

Check each item and show the evidence (command and output, or file):

1. `python -m pytest` passes.
2. The package builds: `python -m build` (then `twine check --strict dist/*`).
3. The docs and their examples build:
   `sphinx-build -b html docs docs/_build/html` and
   `sphinx-build -b doctest docs docs/_build/doctest`.
4. New and changed behavior is covered by tests.
5. Public API has type hints and docstrings.
6. No debug prints, commented-out code, TODOs without an issue, or scratch
   files in the diff (`git diff --stat` and a read of the diff).
7. The diff stays inside the issue's scope and one module or area.
8. Mechanical changes are in their own commits (`git log --oneline`).
9. The PR will carry a changelog fragment (added right after it is opened,
   named by its number) or say "No changelog: <reason>".
10. The independent review (`/review`) is clean.
11. The PR description closes exactly one issue and fills Changed,
    Interface changes and Review focus, and ends with
    `Assisted by <agent names>`.

Report anything that is not done. Do not open the pull request until every
item except the changelog fragment is done.
