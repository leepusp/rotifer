# AGENTS.md

Instructions for AI coding agents working on ROTIFER. Humans should read
[CONTRIBUTING.md](CONTRIBUTING.md) and [GOVERNANCE.md](GOVERNANCE.md); this
file says the same things in the form an agent needs. Where they disagree,
GOVERNANCE.md wins.

## What ROTIFER is

A Python library and command line tools for comparative genomics and the
analysis of biological sequences (LEEP, University of São Paulo). Python is
the user language; performance-critical code moves to Rust (PyO3 + maturin)
as the roadmap's Rust core lands.

## Repository map

| Path | What it holds |
| --- | --- |
| `lib/rotifer/` | The library. Each subpackage is one module (`core`, `db`, `genome`, `interval`, `io`, `pandas`, `seq`, `taxonomy`, `cluster`, `view`, `tools`, `cli`, `pipeline`, `rrsw`). |
| `lib/rotifer/cli/` | Command line tools declared under `[project.scripts]` in `pyproject.toml`. |
| `lib/rotifer/devel/` | Experimental code. Not part of the public API and not covered by these rules' guarantees. |
| `bin/`, `sbin/`, `etc/`, `share/` | Legacy scripts, configuration and data files. |
| `test/` | The test suite. Layout and rules: [docs/contributing/testing.md](docs/contributing/testing.md). |
| `docs/` | The Sphinx site (`leepusp.github.io/rotifer`). ADRs are in `docs/adr/`. |
| `changelog.d/` | Changelog fragments (towncrier). |
| `.github/` | CI workflows, PR template, PR rules check, review checklist. |

## Commands

```bash
pip install -e '.[all,test]'          # editable install with every extra
python -m pytest                      # the test suite, from the repository root
python -m pytest test/path/test_x.py  # one file while you iterate
pip install -r docs/requirements.txt
sphinx-build -b html docs docs/_build/html      # docs
sphinx-build -b doctest docs docs/_build/doctest
python -m build && twine check --strict dist/*   # package (pip install build twine)
```

Run what you changed while you work, and the full suite before you hand over.
Never claim a check passed without having run it; paste the result.

## Rules you must not break

1. **Ask before anything permanent or outward-facing**: publishing (PyPI,
   Zenodo), deleting branches, changing rulesets, CI policy or repository
   settings, adding a dependency, and messages to people.
2. **Never merge** into `master` or `release/*`, never force-push, never
   push to a branch you did not create. Merges are the maintainer's.
3. **Interface changes need an approved ADR** first: public functions,
   classes, CLI options, file formats or results users depend on. Do not
   build on a pending ADR; do the work that does not depend on it.
4. **Never handle credentials or tokens.**
5. **No AI co-author trailers** (`Co-Authored-By:` naming an AI) in commits.
   An AI-assisted pull request ends its description with
   `Assisted by <agent names>`.
6. **English only** in code, docs, issues and pull requests.
7. **Stay in scope.** Touch only what the issue needs. Report anything else
   you find in the PR's Review focus instead of fixing it.
8. **No new dependencies** without approval, and **isolate every external
   tool or library** behind ROTIFER's own interface (one module that the
   rest of the code calls), so it can be replaced in one place. Pin young
   dependencies. The exception is pandas and numpy, whose tables and arrays
   are ROTIFER's user-facing types. No Snakemake, no Bioconda.

Some paths are maintainer-only. CI fails if a pull request touches one; if
that happens, stop and ask.

## Workflow

1. **Explore.** Read the issue, the code it touches, its tests and any ADR.
   Write no code yet.
2. **Plan.** Post a short plan on the issue: scope, files touched, interface
   impact, test strategy. If it touches rule 1 or 3, stop and ask.
3. **Test first.** Pin current behavior with tests before a refactor; write
   failing tests for new behavior.
4. **Implement** in small commits. Mechanical changes (renames, moves,
   formatting) go in their own commits.
5. **Verify** with the full suite and the docs build.
6. **Independent review.** A separate agent with no shared context reviews
   the diff against [.github/review-checklist.md](.github/review-checklist.md).
   Fix every finding before handing over.
7. **Open the PR** following the rules below.

## Branches and pull requests

- Branch from the open release branch (now `release/0.2.0`), named
  `feature/<issue>-short-title`, `fix/<issue>-…`, `docs/<issue>-…` or
  `chore/<issue>-…`.
- The PR targets the open release branch, never `master`.
- One PR, one purpose: it closes exactly one issue (`Closes #N`), stays in one
  module or area, and fills the template's sections: **Changed**,
  **Interface changes**, **Review focus**. The PR rules check enforces this.
- An ADR pull request is reviewed like any other, in a fixed order:
  @EdwardNSeven reviews first. Once his comments are handled, set the
  ADR's status line to `Accepted` as the last change; the maintainer then
  requests @leepbioinfo (the advisor), and it merges only with the
  advisor's approval. Do not request the advisor yourself
  ([ADR guide](docs/contributing/adr.md)).
- Open the PR first, then add a changelog fragment
  `changelog.d/<PR>.<type>.md` for any change a user can observe, or write
  "No changelog: <reason>" in the description
  ([rules](docs/contributing/changelog.md)).

## Definition of done

- Tests pass on Python 3.11 to 3.13 and cover the new or changed behavior.
- The package build and the docs build pass.
- Public functions and classes have type hints and docstrings.
- No new warnings, no dead code, no debug prints, no commented-out code, no
  TODO without an issue number, no scratch files.
- The scope matches the issue, and the independent review is clean.

## Engineering standard

- The simplest design that fully solves the problem wins. No speculative
  abstraction, no code "for later".
- Clear module boundaries, pure functions where possible, explicit errors,
  no hidden side effects. Importing `rotifer` must not touch the filesystem.
- Each operation is defined once and exposed as a CLI command, app action,
  pipeline step and AI tool from that one definition.
- Interop with major tools and formats is built in, not bolted on.
- Servers are cloud machines: never assume a shared filesystem.
- Compatibility: refactor incrementally, with a deprecation period before
  anything public is removed. A deprecation shim names its removal issue.
