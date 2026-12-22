# Testing

For anyone who writes code or tests for ROTIFER, people and AI agents alike. MUST, SHOULD and MAY are used as defined in [RFC 2119](https://www.rfc-editor.org/rfc/rfc2119).

The test suite is the contract that lets several people and agents change the library at the same time. It only works if it stays fast, deterministic and clean, so these rules are enforced by the suite itself and by CI.

## Running the tests

```console
pip install -e '.[all,test]'
python -m pytest                    # the whole suite, about one minute
python -m pytest test/io            # one area
python -m pytest -m 'not slow'      # skip the tests that take more than 5 seconds
python -m pytest --run-network      # also run the tests that reach other hosts
```

Run pytest from the repository root. The configuration is in the `[tool.pytest.ini_options]` table of {ghsrc}`pyproject.toml`, and the shared fixtures and hooks are in {ghsrc}`test/conftest.py`.

Tests run against the installed package, not against `lib/` on `sys.path`. The editable install above makes them see your changes.

## What CI checks

The {ghsrc}`.github/workflows/ci.yml` workflow runs on every pull request into, and push to, `master` and `release/*`:

| Job | What it does |
| --- | --- |
| Tests | `python -m pytest` on Python 3.11, 3.12 and 3.13, with every extra installed. |
| Package build | Builds the sdist and the wheel and checks them with `twine check`. |
| Clean install | Installs the wheel with every extra into a fresh environment on each Python, then runs `test/test_imports.py` against it. Catches files missing from the package and dependencies missing from `pyproject.toml`. |
| Docs build | Builds the HTML site and runs the doctest examples. |
| CI passed | Succeeds only when every job above succeeded. This is the one check the rulesets require. |

A pull request MUST NOT be merged while any of these is red.

## Where tests go

```text
test/
├── conftest.py          shared fixtures and hooks
├── _golden.py           helpers shared by several areas start with _
├── test_imports.py      checks about the whole package
├── test_layout.py
├── io/
│   ├── test_blast.py    tests for lib/rotifer/io/blast.py
│   └── data/            data used only by test/io
└── data/
    └── golden/          data shared by several areas
```

- A test for `lib/rotifer/<path>/<module>.py` MUST go in `test/<path>/test_<module>.py`. Tests for code in `rotifer.devel` go in `test/devel/`.
- Test modules MUST be named `test_*.py`. Helper modules MUST start with an underscore (`_golden.py`, `_compact_reference.py`) and MUST be imported by at least one test. Fixtures shared by several modules go in a `conftest.py`.
- Every file that is not Python MUST be in a `data/` directory, either next to the tests that use it (`test/io/data/`) or under `test/data/<area>/` when several areas share it. `README.md` files are allowed anywhere.
- A file in `test/` MUST NOT be larger than 1 MiB. Cut the sample down, compress it, or generate it in a fixture.
- `test/` MUST NOT hold scratch files: one-off scripts, notebooks (anywhere, `data/` included), exploratory outputs, logs, dumps. Scratch work goes in a temporary directory outside the repository, or in an ignored path.

{ghsrc}`test/test_layout.py` checks the files git would commit (new files included, ignored ones not) and fails the suite when:

- a Python file outside `data/` is not `test_*.py`, `conftest.py` or `_*.py`;
- an underscore helper is not imported by any other file in `test/`;
- a file that is not Python is outside a `data/` directory (except `README.md`);
- there is a notebook anywhere in `test/`;
- a file is larger than 1 MiB.

Placing a test in the directory that mirrors its module is checked in review.

## Writing a test

- Name a test after the behaviour it pins: `test_start_is_1_based`, not `test_fix_142` or `test_1`.
- A test MUST be deterministic: fixed inputs, fixed random seeds, no dependence on the time of day or the order tests run in.
- A test MUST write only to pytest's `tmp_path` (or `tmp_path_factory`) and MUST NOT change files in the repository.
- A test MUST NOT depend on the developer's machine. During a run, `HOME` points to a throw-away directory and the `ROTIFER_BASE`, `ROTIFER_DATA`, `ROTIFER_USER`, `ROTIFER_CACHE`, `XDG_CACHE_HOME` and `XDG_CONFIG_HOME` variables are cleared. A test that needs one of them sets it with `monkeypatch.setenv`.
- New behaviour MUST come with a test that fails without the change. A refactor MUST be preceded by tests that pin the current behaviour.
- A test SHOULD check one behaviour and run in well under a second. Use `pytest.mark.parametrize` for many cases of the same behaviour.
- When a rewrite must keep the old results, freeze a copy of the old code in an underscore helper such as `_compact_reference.py` or `_legacy_utils.py` and compare both on the same inputs. Its header MUST say when it can be deleted.

## Markers

Markers are declared in `pyproject.toml`. An undeclared marker is an error.

`slow`
: The test takes more than 5 seconds. CI runs it; developers can skip it with `-m 'not slow'`.

`network`
: The test reaches another host (NCBI, UniProt, any web API). It is skipped unless pytest runs with `--run-network`, so CI does not depend on outside services. Any other test that connects to a host other than this machine from the test process fails with `NetworkBlocked`. The guard does not cover subprocesses, DNS lookups or module- and session-scoped fixtures, so do not rely on it to find every network call. Prefer a recorded response in `data/` and a fake over a `network` test.

`requires_program("name", ...)`
: The test runs an external program, such as `famsa` or `hmmsearch`. It is skipped when the program is not on `PATH`.

A test that needs an optional Python package SHOULD use `pytest.importorskip`. A test that needs a running service (ClickHouse, a database) MUST skip itself when the service is not reachable on this machine.

## Data

- Data MUST be small and real when possible: a few records cut from a real file show the formats that matter.
- Every new data directory SHOULD have a `README.md` that says where the files came from and how to regenerate them, or include the script that made them (`make_fixtures.sh`).
- Expected outputs ("golden" files) MUST be regenerated only on purpose, never to make a failing test pass. The pull request MUST explain why the output changed, and a change of results needs a `results` changelog fragment ({doc}`changelog`).

## Known failures

- A test for a bug that is not fixed yet MAY be marked `pytest.mark.xfail(reason="... (#N)")` with the issue number. `xfail` is strict, so the test fails as soon as it passes and the mark must be removed with the fix.
- A test MUST NOT be skipped, marked `xfail` or deleted to make a pull request green.
