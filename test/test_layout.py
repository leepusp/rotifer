"""
The test tree holds tests, their helpers and their data, and nothing else.

These checks enforce the layout rules in docs/contributing/testing.md, so
scratch files (one-off scripts, notebooks, dumps, logs) fail the suite
instead of piling up in test/. They look at the files git tracks plus
new files git does not ignore, and skip when test/ is not a git checkout.
"""

import os
import pathlib
import re
import shutil
import subprocess

import pytest

import conftest

TEST = pathlib.Path(__file__).resolve().parent
MAX_DATA_BYTES = 1024 * 1024
TEXT_FILES = {"README.md"}


def tracked_files():
    """Paths of the files in test/, relative to it, as git would commit them."""
    if shutil.which("git") is None:
        pytest.skip("needs git")
    # conftest.py points HOME elsewhere; git needs the real one for safe.directory
    env = {**os.environ, "HOME": conftest.REAL_HOME}
    result = subprocess.run(
        ["git", "ls-files", "--cached", "--others", "--exclude-standard", "-z", "."],
        cwd=TEST, capture_output=True, text=True, env=env,
    )
    if result.returncode != 0:
        if "not a git repository" in result.stderr and not os.environ.get("CI"):
            pytest.skip("test/ is not in a git checkout")
        pytest.fail(f"git ls-files failed: {result.stderr}")
    return [pathlib.PurePosixPath(p) for p in result.stdout.split("\0") if p and (TEST / p).exists()]


@pytest.fixture(scope="module")
def files():
    return tracked_files()


def in_data(path):
    return "data" in path.parts[:-1]


def test_python_files_are_tests_conftests_or_helpers(files):
    wrong = [
        str(p) for p in files
        if p.suffix == ".py" and not in_data(p)
        and not (p.name.startswith(("test_", "_")) or p.name == "conftest.py")
    ]
    assert not wrong, (
        "test/ only holds test_*.py modules, conftest.py and _helper.py modules; "
        f"move or delete: {wrong}"
    )


def test_other_files_live_in_data_directories(files):
    wrong = [
        str(p) for p in files
        if p.suffix != ".py" and not in_data(p) and p.name not in TEXT_FILES
    ]
    assert not wrong, f"data files go in a data/ directory; move or delete: {wrong}"


def test_helpers_are_imported(files):
    python = [p for p in files if p.suffix == ".py"]
    unused = [
        str(helper) for helper in python
        if helper.name.startswith("_") and not in_data(helper)
        and not any(
            re.search(rf"\b{re.escape(helper.stem)}\b", (TEST / p).read_text())
            for p in python if p != helper
        )
    ]
    assert not unused, f"helper modules that no test uses; delete them: {unused}"


def test_no_notebooks(files):
    notebooks = [str(p) for p in files if p.suffix == ".ipynb"]
    assert not notebooks, f"notebooks are scratch, not tests; delete them: {notebooks}"


def test_data_files_are_small(files):
    big = [str(p) for p in files if (TEST / p).stat().st_size > MAX_DATA_BYTES]
    assert not big, (
        f"test files are at most {MAX_DATA_BYTES // 1024} KiB; "
        f"cut the sample down or generate it in a fixture: {big}"
    )
