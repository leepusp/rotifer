"""Test that importing rotifer creates no files (#150)."""

import os
import subprocess
import sys

import pytest


@pytest.mark.xfail(
    raises=AssertionError, strict=True, reason="import creates files, #150"
)
def test_import_side_effects(tmp_path):
    """Importing rotifer must not create files."""
    home = tmp_path / "home"
    cwd = tmp_path / "cwd"
    home.mkdir()
    cwd.mkdir()
    env = os.environ.copy()
    env["HOME"] = str(home)
    env["XDG_CONFIG_HOME"] = str(tmp_path / "config")
    env["XDG_CACHE_HOME"] = str(tmp_path / "cache")
    env["XDG_DATA_HOME"] = str(tmp_path / "data")
    subprocess.run(
        [sys.executable, "-c", "import rotifer"],
        cwd=cwd,
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    directories = (
        home,
        cwd,
        tmp_path / "config",
        tmp_path / "cache",
        tmp_path / "data",
    )
    for directory in directories:
        assert list(directory.rglob("*")) == []
