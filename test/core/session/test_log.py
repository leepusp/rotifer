#!/usr/bin/env python3
"""Tests for the session command and error logs (log.N.py, log.N.err)."""

import sys

import pytest

from rotifer.core.session import _log
from rotifer.core.session._log import CommandLog


@pytest.fixture
def plain(monkeypatch):
    """Pretend no IPython shell is running."""
    monkeypatch.setattr(_log, "_ipython", lambda: None)


@pytest.fixture
def shell(monkeypatch):
    """A real IPython shell, removed after the test."""
    InteractiveShell = pytest.importorskip("IPython.core.interactiveshell").InteractiveShell
    sh = InteractiveShell.instance()
    monkeypatch.setattr(_log, "_ipython", lambda: sh)
    yield sh
    if sh.logger.logfile is not None:
        sh.logger.logstop()
    InteractiveShell.clear_instance()


def test_numbers_increase_and_skip_existing_files(plain, tmp_path):
    (tmp_path / "log.4.err").write_text("")
    first, second = CommandLog(tmp_path), CommandLog(tmp_path)
    first.start()
    second.start()
    assert (first.number, second.number) == (5, 6)
    second.stop()
    first.stop()


def test_plain_python_hook_records_and_is_removed(plain, tmp_path, monkeypatch):
    calls = []
    previous = lambda *args: calls.append(args)
    monkeypatch.setattr(sys, "excepthook", previous)
    log = CommandLog(tmp_path)
    log.start()
    assert log.path.read_text().startswith("# rotifer session log 1")
    try:
        raise KeyError("boom")
    except KeyError as exc:
        error = exc
    sys.excepthook(type(error), error, error.__traceback__)
    assert "KeyError: 'boom'" in log.err_path.read_text()
    assert len(calls) == 1
    log.stop()
    assert sys.excepthook is previous


def test_start_never_raises(plain, tmp_path):
    log = CommandLog(tmp_path / "missing")
    log.start()
    assert log.number is None
    log.stop()


def test_ipython_records_commands_and_errors(shell, tmp_path):
    log = CommandLog(tmp_path)
    log.start()
    shell.run_cell("value = 21 * 2")
    shell.run_cell("1 / 0")
    log.stop()
    shell.run_cell("after_stop = 1")
    shell.run_cell("undefined_name")
    commands = log.path.read_text()
    assert "value = 21 * 2" in commands
    assert "after_stop" not in commands
    errors = log.err_path.read_text()
    assert "ZeroDivisionError" in errors and "# >>> 1 / 0" in errors
    assert "NameError" not in errors
    assert shell.logger.logfile is None


def test_ipython_leaves_a_users_own_log_alone(shell, tmp_path):
    own = tmp_path / "mine.py"
    shell.logger.logstart(str(own), logmode="over")
    log = CommandLog(tmp_path)
    log.start()
    shell.run_cell("x = 1")
    log.stop()
    assert shell.logger.logfile is not None
    assert "x = 1" in own.read_text()
    assert "x = 1" not in log.path.read_text()


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
