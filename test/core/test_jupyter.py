"""Test the original ROTIFER Jupyter session control panel."""

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from rotifer import jupyter


def test_start_panel_outside_jupyter(monkeypatch):
    """Require an active notebook kernel."""
    pytest.importorskip("IPython")

    monkeypatch.setattr(
        "IPython.get_ipython",
        lambda: None,
    )

    with pytest.raises(
        RuntimeError,
        match="Jupyter kernel",
    ):
        jupyter.start_panel()


def test_original_panel_controls(monkeypatch, tmp_path):
    """Preserve the original Hackathon control layout."""
    pytest.importorskip("IPython")
    pytest.importorskip("ipywidgets")

    monkeypatch.chdir(tmp_path)

    shell = SimpleNamespace(
        kernel=object(),
        user_ns={},
    )

    displayed = []

    monkeypatch.setattr(
        "IPython.get_ipython",
        lambda: shell,
    )

    monkeypatch.setattr(
        "IPython.display.display",
        displayed.append,
    )

    jupyter.start_panel()

    try:
        assert len(displayed) == 3

        assert [
            widget.description
            for widget in displayed[0].children
        ] == [
            "Save",
            "Clear",
            "List",
            "Logstate",
            "Connection",
            "Reload",
        ]

        assert [
            widget.description
            for widget in displayed[1].children
        ] == [
            "Session ID:",
            "Saved sessions:",
            "New session",
        ]

        assert not Path(".rotifer").exists()

    finally:
        for widget in displayed:
            for child in getattr(widget, "children", ()):
                child.close()

            widget.close()


def test_session_save_and_reload(monkeypatch, tmp_path):
    """Use the notebook namespace for session operations."""
    pytest.importorskip("IPython")
    pytest.importorskip("ipywidgets")

    from rotifer.core import functions as rcf

    monkeypatch.chdir(tmp_path)

    namespace = {"example_value": 123}

    shell = SimpleNamespace(
        kernel=object(),
        user_ns=namespace,
        logger=SimpleNamespace(logfile="test.log"),
        run_line_magic=Mock(),
    )

    displayed = []
    saved = {}

    def save_session(filename, namespace=None):
        saved[filename] = dict(namespace)

        Path(filename + ".dat").touch()

    def restore_session(filename, namespace=None):
        namespace.update(saved[filename])

    monkeypatch.setattr(
        "IPython.get_ipython",
        lambda: shell,
    )

    monkeypatch.setattr(
        "IPython.display.display",
        displayed.append,
    )

    monkeypatch.setattr(
        rcf,
        "save_session",
        save_session,
    )

    monkeypatch.setattr(
        rcf,
        "restore_session",
        restore_session,
    )

    jupyter.start_panel()

    try:
        controls = {
            button.description: button
            for button in displayed[0].children
        }

        session_id, sessions, new_session = (
            displayed[1].children
        )

        session_id.value = "test-session"

        controls["Save"].click()

        assert "test-session" in sessions.options

        assert Path(
            ".rotifer/test-session/session.dat"
        ).exists()

        assert len(saved) == 1

        snapshot = next(iter(saved.values()))

        assert snapshot["example_value"] == 123

        del namespace["example_value"]

        controls["Reload"].click()

        assert namespace["example_value"] == 123

        controls["List"].click()

        shell.run_line_magic.assert_called_with(
            "who", ""
        )

        controls["Logstate"].click()

        shell.run_line_magic.assert_called_with(
            "logstate", ""
        )

        controls["Clear"].click()

        new_session.click()

        assert session_id.value != "test-session"

    finally:
        for widget in displayed:
            for child in getattr(widget, "children", ()):
                child.close()

            widget.close()
