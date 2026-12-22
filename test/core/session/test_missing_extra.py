#!/usr/bin/env python3
"""Sessions without the optional `session` extra (filelock and cloudpickle).

Importing rotifer.core.session must work without them. Using what needs a
missing package must raise an ImportError that names the extra, and must not
leave files behind.

Run under pytest: PYTHONPATH=lib pytest test/core/session/test_missing_extra.py
"""

import shelve
import subprocess
import sys

import pytest

from rotifer.core import session
from rotifer.core.functions import restore_session, save_session
from rotifer.core.session import codecs

EXTRA = r"pip install 'rotifer\[session\]'"


@pytest.fixture
def without(monkeypatch):
    """Return a function that makes a package impossible to import."""
    return lambda module: monkeypatch.setitem(sys.modules, module, None)


def test_import_needs_no_extra():
    code = ("import sys; sys.modules['filelock'] = sys.modules['cloudpickle'] = None; "
            "import rotifer.core.session, rotifer.core.functions")
    subprocess.run([sys.executable, "-c", code], check=True)


@pytest.mark.parametrize("module", ["filelock", "cloudpickle"])
def test_save_names_the_extra_and_writes_nothing(tmp_path, without, module):
    without(module)
    with pytest.raises(ImportError, match=EXTRA):
        save_session(tmp_path / "s", namespace={"a": 1})
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("module", ["filelock", "cloudpickle"])
def test_save_without_the_extra_keeps_the_saved_values(tmp_path, without, module):
    pytest.importorskip("filelock")
    pytest.importorskip("cloudpickle")
    save_session(tmp_path / "s", namespace={"a": 1, "f": 2})
    before = {p: p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()}
    without(module)
    with pytest.raises(ImportError, match=EXTRA):
        save_session(tmp_path / "s", namespace={"a": lambda: 1})
    assert {p: p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()} == before


def test_restore_of_an_old_session_names_the_extra(tmp_path, without):
    old = tmp_path / "old"
    with shelve.open(str(old)) as db:
        db["a"] = 1
    before = sorted(tmp_path.iterdir())
    without("filelock")
    with pytest.raises(ImportError, match=EXTRA):
        restore_session(old, namespace={})
    assert sorted(tmp_path.iterdir()) == before


@pytest.mark.parametrize("module", ["filelock", "cloudpickle"])
def test_convert_names_the_extra_and_writes_nothing(tmp_path, without, module):
    old = tmp_path / "old"
    with shelve.open(str(old)) as db:
        db["a"] = 1
    before = sorted(tmp_path.iterdir())
    without(module)
    with pytest.raises(ImportError, match=EXTRA):
        session.convert(old, path=tmp_path / "sessions")
    assert sorted(tmp_path.iterdir()) == before


def test_restore_of_a_new_session_needs_no_extra(tmp_path, monkeypatch):
    pytest.importorskip("filelock")
    pytest.importorskip("cloudpickle")
    save_session(tmp_path / "s", namespace={"a": 1})
    monkeypatch.setitem(sys.modules, "filelock", None)
    ns = {}
    restore_session(tmp_path / "s", namespace=ns)
    assert ns["a"] == 1


def test_cloudpickle_values_name_the_extra(tmp_path, without):
    without("cloudpickle")
    codec = codecs.get_codec("cloudpickle")
    with pytest.raises(ImportError, match=EXTRA):
        codec.write(lambda: 1, tmp_path / "f")
    with pytest.raises(ImportError, match=EXTRA):
        codec.read(tmp_path / "f", {"files": ["f.cloudpickle.pkl"]})
    assert list(tmp_path.iterdir()) == []
