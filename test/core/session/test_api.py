#!/usr/bin/env python3
"""Tests for the module functions of rotifer.core.session."""

import shelve
import sys

import pandas as pd
import pytest

pytest.importorskip("filelock")
pytest.importorskip("cloudpickle")

from rotifer.core import session as rcs
from rotifer.core.session import _api


@pytest.fixture
def ns(tmp_path, monkeypatch):
    """Run each test in tmp_path, with a plain dict as the user namespace."""
    namespace = {}
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(_api, "default_namespace", lambda: namespace)
    monkeypatch.setattr(_api, "_latest", None)
    yield namespace
    if _api._current is not None:
        rcs.close()


def test_open_save_close_load_round_trip(ns, tmp_path):
    ns.update(n=3, df=pd.DataFrame({"a": [1, 2]}))
    rcs.open("s")
    assert (tmp_path / ".rotifer" / "s" / "manifest.json").is_file()
    assert sorted(rcs.save().saved) == ["df", "n"]
    rcs.close()
    ns.clear()
    report = rcs.load("s")
    assert sorted(report.loaded) == ["df", "n"]
    assert ns["n"] == 3 and ns["df"].equals(pd.DataFrame({"a": [1, 2]}))
    assert rcs.current()["name"].tolist() == ["s"]


def test_save_mirrors_the_namespace(ns):
    ns.update(a=1, b=2)
    rcs.open("s")
    rcs.save()
    del ns["b"]
    assert rcs.save().removed == ["b"]
    assert rcs.ls()["name"].tolist() == ["a"]


def test_save_with_name_opens_that_session(ns, tmp_path):
    ns["x"] = 1
    rcs.open("first", path="sessions")
    rcs.save("second")
    assert rcs.current()["name"].tolist() == ["second"]
    assert (tmp_path / "sessions" / "second" / "manifest.json").is_file()
    assert rcs.ls("second", path="sessions")["name"].tolist() == ["x"]
    assert rcs.ls("first", path="sessions").empty


def test_load_without_name_reopens_the_latest(ns):
    ns["x"] = 1
    rcs.open("s")
    rcs.save()
    rcs.close()
    ns.clear()
    rcs.load()
    assert ns == {"x": 1}
    assert rcs.current()["name"].tolist() == ["s"]


def test_load_without_name_and_nothing_closed_raises(ns):
    with pytest.raises(RuntimeError, match="no session was closed"):
        rcs.load()


def test_load_missing_session_raises_and_creates_nothing(ns, tmp_path):
    with pytest.raises(FileNotFoundError):
        rcs.load("missing")
    assert not (tmp_path / ".rotifer" / "missing").exists()
    assert rcs.current().empty


def test_without_open_session(ns):
    with pytest.warns(UserWarning, match="no session is open"):
        rcs.close()
    with pytest.raises(RuntimeError, match="open"):
        rcs.save()
    for call in (rcs.ls, rcs.diff, lambda: rcs.get("x"), lambda: rcs.info("x"),
                 lambda: rcs.remove("x")):
        with pytest.raises(RuntimeError, match="open"):
            call()
    assert rcs.current().empty
    assert list(rcs.current().columns) == _api.COLUMNS


@pytest.mark.parametrize("name", ["", " ", "a/b", "..", ".hidden", "a\\b", "a\0b", 3])
def test_invalid_names_touch_nothing(ns, tmp_path, name):
    with pytest.raises(ValueError):
        rcs.open(name)
    assert not (tmp_path / ".rotifer").exists()


def test_failed_open_keeps_the_previous_session(ns, tmp_path):
    rcs.open("good")
    (tmp_path / ".rotifer" / "junk").mkdir()
    (tmp_path / ".rotifer" / "junk" / "file.txt").write_text("not a session")
    with pytest.raises(ValueError):
        rcs.open("junk")
    assert rcs.current()["name"].tolist() == ["good"]


def test_replace_empties_an_existing_session(ns, tmp_path):
    ns["x"] = 1
    rcs.open("s")
    rcs.save()
    rcs.open("s", replace=True)
    assert rcs.ls().empty
    assert [p.name for p in (tmp_path / ".rotifer").iterdir()] == ["s"]


def test_replace_refuses_a_directory_that_is_not_a_session(ns, tmp_path):
    junk = tmp_path / ".rotifer" / "junk"
    junk.mkdir(parents=True)
    (junk / "keep.txt").write_text("data")
    with pytest.raises(ValueError, match="not a session"):
        rcs.open("junk", replace=True)
    assert (junk / "keep.txt").read_text() == "data"


def test_replace_failure_keeps_the_old_session(ns, tmp_path, monkeypatch):
    ns["x"] = 1
    rcs.open("s")
    rcs.save()
    rcs.close()
    real_rename = type(tmp_path).rename

    def failing_rename(self, target):
        if self.name.startswith(".s.new-"):
            raise OSError("disk full")
        return real_rename(self, target)

    with monkeypatch.context() as m:
        m.setattr(type(tmp_path), "rename", failing_rename)
        with pytest.raises(OSError, match="disk full"):
            rcs.open("s", replace=True)
    assert [p.name for p in (tmp_path / ".rotifer").iterdir()] == ["s"]
    assert rcs.ls("s")["name"].tolist() == ["x"]


def test_available_lists_sessions_and_skips_others(ns, tmp_path):
    rcs.open("b")
    rcs.open("a")
    root = tmp_path / ".rotifer"
    (root / "not-a-session").mkdir()
    (root / "broken").mkdir()
    (root / "broken" / "manifest.json").write_text("{not json")
    table = rcs.available()
    assert table["name"].tolist() == ["a", "b"]
    assert table["current"].tolist() == [True, False]
    assert (table["bytes"] > 0).all()
    assert rcs.saved is rcs.available


def test_available_on_missing_directory_is_empty(ns):
    assert rcs.available("nowhere").empty


def test_get_and_info_leave_the_namespace_alone(ns):
    ns["x"] = [1, 2]
    rcs.open("s")
    rcs.save()
    ns["x"] = "changed"
    assert rcs.get("x") == [1, 2]
    assert rcs.info("x")["type"] == "builtins.list"
    assert ns == {"x": "changed"}
    for call in (rcs.get, rcs.info, rcs.remove):
        with pytest.raises(KeyError, match="missing"):
            call("missing")


def test_remove_deletes_from_the_session_only(ns):
    ns.update(a=1, b=2)
    rcs.open("s")
    rcs.save()
    assert rcs.remove("a").removed == ["a"]
    assert rcs.ls()["name"].tolist() == ["b"]
    assert ns == {"a": 1, "b": 2}
    assert "a" in rcs.save().saved


def test_diff_compares_the_namespace_with_the_open_session(ns):
    ns.update(a=1, b=2, big="x" * 1000)
    rcs.open("s")
    rcs.save()
    del ns["b"]
    ns.update(a=5, c=3)
    names = rcs.diff()
    assert (names.added, names.removed, names.changed) == (["c"], ["b"], [])
    assert rcs.diff(level="content").changed == ["a"]
    assert rcs.diff("content", max_bytes=500).unknown == ["big"]
    with pytest.raises(ValueError, match="level"):
        rcs.diff("everything")


def test_open_session_survives_a_change_of_directory(ns, tmp_path, monkeypatch):
    ns["x"] = 1
    rcs.open("s")
    (tmp_path / "elsewhere").mkdir()
    monkeypatch.chdir(tmp_path / "elsewhere")
    assert rcs.save().saved == ["x"]
    assert rcs.get("x") == 1
    rcs.close()
    assert rcs.load().loaded == ["x"]
    assert list((tmp_path / "elsewhere").iterdir()) == []


@pytest.fixture
def old_session(tmp_path):
    """Path of a shelve session, the format `save_session` used to write."""
    old = tmp_path / "data" / "old"
    old.parent.mkdir()
    with shelve.open(str(old)) as db:
        db["n"] = 5
    return old


@pytest.mark.parametrize("options, folder", [
    ({}, ".rotifer/old"),
    ({"name": "new", "path": "sessions"}, "sessions/new"),
])
def test_convert_writes_a_session_and_does_not_open_it(
        ns, tmp_path, old_session, options, folder):
    before = {p: p.read_bytes() for p in old_session.parent.iterdir()}
    with pytest.warns(FutureWarning):
        report = rcs.convert(old_session, **options)
    assert not report.failed
    assert rcs.current().empty and ns == {}
    assert {p: p.read_bytes() for p in old_session.parent.iterdir()} == before
    assert (tmp_path / folder / "manifest.json").is_file()
    rcs.load(options.get("name", "old"), path=options.get("path", ".rotifer"))
    assert ns == {"n": 5}


def test_convert_never_overwrites_a_session(ns, old_session):
    ns["x"] = 1
    rcs.open("old")
    rcs.save()
    with pytest.raises(ValueError, match="already a session"):
        rcs.convert(old_session)
    assert rcs.get("x") == 1


def test_convert_missing_file_or_bad_name_creates_no_session(ns, tmp_path, old_session):
    with pytest.raises(FileNotFoundError):
        rcs.convert("missing")
    with pytest.raises(ValueError, match="invalid session name"):
        rcs.convert(old_session, name="a/b")
    assert list(tmp_path.glob(".rotifer/*")) == []


def test_star_import_keeps_builtin_open():
    namespace = {}
    exec("from rotifer.core.session import *", namespace)
    assert "open" not in namespace


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
