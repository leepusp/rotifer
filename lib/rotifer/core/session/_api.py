"""
The session interface: module functions over one background session.

Each Python process has at most one open session. The functions below keep it
in `_current` and pass every call to its `Session` object, so user code never
handles the object itself. `close()` remembers the closed session in
`_latest`, which `load()` with no name reopens.
"""

import os
import secrets
import shutil
import warnings
from dataclasses import dataclass
from pathlib import Path

from rotifer.core.logger import get_logger
from rotifer.core.session._context import default_namespace
from rotifer.core.session._log import CommandLog
from rotifer.core.session._manifest import MANIFEST_NAME, read_manifest
from rotifer.core.session._session import Session

logger = get_logger(__name__)

DEFAULT_PATH = ".rotifer"
COLUMNS = ["name", "path", "bytes", "variables", "updated", "current"]


@dataclass
class _Open:
    """The open session: its name, root directory, engine and command log."""
    name: str
    root: Path
    session: Session
    log: CommandLog


_current = None     # _Open, or None when no session is open
_latest = None      # (name, root) of the session closed last, or None


# ---------------------------------------------------------------- helpers

def _check_name(name):
    """Raise ValueError unless `name` is a plain directory name."""
    if not isinstance(name, str) or not name.strip():
        raise ValueError(f"session name must be a non-empty string, not {name!r}")
    if name.startswith(".") or "\0" in name or any(
            sep in name for sep in ("/", "\\", os.sep)):
        raise ValueError(f"invalid session name {name!r}: use a plain name, "
                         f"without path separators or a leading dot")
    return name


def _require():
    if _current is None:
        raise RuntimeError("no session is open; call rotifer.core.session.open() first")
    return _current


def _disk_usage(directory):
    """Total size in bytes of the files under `directory`; unreadable files count 0."""
    total = 0
    for top, _dirs, files in os.walk(directory):
        for name in files:
            try:
                total += os.stat(os.path.join(top, name)).st_size
            except OSError:
                pass
    return total


def _row(name, directory):
    """One row of `current()` / `available()`. Raises if the manifest is unreadable."""
    manifest = read_manifest(directory)
    is_current = (_current is not None
                  and _current.session.path.resolve() == Path(directory).resolve())
    return [name, str(directory), _disk_usage(directory), len(manifest.variables),
            manifest.updated, is_current]


def _frame(rows):
    import pandas as pd
    return pd.DataFrame(rows, columns=COLUMNS)


def _replace_session(target):
    """Swap the session at `target` for a new, empty one.

    The new session is built in a hidden sibling first; the old one is moved
    aside and deleted only once the new one is in place. A directory that is
    not a session is never deleted.
    """
    if not (target / MANIFEST_NAME).exists():
        if target.exists() and (not target.is_dir() or any(target.iterdir())):
            raise ValueError(f"{target} exists and is not a session directory; "
                             f"it will not be replaced")
        return Session(target)
    token = secrets.token_hex(4)
    fresh = target.with_name(f".{target.name}.new-{token}")
    old = target.with_name(f".{target.name}.old-{token}")
    Session(fresh)
    try:
        target.rename(old)
    except BaseException:
        shutil.rmtree(fresh, ignore_errors=True)
        raise
    try:
        fresh.rename(target)
    except BaseException:
        old.rename(target)
        shutil.rmtree(fresh, ignore_errors=True)
        raise
    shutil.rmtree(old, ignore_errors=True)
    if old.exists():
        logger.warning("could not delete the replaced session at %s", old)
    return Session(target, create=False)


def _activate(name, root, session):
    """Make `session` the open session, closing the previous one."""
    global _current
    if _current is not None:
        close()
    log = CommandLog(session.path)
    log.start()
    _current = _Open(name, root, session, log)


# ------------------------------------------------------------------ API

def open(name, replace=False, path=DEFAULT_PATH):
    """
    Open a session, creating it if needed, and make it the current one.

    Parameters
    ----------
    name : str
        Session name: a plain directory name under `path`.
    replace : bool, default False
        Replace an existing session with an empty one. The old session is
        deleted only after the new one is in place.
    path : str or pathlib.Path, default ".rotifer"
        Directory that holds the sessions. Use "." for the current directory.

    Raises
    ------
    ValueError
        If `name` is not a plain name, or `path/name` exists and is not a
        session directory.

    Notes
    -----
    A session already open is closed first, but only once the new one is
    ready: if opening fails, the previous session stays open. Each call
    starts a new command log, `log.<N>.py` (see `CommandLog`).

    Examples
    --------
    >>> import tempfile
    >>> from rotifer.core import session as rcs
    >>> root = tempfile.mkdtemp()
    >>> rcs.open("demo", path=root)
    >>> rcs.current()["name"].tolist()
    ['demo']
    >>> rcs.close()
    """
    root = Path(path).absolute()    # os.chdir() must not lose the session
    target = root / _check_name(name)
    session = _replace_session(target) if replace else Session(target)
    _activate(name, root, session)


def current():
    """
    Describe the open session.

    Returns
    -------
    pandas.DataFrame
        One row with the columns "name", "path", "bytes" (disk usage),
        "variables", "updated" and "current"; no rows if no session is open.
    """
    if _current is None:
        return _frame([])
    return _frame([_row(_current.name, _current.session.path)])


def available(path=DEFAULT_PATH):
    """
    Describe every session under `path`.

    Parameters
    ----------
    path : str or pathlib.Path, default ".rotifer"
        Directory that holds the sessions.

    Returns
    -------
    pandas.DataFrame
        One row per session, sorted by name, with the columns of `current()`.
        Directories that are not readable sessions are left out with a
        warning in the log; hidden directories are ignored.
    """
    root = Path(path)
    rows = []
    try:
        entries = sorted(root.iterdir())
    except FileNotFoundError:
        entries = []
    for entry in entries:
        if entry.name.startswith(".") or not (entry / MANIFEST_NAME).is_file():
            continue
        try:
            rows.append(_row(entry.name, entry))
        except Exception as exc:
            logger.warning("skipping session %s: %s", entry, exc)
    return _frame(rows)


saved = available


def ls(name=None, path=DEFAULT_PATH):
    """
    List the variables saved in a session.

    Parameters
    ----------
    name : str, optional
        Session to list. Default: the open session.
    path : str or pathlib.Path, default ".rotifer"
        Directory that holds the sessions; used only with `name`.

    Returns
    -------
    pandas.DataFrame
        The table of `Session.ls`.

    Raises
    ------
    RuntimeError
        If `name` is None and no session is open.
    FileNotFoundError
        If there is no session called `name`.
    """
    if name is None:
        return _require().session.ls()
    return Session(Path(path) / _check_name(name), create=False).ls()


def save(name=None, path=None):
    """
    Save the user namespace into the open session.

    Variables saved before but gone from the namespace are removed, so the
    session mirrors the namespace.

    Parameters
    ----------
    name : str, optional
        Save into this session instead: it is opened first with `open(name)`
        and stays open.
    path : str or pathlib.Path, optional
        Directory for `name`. Default: that of the open session, else
        ".rotifer".

    Returns
    -------
    Report
        What was saved, left unchanged, skipped, failed or removed.

    Raises
    ------
    RuntimeError
        If `name` is None and no session is open.
    """
    if name is not None:
        if path is None:
            path = _current.root if _current is not None else DEFAULT_PATH
        open(name, path=path)
    elif path is not None:
        raise ValueError("path is only used together with name")
    return _require().session.save(ns=default_namespace(), prune=True)


def load(name=None, path=DEFAULT_PATH):
    """
    Load a saved session into the user namespace and make it the open one.

    Parameters
    ----------
    name : str, optional
        Session to load. Default: the session closed last by `close()`.
    path : str or pathlib.Path, default ".rotifer"
        Directory that holds the sessions; ignored when `name` is None.

    Returns
    -------
    Report
        What was loaded; variables that could not be read are in `failed`
        and the others are still loaded.

    Raises
    ------
    FileNotFoundError
        If there is no such session. Nothing is created.
    RuntimeError
        If `name` is None and no session was closed yet.
    """
    if name is None:
        if _latest is None:
            raise RuntimeError("no session was closed yet; give a session name")
        name, root = _latest
    else:
        root = Path(path).absolute()
    session = Session(root / _check_name(name), create=False)
    report = session.load(ns=default_namespace())
    _activate(name, root, session)
    return report


def get(name):
    """
    Read one variable of the open session without loading it.

    Parameters
    ----------
    name : str
        Name of the variable.

    Returns
    -------
    object
        The saved value. The user namespace is not changed.

    Raises
    ------
    RuntimeError
        If no session is open.
    KeyError
        If the session has no variable `name`.
    ValueError
        If the saved files do not match their checksum.
    """
    return _require().session.get(name)


def info(name):
    """
    Describe one variable of the open session.

    Parameters
    ----------
    name : str
        Name of the variable.

    Returns
    -------
    dict
        The manifest entry of the variable, as in `Session.info`. The value
        itself is not read.

    Raises
    ------
    RuntimeError
        If no session is open.
    KeyError
        If the session has no variable `name`.
    """
    return _require().session.info(name)


def remove(name):
    """
    Delete one variable from the open session.

    The user namespace is not changed, so a variable that is still there is
    saved again by the next `save()`.

    Parameters
    ----------
    name : str
        Name of the variable.

    Returns
    -------
    Report
        The report, with `name` in `removed`.

    Raises
    ------
    RuntimeError
        If no session is open.
    KeyError
        If the session has no variable `name`.
    """
    return _require().session.remove(name)


def diff(level="names", max_bytes=None):
    """
    Compare the user namespace with the open session.

    By default only names are compared: a variable whose value changed is
    listed in `unchanged`. Use `level="content"` to find changed values.

    Parameters
    ----------
    level : {"names", "summary", "content"}, default "names"
        How closely to compare variables, as in `Session.diff`.
    max_bytes : int, optional
        Largest value, in estimated bytes, that "content" compares. Default:
        no limit.

    Returns
    -------
    DiffResult
        The names in `added`, `removed`, `changed`, `unchanged` and
        `unknown`.

    Raises
    ------
    RuntimeError
        If no session is open.
    ValueError
        If `level` is not one of the three levels.
    """
    return _require().session.diff(ns=default_namespace(), level=level,
                                   max_bytes=max_bytes)


def convert(old, name=None, path=DEFAULT_PATH):
    """
    Convert an old shelve session into a new session.

    The old files are read, never changed. The new session is not opened:
    use `load(name)` for that.

    Parameters
    ----------
    old : str or pathlib.Path
        Path given to `save_session` when the old session was saved.
    name : str, optional
        Name of the new session. Default: the file name of `old`.
    path : str or pathlib.Path, default ".rotifer"
        Directory that holds the sessions. If it is the directory of `old`
        itself, give a `name`, since the new session cannot replace the file.

    Returns
    -------
    Report
        What was converted; variables that could not be read are in `failed`.

    Raises
    ------
    FileNotFoundError
        If there is no old session at `old`.
    ValueError
        If `name` is not a plain name, if `path/name` already exists, or if
        `old` is not a shelve session.

    Warns
    -----
    FutureWarning
        The reader of old sessions is temporary.
    """
    target = Path(path) / _check_name(Path(old).name if name is None else name)
    return Session.convert(old, target).conversion_report


def close():
    """
    Close the open session.

    The command log stops and the session is remembered, so `load()` with no
    name reopens it. Nothing is saved: call `save()` first.

    Warns
    -----
    UserWarning
        If no session is open; nothing is done.
    """
    global _current, _latest
    if _current is None:
        warnings.warn("no session is open; nothing to close", stacklevel=2)
        return
    _current.log.stop()
    _latest = (_current.name, _current.root)
    _current = None
