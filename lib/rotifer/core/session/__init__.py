"""
Save and restore the variables of a working session.

Use the module functions; one session is open at a time::

    from rotifer.core import session as rcs
    rcs.open("mysession")       # creates .rotifer/mysession if needed
    rcs.save()                  # saves the user namespace into it
    rcs.close()
    rcs.load("mysession")       # restores it later

A session is a directory with one or more files per variable and a JSON manifest
(`manifest.json`) that records what each file holds, how it was written and
the versions of Python and the main packages. The manifest structure is given
by `manifest_schema()`; `python -m rotifer.core.session schema` prints it.
Inside IPython each `open()` or `load()` also starts a command log,
`log.<N>.py`, and failed cells are written to `log.<N>.err`.

`Session` is the engine behind the functions, for tests and for code that
manages session directories itself.

This package does not print to stdout and does not ask questions. Messages go
to the `rotifer` logger.
"""

from rotifer.core.session._context import default_namespace
from rotifer.core.session._describe import describe
from rotifer.core.session._manifest import manifest_schema
from rotifer.core.session._session import DiffResult, Report, Session
from rotifer.core.session._api import (available, close, convert, current, diff,
                                       get, info, load, ls, open, remove, save,
                                       saved)

# `open` is left out of __all__ so that `from rotifer.core.session import *`
# does not hide the builtin open().
__all__ = ["DiffResult", "Report", "Session", "available", "close", "convert",
           "current", "default_namespace", "describe", "diff", "get", "info",
           "load", "ls", "manifest_schema", "remove", "save", "saved"]
