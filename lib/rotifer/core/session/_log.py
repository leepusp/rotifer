"""
Command and error logs of an open session.

Each `open()` or `load()` claims a new number N in the session directory.
Inside IPython the commands typed from then on go to `log.<N>.py`, written by
IPython's own logger (the one behind `%logstart`), and the traceback of every
failed cell goes to `log.<N>.err`. In a plain Python process there are no
commands to record: `log.<N>.py` holds only its header, and an uncaught
exception goes to `log.<N>.err`.

Logging never interrupts the work: any error here becomes a warning in the
`rotifer` log.
"""

import os
import re
import sys
import traceback
from datetime import datetime
from pathlib import Path

from rotifer.core.logger import get_logger
from rotifer.core.session._context import _ipython

logger = get_logger(__name__)

_LOG_NAME = re.compile(r"^log\.(\d+)\.(?:py|err)$")


def _now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def _claim(directory):
    """Create `log.<N>.py` with the next free N and return (N, path).

    The file is created with O_EXCL, so two processes never get the same N.
    """
    used = [int(m.group(1)) for p in directory.iterdir()
            if (m := _LOG_NAME.match(p.name))]
    number = max(used, default=0) + 1
    while True:
        path = directory / f"log.{number}.py"
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
        except FileExistsError:
            number += 1
            continue
        os.close(fd)
        return number, path


class CommandLog:
    """
    The command log and error log of one open session.

    Parameters
    ----------
    directory : str or pathlib.Path
        The session directory.

    Attributes
    ----------
    number : int or None
        N of `log.<N>.py`, or None before `start()` or if it failed.
    path : pathlib.Path or None
        The command log file.
    err_path : pathlib.Path or None
        The error log file. It is created at the first error.
    """

    def __init__(self, directory):
        self.directory = Path(directory)
        self.number = None
        self.path = None
        self.err_path = None
        self._shell = None
        self._ipython_log = False     # True if we started IPython's logger
        self._hook = None             # our sys.excepthook, if installed
        self._previous_hook = None

    def start(self):
        """Claim a log number and start recording. Never raises."""
        try:
            self.number, self.path = _claim(self.directory)
            self.err_path = self.directory / f"log.{self.number}.err"
            self._shell = _ipython()
            header = (f"# rotifer session log {self.number}, "
                      f"started {_now()}\n")
            if self._shell is None:
                self.path.write_text(header + "# Commands are recorded only "
                                     "inside IPython or Jupyter.\n",
                                     encoding="utf-8")
                self._install_excepthook()
            else:
                self.path.write_text(header, encoding="utf-8")
                self._start_ipython()
        except Exception as exc:
            logger.warning("session log not started: %s", exc)

    def stop(self):
        """Stop recording and undo every hook `start()` installed. Never raises."""
        try:
            if self._shell is not None:
                try:
                    self._shell.events.unregister("post_run_cell", self._post_run_cell)
                except ValueError:
                    pass
                pylog = self._shell.logger
                if self._ipython_log and pylog.logfile is not None \
                        and Path(pylog.logfname) == self.path:
                    pylog.logstop()
            if self._hook is not None and sys.excepthook is self._hook:
                sys.excepthook = self._previous_hook
        except Exception as exc:
            logger.warning("session log not stopped cleanly: %s", exc)
        finally:
            self._ipython_log = False
            self._hook = None
            self._shell = None

    # ------------------------------------------------------------- internals

    def _start_ipython(self):
        pylog = self._shell.logger
        if pylog.logfile is not None:
            logger.warning("IPython is already logging to %s; commands of this "
                           "session are not recorded in %s",
                           pylog.logfname, self.path.name)
        else:
            pylog.logstart(logfname=str(self.path), logmode="append")
            self._ipython_log = True
        self._shell.events.register("post_run_cell", self._post_run_cell)

    def _post_run_cell(self, result):
        error = result.error_before_exec or result.error_in_exec
        if error is None:
            return
        info = getattr(result, "info", None)
        cell = getattr(info, "raw_cell", None)
        self._write_error(error, cell, getattr(result, "execution_count", None))

    def _install_excepthook(self):
        previous = sys.excepthook

        def hook(exc_type, exc, tb):
            if self._hook is hook:          # inert once stopped
                self._write_error(exc, None, None)
            previous(exc_type, exc, tb)

        self._previous_hook = previous
        self._hook = hook
        sys.excepthook = hook

    def _write_error(self, error, cell, count):
        try:
            lines = [f"# {_now()}"
                     + (f", In [{count}]" if count is not None else "") + "\n"]
            if cell:
                lines.append("".join(f"# >>> {line}\n" for line in cell.splitlines()))
            lines.extend(traceback.format_exception(type(error), error,
                                                    error.__traceback__))
            lines.append("\n")
            with self.err_path.open("a", encoding="utf-8") as f:
                f.writelines(lines)
        except Exception as exc:
            logger.warning("could not write %s: %s", self.err_path, exc)
