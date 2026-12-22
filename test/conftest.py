"""
Shared pytest setup for the whole suite. Rules: docs/contributing/testing.md

* Makes the helper modules in this directory importable from every test
  (``import _golden``).
* Isolates the suite from the developer's machine: HOME and the ROTIFER_*
  user and cache directories point to a throw-away directory for the
  whole run, so no test reads or writes ``~/.rotifer`` or ``~/.cache``.
* Makes a test fail when it connects to another host from the test
  process. A test that needs the internet is marked ``network`` and only
  runs with ``--run-network``.
* Skips a test marked ``requires_program("name")`` when ``name`` is not
  on PATH.
"""

import ipaddress
import os
import shutil
import socket
import sys
import tempfile

import pytest

TEST = os.path.dirname(os.path.realpath(__file__))
if TEST not in sys.path:
    sys.path.insert(0, TEST)

# Variables that make rotifer, or a library it uses, read the developer's
# own files. They are cleared for the run; tests that need one set it with
# monkeypatch.
_LEAKY = ("ROTIFER_BASE", "ROTIFER_DATA", "ROTIFER_USER", "ROTIFER_CACHE", "XDG_CACHE_HOME", "XDG_CONFIG_HOME")
_HOME = None
# The developer's own HOME, for tools that need their configuration (git).
REAL_HOME = os.environ.get("HOME", "")


def pytest_addoption(parser):
    parser.addoption(
        "--run-network", action="store_true",
        help="run tests marked network, which reach other hosts",
    )


def pytest_configure(config):
    """Point HOME at a throw-away directory before any test imports rotifer."""
    global _HOME
    _HOME = tempfile.mkdtemp(prefix="rotifer-test-home-")
    for name in _LEAKY:
        os.environ.pop(name, None)
    os.environ["HOME"] = _HOME


def pytest_unconfigure(config):
    if _HOME:
        shutil.rmtree(_HOME, ignore_errors=True)


def pytest_collection_modifyitems(config, items):
    run_network = config.getoption("--run-network")
    for item in items:
        if item.get_closest_marker("network") and not run_network:
            item.add_marker(pytest.mark.skip(reason="reaches other hosts; run with --run-network"))
        for marker in item.iter_markers("requires_program"):
            for program in marker.args:
                if shutil.which(program) is None:
                    item.add_marker(pytest.mark.skip(reason=f"needs the {program} program on PATH"))


class NetworkBlocked(RuntimeError):
    """A test tried to reach another host without the network marker."""


def _is_local(host):
    if host == "localhost":
        return True
    try:
        return ipaddress.ip_address(host).is_loopback
    except ValueError:  # a host name other than localhost
        return False


@pytest.fixture(autouse=True)
def _block_network(request, monkeypatch):
    """Fail any connection to another host unless the test is marked network."""
    if request.node.get_closest_marker("network"):
        return
    connect = socket.socket.connect
    connect_ex = socket.socket.connect_ex

    def check(sock, address):
        if sock.family in (socket.AF_INET, socket.AF_INET6) and not _is_local(address[0]):
            raise NetworkBlocked(
                f"{request.node.nodeid} connects to {address[0]}; "
                "mark it @pytest.mark.network or replace the call with a fake"
            )

    def guarded_connect(sock, address):
        check(sock, address)
        return connect(sock, address)

    def guarded_connect_ex(sock, address):
        check(sock, address)
        return connect_ex(sock, address)

    monkeypatch.setattr(socket.socket, "connect", guarded_connect)
    monkeypatch.setattr(socket.socket, "connect_ex", guarded_connect_ex)
