"""
Every module of the library imports, with the extras in pyproject.toml.

CI also runs this file against a wheel installed in a fresh environment
(the clean-install job), which catches files missing from the package and
dependencies missing from pyproject.toml. rotifer.devel is not part of
the library and is left out.
"""

import importlib
import pathlib
import sys

import pytest

import rotifer

# Module: (fails when, why). Strict xfail: the entry must go once it imports.
KNOWN_FAILURES = {
    "rotifer.db.local.ete3": (
        sys.version_info >= (3, 13),
        "ete3 needs the cgi module removed in Python 3.13 (#186)",
    ),
}


def library_modules():
    """
    Names of the modules of the installed package, found without importing
    them: every .py file whose directories all have an __init__.py. In an
    editable install this is lib/rotifer, so a stray .py file there is
    imported too; in the wheel it is exactly what was packaged.
    """
    root = pathlib.Path(rotifer.__file__).parent
    names = []
    for path in root.rglob("*.py"):
        parts = path.relative_to(root).with_suffix("").parts
        if parts[0] == "devel":
            continue
        if not all(root.joinpath(*parts[:i], "__init__.py").is_file() for i in range(1, len(parts))):
            continue
        if parts[-1] == "__init__":
            parts = parts[:-1]
        names.append(".".join(("rotifer", *parts)))
    return sorted(names)


def cases():
    for name in library_modules():
        marks = []
        if name in KNOWN_FAILURES:
            condition, reason = KNOWN_FAILURES[name]
            marks.append(pytest.mark.xfail(condition, reason=reason, raises=ImportError))
        yield pytest.param(name, id=name, marks=marks)


@pytest.mark.parametrize("name", cases())
def test_module_imports(name):
    importlib.import_module(name)
