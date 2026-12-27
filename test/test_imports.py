"""
Every module of the library imports, with the extras in pyproject.toml.

CI also runs this file against a wheel installed in a fresh environment
(the clean-install job), which catches files missing from the package and
dependencies missing from pyproject.toml. rotifer.devel is not part of
the library and is left out.
"""

import importlib
import pathlib

import pytest

import rotifer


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


@pytest.mark.parametrize("name", library_modules())
def test_module_imports(name):
    importlib.import_module(name)
