"""What the *installed* package promises, as opposed to what this checkout can do.

This file exists because of a bug no other test in this suite could have found. ``--params`` reads
TOML, and on Python 3.10 that means the `tomli` backport, which was not declared as a dependency.
The suite never noticed: `pytest` and `mypy` both require `tomli` below 3.11, so the dev extra
supplied it and CI's 3.10 job passed happily. A plain ``pip install zombi2`` on 3.10 did not supply
it, and the documented ``--params`` workflow died with a raw ``ModuleNotFoundError``.

Python 3.11+ now supplies TOML parsing through the standard library, so the backport is no longer
needed. The lesson generalises: **a dev environment cannot test its own completeness**. These tests
compare declared metadata against actual imports, rather than what happens to be importable here,
and guard the Python minimum that makes standard-library TOML parsing available.
"""

from __future__ import annotations

import ast
import pathlib
import sys
import tomllib

import pytest

_ROOT = pathlib.Path(__file__).resolve().parent.parent
_PKG = _ROOT / "zombi2"


def _pyproject() -> dict:
    path = _ROOT / "pyproject.toml"
    if not path.exists():
        pytest.skip("not running from a source checkout")
    with open(path, "rb") as f:
        return tomllib.load(f)


def _declared_runtime_names() -> set[str]:
    """The distribution names in ``[project] dependencies``, lowercased, markers stripped."""
    names = set()
    for spec in _pyproject()["project"]["dependencies"]:
        head = spec.split(";")[0]
        for sep in ("<=", ">=", "==", "~=", "!=", "<", ">", "["):
            head = head.split(sep)[0]
        names.add(head.strip().lower())
    return names


def _third_party_imports() -> set[str]:
    """Every top-level module the package imports that is neither ours nor in the standard library.

    Read from the AST rather than by importing, so this reports what the *code* needs on a machine
    that does not happen to have it — which is the whole point."""
    ours = {"zombi2"}
    stdlib = set(sys.stdlib_module_names)
    found: set[str] = set()
    for path in _PKG.rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                found.update(a.name.split(".")[0] for a in node.names)
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                found.add(node.module.split(".")[0])
    return {m for m in found if m not in ours and m not in stdlib}


def test_every_third_party_import_is_a_declared_dependency():
    """The guard the tomli bug walked straight past.

    An import that is not declared works fine here — something else in the dev extra dragged it in —
    and fails for the person who installed the package. Comparing the code against the *metadata*
    rather than against this interpreter is what makes the check meaningful."""
    undeclared = _third_party_imports() - _declared_runtime_names()
    # optional extras: imported behind a try/except or inside a function, for a feature that says so
    optional = {"phylustrator", "matplotlib", "scipy", "pytest"}
    assert not (undeclared - optional), (
        f"zombi2 imports {sorted(undeclared - optional)} but does not declare "
        f"{'it' if len(undeclared - optional) == 1 else 'them'} in [project] dependencies. This "
        f"passes here only because something in the dev extra supplies it; a plain "
        f"`pip install zombi2` would not.")


def test_python_minimum_supports_standard_library_toml():
    project = _pyproject()["project"]
    assert project["requires-python"] == ">=3.11"
    assert "Programming Language :: Python :: 3.11" in project["classifiers"]
    assert "Programming Language :: Python :: 3.10" not in project["classifiers"]


def test_tomli_is_not_a_runtime_dependency():
    assert "tomli" not in _declared_runtime_names(), (
        "Python 3.11+ supplies tomllib; the tomli backport is no longer needed")


def test_the_params_reader_uses_standard_library_toml():
    source = (_PKG / "cli" / "_params.py").read_text(encoding="utf-8")
    imports = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            imports.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            imports.add(node.module.split(".")[0])
    assert "tomllib" in imports
    assert "tomli" not in imports, "the params reader must not retain the obsolete backport"
