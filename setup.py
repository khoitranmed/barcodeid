"""Fills in the one piece of metadata pyproject.toml marks dynamic: version.

Not resolved via [tool.setuptools.dynamic] attr -- see the comment in
pyproject.toml's [tool.setuptools] section for why (src/barcodeid.py, the
legacy v1 monolith, shadows the src/barcodeid/ package for setuptools' attr
import machinery). Read by regex instead, so this never imports barcodeid and
never needs its dependencies installed first.
"""
import re
from pathlib import Path

from setuptools import setup

_init = Path(__file__).parent / "src" / "barcodeid" / "__init__.py"
_match = re.search(r'^VERSION\s*=\s*"([^"]+)"', _init.read_text(encoding="utf-8"), re.M)
if not _match:
    raise RuntimeError(f"Could not find VERSION in {_init}")

setup(version=_match.group(1))
