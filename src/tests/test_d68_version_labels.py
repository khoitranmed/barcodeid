"""D68-1 (signed 2026-10-06): every user-visible version label comes from barcodeid.RELEASE / VERSION.

Before: app.py hard-coded RELEASE_LABEL = "v1.0-rc9", so the rc10 bundle's web header read "release v1.0-rc9"
(D67 checklist). Now no shipped entry point or packaging script holds a release literal; only
barcodeid/__init__.py does. The web header and `barcodeid_engine.py --version` show RELEASE."""
from __future__ import annotations

import os
import re
import subprocess
import sys

import pytest

from golden_cases import REPO_ROOT

# a release label: v<major>.<minor>[.<patch>][-rc<n>] (v1.0-rc10, v1.0, ...)
RELEASE_RE = re.compile(r"v\d+\.\d+(?:\.\d+)?(?:-rc\d+)?")
SCANNED = [REPO_ROOT / "app.py", REPO_ROOT / "barcodeid" / "cli.py", REPO_ROOT / "make_web_bundle.py",
           REPO_ROOT / "db_bundle.py"]


@pytest.mark.parametrize("path", SCANNED, ids=lambda p: p.name)
def test_no_release_literal_outside_barcodeid_init(path):
    hits = [(i, line.strip()) for i, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1)
            if RELEASE_RE.search(line)]
    assert hits == [], hits


def test_release_is_defined_in_barcodeid_init():
    from barcodeid import RELEASE
    assert RELEASE_RE.fullmatch(RELEASE)
    assert RELEASE_RE.search((REPO_ROOT / "barcodeid" / "__init__.py").read_text(encoding="utf-8"))


def test_release_is_v1_0_and_engine_2_3_0():
    """D84-15 (Q21): one version number, RELEASE v1.0 and VERSION 1.0 (the test name predates it)."""
    from barcodeid import RELEASE, VERSION
    assert (RELEASE, VERSION) == ("v1.0", "1.0")


def test_cli_version_shows_version_and_release():
    from barcodeid import RELEASE, VERSION
    proc = subprocess.run([sys.executable, "barcodeid_engine.py", "--version"], cwd=str(REPO_ROOT),
                          capture_output=True, text=True, encoding="utf-8")
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == f"BarcodeID {RELEASE}" == f"BarcodeID v{VERSION}"


def test_web_header_shows_the_release(monkeypatch):
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
    from barcodeid import RELEASE, VERSION
    monkeypatch.delenv("ITS_DECISION_RULE", raising=False)
    monkeypatch.chdir(REPO_ROOT)
    registry = REPO_ROOT / "workspace" / "registry.json"
    saved = registry.read_bytes() if registry.exists() else None
    try:
        at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=300)
        at.run()
        assert not at.exception, at.exception
        html = " ".join(m.value for m in at.markdown)
    finally:
        if saved is not None:
            registry.write_bytes(saved)
    assert f"BarcodeID {RELEASE}" in html and "· release" not in html and f"v{VERSION} · " not in html
    assert f'<span class="version-pill">{RELEASE}</span>' in html
