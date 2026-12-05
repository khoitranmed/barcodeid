"""D63-4 (signed 2026-10-05): the build-database reports of an earlier database build (engine 2.1.0, read by
nothing) are not shipped.

`build-database` writes <base>_database_summary.json and <base>_quality_report.txt next to the reference; they
must not sit in src/data, be named by the manifest or the Dockerfile, or reach the image if regenerated."""
from __future__ import annotations

import fnmatch
import json
import subprocess
from pathlib import Path

from golden_cases import REPO_ROOT

DATA = REPO_ROOT / "data"
REPORTS = ("ref_database_summary.json", "ref_quality_report.txt")


def test_manifest_and_dockerfile_do_not_name_them():
    manifest = json.loads((DATA / "ref_manifest.json").read_text(encoding="utf-8"))
    paths = {v.get("path") for v in manifest.values() if isinstance(v, dict)}
    assert not paths & set(REPORTS)
    dockerfile = (REPO_ROOT / "Dockerfile").read_text(encoding="utf-8")
    assert not any(n in dockerfile for n in REPORTS)


def test_dockerignore_keeps_regenerated_reports_out_of_the_image():
    patterns = [ln.strip() for ln in (REPO_ROOT / ".dockerignore").read_text(encoding="utf-8").splitlines()
                if ln.strip() and not ln.startswith("#")]
    for name in REPORTS:
        assert any(fnmatch.fnmatch(f"data/{name}", p) for p in patterns), name
