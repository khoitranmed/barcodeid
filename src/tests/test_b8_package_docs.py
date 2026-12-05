"""B2-B8 (D72-6/D72-7): the local run package documents itself.

README.md at the repository root explains the local install (hashed lock or Docker), the CLI and the app, inputs and
outputs, the data sources (GenBank sequences, MycoBank names), cites de Hoog et al. 2023 and Houbraken et al. 2020,
and states the licence (Apache License, Version 2.0). examples/ holds the 16 smoke queries and the CLI output they give
at this version; environment.yml installs from the lock."""
from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
import tomllib

from golden_cases import REPO_ROOT

ROOT = REPO_ROOT.parent
README = (ROOT / "README.md").read_text(encoding="utf-8") if (ROOT / "README.md").exists() else ""
EXAMPLES = ROOT / "examples"


def test_readme_covers_install_usage_data_and_citations():
    for needle in ("pip install --require-hashes -r src/requirements.lock", "docker build", "docker run",
                   "python barcodeid_engine.py identify", "streamlit run app.py", "GenBank", "MycoBank",
                   "10.1128/jcm.00873-23", "10.1016/j.simyco.2020.05.002", "Apache License, Version 2.0",
                   "examples/smoke_queries.fasta", "3,330"):
        assert needle in README, needle
    assert "website" not in README.lower()


def test_pyproject_points_to_the_readme_and_keeps_the_licence():
    meta = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert meta["readme"] == "README.md"
    assert meta["license"] == {"text": "Apache-2.0"}


def test_environment_file_installs_from_the_lock():
    env = (ROOT / "environment.yml").read_text(encoding="utf-8")
    assert "python=3.11" in env and "-r src/requirements.lock" in env


def test_examples_are_the_smoke_queries():
    assert (EXAMPLES / "smoke_queries.fasta").read_bytes() == (REPO_ROOT / "tests" / "smoke_queries_v1rc10.fasta").read_bytes()


def test_examples_reproduce_the_expected_output(tmp_path):
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)
    proc = subprocess.run([sys.executable, "barcodeid_engine.py", "identify", str(EXAMPLES / "smoke_queries.fasta"),
                           "--output-dir", str(tmp_path), "--jsonl"],
                          cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", env=env)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    exp = EXAMPLES / "expected"

    def rows(p):
        with open(p, encoding="utf-8-sig", newline="") as fh:
            return list(csv.DictReader(fh))

    def objs(p):
        return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]

    def same(a, b):
        # floats may differ in the last bit between platforms (libm); everything else must be equal
        if isinstance(a, float) and isinstance(b, float):
            return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-15)
        if isinstance(a, dict) and isinstance(b, dict):
            return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
        if isinstance(a, list) and isinstance(b, list):
            return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
        return a == b

    assert rows(tmp_path / "smoke_queries_result.csv") == rows(exp / "smoke_queries_result.csv")
    assert same(objs(tmp_path / "smoke_queries_result.jsonl"), objs(exp / "smoke_queries_result.jsonl"))
