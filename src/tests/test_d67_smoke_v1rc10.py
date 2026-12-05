"""D67 step 4 (signed 2026-10-06): the rc10 post-deploy smoke set.

smoke_queries_v1rc10.fasta = the 10 rc9 smoke queries (unchanged) + the 5 D62 clinical queries + 1 Pichia
kudriavzevii type (C. krusei, D67-2). smoke_expected_v1rc10.csv was produced by the CLI of the extracted rc10
bundle (02a910ed); the post-deploy smoke script reads these files, and the shipped data must still give
exactly these calls."""
from __future__ import annotations

import csv
import importlib.util
import os
import subprocess
import sys

from golden_cases import REPO_ROOT

TESTS = REPO_ROOT / "tests"
FASTA = TESTS / "smoke_queries_v1rc10.fasta"
EXPECTED = TESTS / "smoke_expected_v1rc10.csv"


def _expected():
    with open(EXPECTED, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def test_the_first_ten_queries_are_the_rc9_smoke_queries():
    old = (TESTS / "smoke_queries_v1rc9.fasta").read_text(encoding="utf-8")
    assert FASTA.read_text(encoding="utf-8").startswith(old)


def test_c_krusei_smoke_call_names_kudriavzevii():
    row = next(r for r in _expected() if r["Sample"].startswith("MW284497.1|Pichia_kudriavzevii"))
    assert "kudriavzevii" in row["Primary_ID"]


def test_shipped_data_gives_the_expected_smoke_calls(tmp_path):
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)
    proc = subprocess.run([sys.executable, "barcodeid_engine.py", "identify", str(FASTA), "--output-dir", str(tmp_path)],
                          cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", env=env)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    with open(tmp_path / f"{FASTA.stem}_result.csv", encoding="utf-8-sig", newline="") as fh:
        got = {r["Sample"]: (r["Primary_Level"], r["Primary_ID"], r["Complex_Note"]) for r in csv.DictReader(fh)}
    assert got == {r["Sample"]: (r["Primary_Level"], r["Primary_ID"], r["Complex_Note"]) for r in _expected()}


def test_smoke_expectation_pins_the_public_note_column():
    """B2-B5d: the expected file pins the public note (CLI Complex_Note) next to the call, so a note that stops
    reaching the output is a smoke failure, not a silent change."""
    with open(EXPECTED, encoding="utf-8-sig", newline="") as fh:
        cols = csv.DictReader(fh).fieldnames
    assert cols == ["Sample", "Primary_Level", "Primary_ID", "Complex_Note"]
    assert any(r["Complex_Note"] for r in _expected())
