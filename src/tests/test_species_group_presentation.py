"""v1.0-rc9-fix: an ITS-group call must be VISIBLE on the web and in the CSV.

Before this fix `_render_results` built its Level filter from
("species", "complex", "genus", "unknown", "error") only, so every species_group
row was silently dropped from the Results table under the default filter — the
engine's most important new tier was invisible in the UI. The web test drives the
real app headlessly (streamlit.testing.v1.AppTest) with the A. amstelodami smoke
query; the CLI test pins the appended `Group_Members` column.

The AppTest half needs streamlit (the web venv); under an engine-only environment
it is skipped, never silently passed.
"""
from __future__ import annotations

import csv
import os
import subprocess
import sys
from pathlib import Path

import pytest

from golden_cases import REPO_ROOT

SMOKE_FASTA = REPO_ROOT / "tests" / "smoke_queries_v1rc9.fasta"
ACC = "MH858696.1"   # Aspergillus_amstelodami -> "Aspergillus (ITS group, n=4)"


def _smoke_record(acc: str) -> tuple[str, str]:
    hdr, seq = None, []
    with open(SMOKE_FASTA, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr and acc in hdr:
                    break
                hdr, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    assert hdr and acc in hdr, f"{acc} not in {SMOKE_FASTA.name}"
    return hdr, "".join(seq)


def test_web_results_table_and_card_show_the_its_group(monkeypatch):
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
    monkeypatch.delenv("ITS_DECISION_RULE", raising=False)
    monkeypatch.setenv("BARCODEID_PUBLIC", "")
    monkeypatch.chdir(REPO_ROOT)   # app.py resolves data/ and workspace/ relative to itself
    hdr, seq = _smoke_record(ACC)

    # app.py re-seeds workspace/registry.json (tracked) with absolute local paths on
    # every start; restore it so a test run never leaves the tree dirty.
    registry = REPO_ROOT / "workspace" / "registry.json"
    registry_bytes = registry.read_bytes() if registry.exists() else None
    try:
        _run_app_and_assert(AppTest, hdr, seq)
    finally:
        if registry_bytes is not None:
            registry.write_bytes(registry_bytes)


def _run_app_and_assert(AppTest, hdr: str, seq: str) -> None:
    at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=300)
    at.run()
    assert not at.exception
    [t for t in at.text_area if t.key == "paste_fasta"][0].set_value(f">{hdr}\n{seq}\n")
    [b for b in at.button if b.key == "btn_run"][0].click()
    at.run()
    assert not at.exception, at.exception

    # Results table under the DEFAULT filter: the species_group row is present.
    table = at.dataframe[0].value
    assert list(table["Level"]) == ["ITS species group"]
    assert table["Identification"].iloc[0] == "Aspergillus (ITS group, n=4)"
    assert table["Confidence score"].iloc[0] == "no score"
    flt = [b for b in at.button if b.key == "flt_species_group"][0]
    assert flt.label == "ITS species group 1" and not flt.disabled
    assert [b.label for b in at.button if b.key == "flt_all"] == ["All 1"]

    # Select the row -> the detail card renders the ITS-group block.
    at.session_state["results_table"] = {"selection": {"rows": [0], "columns": []}}
    at.run()
    assert not at.exception, at.exception
    html = " ".join(m.value for m in at.markdown)
    assert "ITS group" in html and "ITS-unresolved" in html
    assert "n/a (group)" in html
    assert "Candidate species" in html and "Aspergillus chevalieri" in html


def test_cli_csv_ends_with_group_members_populated_for_the_its_group(tmp_path):
    hdr, seq = _smoke_record(ACC)
    q = tmp_path / "q.fasta"
    q.write_text(f">{hdr}\n{seq}\n", encoding="utf-8")
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)
    env["PYTHONPATH"] = str(REPO_ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    proc = subprocess.run(
        [sys.executable, "-m", "barcodeid.cli", "identify", str(q), "--ref", "data/ref.fasta",
         "--output-dir", str(tmp_path / "res")],
        cwd=str(REPO_ROOT), capture_output=True, text=True, env=env)
    assert proc.returncode == 0, proc.stderr + proc.stdout
    with open(tmp_path / "res" / "q_result.csv", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh))
    header, data = rows[0], rows[1:]
    # D48-N1 / D48-F F-3: Display_Name is appended after Group_Members.
    assert header[-1] == "Display_Name" and header[-2] == "Group_Members"
    assert header[-3] == "Top_Candidates"
    assert header[0] == "Sample" and header.index("Top_Candidates") == 29
    assert len(data) == 1 and len(data[0]) == len(header)
    r = dict(zip(header, data[0]))
    assert r["Primary_Level"] == "species_group"
    assert r["Group_Members"].split("; ") == [
        "Aspergillus_amstelodami", "Aspergillus_chevalieri",
        "Aspergillus_costiformis", "Aspergillus_montevidensis"]
