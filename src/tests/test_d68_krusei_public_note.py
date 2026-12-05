"""D68-3 (signed 2026-10-06): the C. krusei group carries its clinical warning on every public surface.

Every Pichia kudriavzevii LOO call of v1.2 is the ITS species group "Pichia kudriavzevii/Suhomyces xylopsoci"
(D67-2); its Complex_Note was empty, so neither "Candida krusei" nor the intrinsic fluconazole resistance reached
the user. Both members now carry the signed public note; the group shows it once (deduplicated)."""
from __future__ import annotations

import csv
import json
import os
import subprocess
import sys

import pytest

from golden_cases import REPO_ROOT

NOTE = ("Pichia kudriavzevii (syn. Candida krusei) is intrinsically resistant to fluconazole. ITS does not reliably "
        "separate it from Suhomyces xylopsoci in this database; confirm clinical isolates with MALDI-TOF MS.")
GROUP = "Pichia kudriavzevii/Suhomyces xylopsoci"
DATA = REPO_ROOT / "data"


def _query():
    seq, take = [], False
    for line in (DATA / "ref.fasta").read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            take = line[1:].startswith("MW284497.1|")
        elif take:
            seq.append(line.strip())
    return "".join(seq)


def test_both_group_members_carry_the_signed_note():
    with open(DATA / "public_notes.csv", encoding="utf-8", newline="") as fh:
        notes = {r["binomial"]: r["public_note"] for r in csv.DictReader(fh)}
    assert notes.get("Pichia_kudriavzevii") == NOTE
    assert notes.get("Suhomyces_xylopsoci") == NOTE


def test_cli_csv_and_jsonl_show_the_warning_once(tmp_path):
    q = tmp_path / "krusei.fasta"
    q.write_text(">MW284497.1|Pichia_kudriavzevii|CBS_5147 (T)\n" + _query() + "\n", encoding="utf-8")
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)
    proc = subprocess.run([sys.executable, "barcodeid_engine.py", "identify", str(q), "--output-dir", str(tmp_path / "r"),
                           "--jsonl"], cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", env=env)
    assert proc.returncode == 0, proc.stderr[-2000:]
    with open(tmp_path / "r" / "krusei_result.csv", encoding="utf-8-sig", newline="") as fh:
        row = next(csv.DictReader(fh))
    assert (row["Primary_Level"], row["Primary_ID"], row["Display_Name"]) == ("species_group", GROUP, GROUP)
    assert row["Complex_Note"] == NOTE
    rec = json.loads((tmp_path / "r" / "krusei_result.jsonl").read_text(encoding="utf-8").splitlines()[0])
    assert rec["complex_note"] == NOTE and rec["species_group"]["note"] == NOTE


def test_app_downloads_and_card_data_show_the_warning():
    pytest.importorskip("streamlit")
    os.environ.pop("ITS_DECISION_RULE", None)
    import app  # noqa: PLC0415
    df = app._identify([("krusei", _query())], str(DATA / "ref_k11_index.barcodeid.npz"), str(DATA / "ref_thresholds.json"),
                       str(DATA / "ref_reporting_map.csv"), 50, 64)
    row = df.iloc[0]
    assert row["Identification"] == GROUP and row["ComplexNote"] == NOTE
    assert json.loads(row["SpeciesGroup"])["note"] == NOTE
    assert "Candida krusei" in row["ComplexNote"] and "fluconazole" in row["ComplexNote"]
