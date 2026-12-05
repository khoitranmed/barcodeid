"""TDD for per-accession length-cap exceptions at the build-database QC gate.

Context: MAX_SEQUENCE_LENGTH=1500 is a fail-closed QC gate (barcodeid_engine.py:52,
1420) with no other engine dependency (confirmed: only 2 call sites, both in
check_sequence_quality; see the max-sequence-length role analysis, 2026-08-20).
Prototheca wickerhamii has a documented, literature-confirmed characteristic
long ITS (Hirose et al. 2013) that genuinely exceeds 1500bp even after
trimming SSU/LSU flanking. A reviewed length-cap exception list lets
specific, reviewed accessions pass the QC gate at their registered length --
every other accession keeps the fail-closed 1500bp cap unconditionally, and a
registered accession whose actual length has drifted from what was reviewed
must fail loud, never silently pass or silently re-register.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import barcodeid_engine as E  # noqa: E402


def _write_exceptions_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["accession", "registered_length", "reason", "evidence_ref", "decision_ref"])
        for r in rows:
            w.writerow(r)


def test_load_length_cap_exceptions(tmp_path) -> None:
    p = tmp_path / "length_cap_exceptions.csv"
    _write_exceptions_csv(p, [["KC412194.1", "2791", "reason", "ref", "decision"]])
    exceptions = E.load_length_cap_exceptions(str(p))
    assert exceptions == {"KC412194.1": 2791}


def test_registered_accession_at_registered_length_passes() -> None:
    seq = "A" * 2791
    passed, issues = E.check_sequence_quality(
        seq, "KC412194.1", is_query=False,
        length_cap_exceptions={"KC412194.1": 2791},
    )
    assert not any("too long" in i.lower() for i in issues)


def test_unregistered_accession_over_cap_still_fails() -> None:
    """The exception list is an allowlist, not a blanket relaxation -- any
    accession NOT in it keeps the fail-closed 1500bp cap."""
    seq = "A" * 2791
    passed, issues = E.check_sequence_quality(
        seq, "SOME_OTHER_ACCESSION.1", is_query=False,
        length_cap_exceptions={"KC412194.1": 2791},
    )
    assert any("too long" in i.lower() for i in issues)
    assert not passed


def test_registered_accession_whose_actual_length_drifted_fails_loud() -> None:
    """A registered accession whose real sequence no longer matches the
    length reviewed at registration time must fail loud -- silently passing
    would let an edited/re-fetched sequence sail through under someone
    else's review, and silently re-registering would erase the audit trail."""
    seq = "A" * 2800  # registered as 2791, but actually 2800
    passed, issues = E.check_sequence_quality(
        seq, "KC412194.1", is_query=False,
        length_cap_exceptions={"KC412194.1": 2791},
    )
    assert not passed
    assert any("length cap exception" in i.lower() and "2791" in i and "2800" in i for i in issues)


def test_check_ref_quality_wires_exceptions_through(tmp_path) -> None:
    fasta = tmp_path / "ref.fasta"
    seq = "ACGT" * 700  # 2800bp, over the 1500bp cap
    fasta.write_text(f">KC412194.1|Prototheca_wickerhamii|IFM_56379\n{seq}\n", encoding="utf-8")
    passed, results = E.check_ref_quality(str(fasta), length_cap_exceptions={"KC412194.1": len(seq)})
    assert passed, results["priority1_issues"]
