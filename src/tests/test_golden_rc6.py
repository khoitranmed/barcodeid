"""Pins the pre-rc9 cascade (`ITS_DECISION_RULE=rc6`) against golden_calls_rc6.json.

Since v1.0-rc9 (T1) the default decision rule is hybrid and `golden_calls.json`
describes it. The rc6 cascade is still shipped -- same code, selected by name,
reading `ref_thresholds_quantile.json` -- and this file is what keeps it honest:
golden_calls_rc6.json started as the pre-rc9 golden_calls.json, byte for byte
(sha256 96357845…), covering exactly RC6_CASES with the original eight fields. It is
regenerated only by a signed decision with a per-case diff table (first:
D48-E3/E-2); if the rc6 path drifts, this fails.

The rule is set for this module only and the database is loaded again under it
(the session fixtures hold the default-rule load), so the suite pins both
cascades in one run regardless of the shell environment.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any, Dict

import pytest

from golden_cases import (
    CASES, GOLDEN_FIELDS_RC6, RC6_CASES, build_case_queries, golden_record, load_db,
)
from barcodeid.config import DECISION_RULE_ENV, DECISION_RULE_RC6
from barcodeid.evaluate import LEVEL_SPECIES_GROUP

GOLDEN_RC6_PATH = Path(__file__).resolve().parent / "golden_calls_rc6.json"
#: sha256 of golden_calls_rc6.json. Was the pre-T1 golden_calls.json (HEAD 7502cc4,
#: 96357845…); D48-E3/E-2 regenerated synthetic_ood (D48-F F-1); D62-3/D62-5 (S3b, DB v1.2)
#: regenerated aspergillus_costiformis_cryptic_genus genus -> Aspergillus_chevalieri_cpx
#: (S3b golden diff table, v1.2; previous 00fb3d5a…).
GOLDEN_RC6_SHA256 = "113305458cd228fac01d3fc9513c52207ef8ccefd44c3207046898ade567b82c"
_K2P_TOL = 1e-6


@pytest.fixture(scope="module")
def rc6_env():
    """ITS_DECISION_RULE=rc6 for every test in this module, restored afterwards."""
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv(DECISION_RULE_ENV, DECISION_RULE_RC6)
        yield


@pytest.fixture(scope="module")
def golden_rc6() -> Dict[str, Any]:
    with open(GOLDEN_RC6_PATH, "r", encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def rc6_calls(rc6_env, engine) -> Dict[str, Any]:
    """Load the DB under rc6 (=> ref_thresholds_quantile.json) and run RC6_CASES."""
    assert os.environ.get(DECISION_RULE_ENV) == DECISION_RULE_RC6
    ki, ref_db, meta, thr, rows = load_db()
    assert "method" not in thr, "rc6 must read the quantile file, not the nn file"
    out = {}
    for case in RC6_CASES:
        qid, qseq = build_case_queries(ref_db, case)
        out[case["name"]] = engine.run_query(
            qid, qseq, ki, ref_db, meta, thr, rows, top_k=case["top_k"], reps=3)
    return out


def test_rc6_golden_is_the_pre_rc9_golden_byte_for_byte() -> None:
    assert hashlib.sha256(GOLDEN_RC6_PATH.read_bytes()).hexdigest() == GOLDEN_RC6_SHA256, (
        "golden_calls_rc6.json changed; it is regenerated only by a signed decision "
        "with a per-case diff table")


def test_rc6_golden_covers_exactly_the_rc6_cases_and_no_hybrid_level(golden_rc6) -> None:
    assert list(golden_rc6) == [c["name"] for c in RC6_CASES]
    assert len(RC6_CASES) == 16 and len(CASES) > len(RC6_CASES)
    assert all(tuple(v) == GOLDEN_FIELDS_RC6 for v in golden_rc6.values())
    assert LEVEL_SPECIES_GROUP not in {v["primary_level"] for v in golden_rc6.values()}
    assert not any(v["primary_reason"].startswith("HYBRID_") for v in golden_rc6.values())


@pytest.mark.parametrize("case_name", [c["name"] for c in RC6_CASES])
def test_rc6_call_matches_golden(rc6_calls, golden_rc6, case_name: str) -> None:
    out, want = rc6_calls[case_name], golden_rc6[case_name]
    assert out["status"] == "success", out.get("message")
    got = golden_record(out, GOLDEN_FIELDS_RC6)
    for field in got:
        if field in ("primary_confidence", "nearest_k2p"):
            continue
        assert got[field] == want[field], (
            f"{case_name} (rc6): {field} changed {want[field]!r} -> {got[field]!r}")
    assert got["primary_confidence"] == pytest.approx(want["primary_confidence"], abs=1e-4)
    assert got["nearest_k2p"] == pytest.approx(want["nearest_k2p"], abs=_K2P_TOL)
