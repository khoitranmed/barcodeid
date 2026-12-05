"""Pins run_query's end-to-end calls against a checked-in golden file.

run_query fans a query out across retrieval, alignment, K2P, three level
evaluators, the decision cascade and an abstain gate. Any of those can
change a call without raising an error — the tool still answers, just
differently. This is the net under all of it.

This file pins the DEFAULT rule (hybrid since v1.0-rc9, T1: species → complex →
species_group → genus → unknown, on `ref_thresholds.json`); `test_golden_rc6.py`
pins the pre-rc9 cascade. The cases deliberately span species / complex /
species_group / unknown and several decision paths, so a change that only breaks
the harder paths cannot hide behind easy self-hits. If a call here changes on
purpose, run `python tests/make_golden.py` and review the diff as part of the
change (the 16-case rc6→hybrid diff is tabled in
the rc9 engine-default record, 2026-09-11).
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

import pytest

from golden_cases import CASES, GOLDEN_FIELDS_HYBRID, build_case_queries, golden_record

#: The default-rule golden (hybrid since v1.0-rc9, T1). The pre-rc9 cascade is
#: pinned separately by test_golden_rc6.py against golden_calls_rc6.json.
GOLDEN_PATH = Path(__file__).resolve().parent / "golden_calls.json"

# Distances are float sums over an alignment; pin them tightly but not exactly,
# so a BLAS/numpy build difference does not fail the suite for no reason.
_K2P_TOL = 1e-6


@pytest.fixture(scope="module")
def golden() -> Dict[str, Any]:
    with open(GOLDEN_PATH, "r", encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def calls(engine, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> Dict[str, Any]:
    """Run every case once; the golden assertions below read from this."""
    out = {}
    for case in CASES:
        qid, qseq = build_case_queries(ref_db, case)
        out[case["name"]] = engine.run_query(
            qid, qseq, kmer_index, ref_db, metadata, thresholds, reporting_rows,
            top_k=case["top_k"], reps=3)
    return out


@pytest.mark.parametrize("case_name", [c["name"] for c in CASES])
def test_call_matches_golden(calls, golden, case_name: str) -> None:
    assert case_name in golden, (
        f"no golden entry for {case_name!r} — run `python tests/make_golden.py`")
    out, want = calls[case_name], golden[case_name]

    assert out["status"] == "success", out.get("message")
    got = golden_record(out, GOLDEN_FIELDS_HYBRID)
    assert set(got) == set(want), f"{case_name}: golden fields drifted; regenerate"
    for field in got:
        if field in ("primary_confidence", "nearest_k2p"):
            continue
        assert got[field] == want[field], (
            f"{case_name}: {field} changed {want[field]!r} -> {got[field]!r}")
    assert got["primary_confidence"] == pytest.approx(want["primary_confidence"], abs=1e-4)
    assert got["nearest_k2p"] == pytest.approx(want["nearest_k2p"], abs=_K2P_TOL)


def test_golden_covers_more_than_the_happy_path(golden) -> None:
    """Guards the guard: a golden file of nothing but exact self-hits would stay
    green while every non-trivial decision path rotted."""
    levels = {v["primary_level"] for v in golden.values()}
    reasons = {v["primary_reason"] for v in golden.values()}
    # T1: the hybrid cascade has four callable levels below genus/unknown; every
    # one of them must be pinned, including the rc9-only species_group tier.
    assert {"species", "complex", "species_group", "genus", "unknown"} <= levels, \
        f"golden only reaches {levels}"
    assert len(reasons) >= 3, f"golden only exercises {reasons}"
    grouped = [v for v in golden.values() if v["primary_level"] == "species_group"]
    assert grouped and all(len(v["species_group_members"]) > 3 for v in grouped), \
        "at least one species_group case must exercise the '(ITS group, n=k)' naming"
    assert any(v["complex_reporting_note"] for v in golden.values()), \
        "no golden case pins a complex_reporting_note"


def test_marneffei_note_carries_the_second_marker_warning(calls, golden) -> None:
    """D62-1: talaromyces_marneffei_note exists to pin the clinical warning (confirm
    T. marneffei with beta-tubulin/CaM). v1.2 lost it once while the golden only
    compared old and new text; pin the warning itself, live and in the golden."""
    for case in ("talaromyces_marneffei_note", "talaromyces_marneffei_type_d20"):
        assert "β-tubulin/CaM" in (calls[case].get("complex_reporting_note") or ""), case
        assert "β-tubulin/CaM" in (golden[case]["complex_reporting_note"] or ""), case


def test_reverse_strand_query_gives_the_same_call(calls) -> None:
    """A Sanger read on the reverse strand is the same specimen. This is the
    invariant that any orientation shortcut in the aligner must preserve."""
    for forward, reverse in (
        ("candida_parapsilosis_type", "candida_parapsilosis_reverse_strand"),
        ("candida_parapsilosis_mut_8pct", "candida_parapsilosis_mut_8pct_reverse"),
    ):
        f, r = calls[forward], calls[reverse]
        assert f["primary_level"] == r["primary_level"]
        assert f["primary_name"] == r["primary_name"]
        assert float(f["barcoding"]["nearest_k2p"]) == pytest.approx(
            float(r["barcoding"]["nearest_k2p"]), abs=_K2P_TOL), (
            f"{forward} and {reverse} disagree — orientation handling is broken")


def test_distance_grows_with_divergence(calls) -> None:
    """Sanity on the K2P axis itself: more mutation must mean more distance."""
    d0 = calls["candida_parapsilosis_type"]["barcoding"]["nearest_k2p"]
    d2 = calls["candida_parapsilosis_mut_2pct"]["barcoding"]["nearest_k2p"]
    d8 = calls["candida_parapsilosis_mut_8pct"]["barcoding"]["nearest_k2p"]
    assert d0 < d2 < d8, f"K2P not monotone in divergence: {d0} {d2} {d8}"


def test_out_of_distribution_query_is_not_given_a_species(calls) -> None:
    """A random sequence must never come back as a confident species call."""
    ood = calls["synthetic_ood"]
    assert ood["primary_level"] == "unknown"
    assert ood["primary_name"] is None
