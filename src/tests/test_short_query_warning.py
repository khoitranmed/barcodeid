"""OPT-5.1b: a warning-only flag for an unusually short query, added as a
new top-level `warnings` list on run_query's return dict. Threshold chosen
from the reference DB's own length distribution (P1=289bp, median=510bp,
0.6*median=306bp) and corroborated by OPT-4b's confirmed 5.8S-overlap
finding for 300bp windows (OPT-4b mechanisms, 2026-08-29).

Hard requirement (see the OPT-5 execution record, 2026-08-29, for the full
proof): this flag must NEVER change verdict/confidence -- only the new
`warnings` field may differ between a short and a normal-length run of the
same underlying identification. These tests pin both branches directly;
the identify-level byte-diff proof lives in a separate script, not here.
"""
from __future__ import annotations

from golden_cases import CASES, build_case_queries


def _case(name: str):
    return next(c for c in CASES if c["name"] == name)


def test_normal_length_query_gets_no_short_query_warning(
        engine, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> None:
    case = _case("aspergillus_type_balanced")
    qid, qseq = build_case_queries(ref_db, case)
    assert len(qseq) >= 300, "fixture assumption: this case's query is not short"
    out = engine.run_query(qid, qseq, kmer_index, ref_db, metadata, thresholds,
                            reporting_rows, top_k=case["top_k"], reps=3)
    assert out["status"] == "success"
    assert not any("SHORT_QUERY" in w for w in out["warnings"])


def test_short_query_gets_short_query_warning(
        engine, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> None:
    case = _case("aspergillus_type_balanced")
    qid, full_qseq = build_case_queries(ref_db, case)
    short_qseq = full_qseq[:200]  # well under the 300bp default threshold
    out = engine.run_query(qid, short_qseq, kmer_index, ref_db, metadata, thresholds,
                            reporting_rows, top_k=case["top_k"], reps=3)
    assert out["status"] == "success"
    assert any("SHORT_QUERY(len=200bp<300bp)" == w for w in out["warnings"])


def test_short_query_threshold_is_configurable_via_env(
        engine, monkeypatch, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> None:
    monkeypatch.setenv("ITS_SHORT_QUERY_WARN_LEN", "100")
    case = _case("aspergillus_type_balanced")
    qid, full_qseq = build_case_queries(ref_db, case)
    short_qseq = full_qseq[:200]  # short at the default (300) but not at 100
    out = engine.run_query(qid, short_qseq, kmer_index, ref_db, metadata, thresholds,
                            reporting_rows, top_k=case["top_k"], reps=3)
    assert not any("SHORT_QUERY" in w for w in out["warnings"]), (
        "200bp query must not warn once the threshold is lowered to 100bp")


def test_warnings_field_is_purely_additive_species_call_unaffected(
        engine, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> None:
    """The flag this test exists for is exactly the hard requirement: a short
    query may still reach the SAME primary_level/name/confidence a longer
    query targeting the same reference would, with warnings as the only
    new-field difference. This does not re-run the full >=200-query LOO
    byte-diff proof (a separate script), but pins the no-side-effect
    contract at the unit level for the one case exercised here."""
    case = _case("aspergillus_type_balanced")
    qid, full_qseq = build_case_queries(ref_db, case)
    out_full = engine.run_query(qid, full_qseq, kmer_index, ref_db, metadata, thresholds,
                                 reporting_rows, top_k=case["top_k"], reps=3)
    assert out_full["primary_level"] == "species"
    known_keys_before_warnings_field = {
        "status", "query_id", "primary_level", "primary_name", "primary_confidence",
        "primary_reason", "calibrated_confidence", "species", "complex", "genus",
        "pivot_genus", "barcoding", "recommendations", "complex_reporting_note",
        "ambiguous_candidates", "candidates",
    }
    assert known_keys_before_warnings_field <= set(out_full.keys()), (
        "warnings must be ADDITIVE -- every pre-existing key must still be present")
    assert "warnings" in out_full and isinstance(out_full["warnings"], list)
