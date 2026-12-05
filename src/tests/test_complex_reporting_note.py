"""Guards two additive complex-support features (report-only session
2026-08-22, engine_completion_roadmap Phase 2.1/2.2):

1. An optional `complex_reporting_note` column in the reporting map is read
   by build_metadata and surfaced on run_query's response (species-level and
   a top-level convenience mirror), so curated clinical notes actually reach
   the user instead of sitting unread in metadata.csv (the exact gap D13
   found: "metadata.csv KHONG duoc code nao doc").
2. When the species call is CRYPTIC (runner-up too close to separate) AND
   the species has no curated complex to fall back on, run_query attaches
   `ambiguous_candidates` -- the tied species names -- instead of the caller
   only ever seeing a bare genus call with no hint which species were tied.

Both are purely additive: they must not change any existing field a golden
call already pins (verified against the real shipped fixtures, not just
synthetic ones).
"""
from __future__ import annotations

from typing import Dict, List

import pytest


def _row(accession: str, binomial: str, genus: str, complex_: str = "",
         strain: str = "", note: str = "") -> dict:
    return {
        "accession": accession, "binomial": binomial, "genus": genus,
        "complex": complex_, "strain": strain, "complex_reporting_note": note,
    }


def test_build_metadata_reads_optional_note_column(engine) -> None:
    ref_db = {"ACC1": "ACGT", "ACC2": "ACGT"}
    rows = [
        _row("ACC1", "Testus alpha", "Testus", "Testus_alpha_cpx",
             note="ITS does not resolve this complex; confirm with BenA."),
        _row("ACC2", "Testus beta", "Testus"),
    ]
    meta = engine.build_metadata(ref_db, rows)
    assert meta["ACC1"]["complex_reporting_note"] == (
        "ITS does not resolve this complex; confirm with BenA.")
    assert meta["ACC2"]["complex_reporting_note"] is None


def test_build_metadata_without_note_column_at_all(engine) -> None:
    """Every reporting map shipped today lacks this column entirely -- the
    dict.get(..., "") default must make that the same as an empty note, not
    a KeyError."""
    ref_db = {"ACC1": "ACGT"}
    rows = [{
        "accession": "ACC1", "binomial": "Testus gamma", "genus": "Testus",
        "complex": "", "strain": "",
    }]
    meta = engine.build_metadata(ref_db, rows)
    assert meta["ACC1"]["complex_reporting_note"] is None


def _result(species: str, genus: str, complex_name, d_min: float,
            note=None) -> dict:
    return {
        "species_key": species, "genus": genus, "complex_name": complex_name,
        "d_min": d_min, "d_list": [d_min], "n_reps": 1,
        "best_sid": f"{species}|ref", "complex_reporting_note": note,
    }


def _thresholds() -> Dict[str, dict]:
    return {
        "default": {
            "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
            "tau_species_low": 0.015, "tau_species_high": 0.026,
        }
    }


def test_species_level_surfaces_the_note_of_the_best_hit(engine) -> None:
    results: List[dict] = [
        _result("Testus_alpha", "Testus", "Testus_alpha_cpx", 0.005,
                note="see monograph X"),
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert out["complex_reporting_note"] == "see monograph X"


def test_species_level_note_is_none_when_absent(engine) -> None:
    results = [_result("Testus_alpha", "Testus", None, 0.005)]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert out["complex_reporting_note"] is None


def test_ambiguous_candidates_attached_when_cryptic_and_no_complex(engine) -> None:
    """Two species tied inside the barcoding gap (delta < hi-lo), neither in
    a curated complex -- this used to fall straight through to a bare genus
    call with no hint which species were tied."""
    results = [
        _result("Testus_alpha", "Testus", None, 0.010),
        _result("Testus_beta", "Testus", None, 0.011),  # delta=0.001 < gap(0.011)
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert "CRYPTIC" in out["reason"]
    assert out.get("complex_name") is None
    names = {c["species"] for c in out.get("ambiguous_candidates", [])}
    assert names == {"Testus_alpha", "Testus_beta"}


def test_ambiguous_candidates_absent_when_complex_available(engine) -> None:
    """The existing CRYPTIC_SPECIES_COMPLEX path (Rule 2 in run_query) already
    has a coarser fallback -- the additive candidates list is for the gap
    that path does NOT cover, so it must not fire here too."""
    results = [
        _result("Testus_alpha", "Testus", "Testus_alpha_cpx", 0.010,
                note="known cryptic pair"),
        _result("Testus_beta", "Testus", "Testus_alpha_cpx", 0.011),
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert "CRYPTIC" in out["reason"]
    assert "ambiguous_candidates" not in out


def test_ambiguous_candidates_absent_when_not_cryptic(engine) -> None:
    results = [
        _result("Testus_alpha", "Testus", None, 0.005),
        _result("Testus_beta", "Testus", None, 0.025),  # well separated
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert "CRYPTIC" not in out["reason"]
    assert "ambiguous_candidates" not in out


def test_run_query_mirrors_note_and_candidates_at_top_level(
        engine, kmer_index, ref_db, metadata, thresholds, reporting_rows,
        find_ref) -> None:
    """End-to-end smoke test against the real shipped fixtures: the new
    top-level fields must exist (possibly None/empty) on a real call and must
    not break a normal self-hit identification."""
    # Phase 0.1's 3090-record release DB carries 5 C. albicans records (the
    # 288-record demo DB had exactly 1) — pin to the type strain so the
    # substring match stays unambiguous regardless of DB size.
    header, seq = find_ref("NR_125332.1|Candida_albicans|")
    out = engine.run_query("smoke_query", seq, kmer_index, ref_db, metadata,
                           thresholds, reporting_rows, top_k=50, reps=3)
    assert out["status"] == "success"
    assert "complex_reporting_note" in out
    assert "ambiguous_candidates" in out
    # A clean self-hit (K2P=0 against its own type strain) is not ambiguous,
    # whether the decision lands at species or complex level (C. albicans is
    # itself a complex member in the shipped set).
    assert out["primary_level"] in ("species", "complex")
    assert out["species"]["k2p"] == pytest.approx(0.0, abs=1e-6)
    assert out["ambiguous_candidates"] in (None, [])
