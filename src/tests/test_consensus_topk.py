"""OPT-2.2: the consensus-top-k gate in `_evaluate_species_level`
(OPT-2 consensus-top-k analysis, 2026-08-28).

Generalizes the existing single-runner-up cryptic-gap test to a whole
neighborhood: when >=2 OTHER distinct species (not just the one runner-up)
sit within delta_min of the winning d1, the call is not "identified"
species alone dominating a clear neighborhood -- cap confidence the same
way the existing cryptic test does, but WITHOUT ever changing which
species is reported.

Feature-flagged via ITS_CONSENSUS_TOPK (env, default "0" = off). Every
test here restores the environment afterward via monkeypatch, so no test
leaks its flag setting into another.
"""
from __future__ import annotations

from typing import Dict, List


def _result(species: str, genus: str, d_min: float) -> dict:
    return {
        "species_key": species, "genus": genus, "complex_name": None,
        "d_min": d_min, "d_list": [d_min], "n_reps": 1,
        "best_sid": f"{species}|ref", "complex_reporting_note": None,
    }


def _thresholds() -> Dict[str, dict]:
    # tau_species_low=0.015, tau_species_high=0.026 -> hi-lo=0.011,
    # gap_floor default 0.002 < 0.011, so delta_min=0.011 for every case
    # below (chosen so the arithmetic is easy to verify by hand).
    return {
        "default": {
            "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
            "tau_species_low": 0.015, "tau_species_high": 0.026,
        }
    }


def test_flag_off_by_default_no_consensus_warning_even_with_many_rivals(engine) -> None:
    """3 distinct species all within delta_min of d1 -- if the flag were on
    this would trigger CONSENSUS, but with it unset (default) the new code
    path must be completely unreachable."""
    results = [
        _result("Testus_alpha", "Testus", 0.005),
        _result("Testus_beta", "Testus", 0.006),   # delta=0.001 < 0.011
        _result("Testus_gamma", "Testus", 0.007),  # delta=0.002 < 0.011
        _result("Testus_delta", "Testus", 0.008),  # delta=0.003 < 0.011
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert out["identified"] == "Testus_alpha"
    assert not any("CONSENSUS" in w for w in out.get("warnings", []))
    # Only the pre-existing single-runner-up cryptic test fires: base_conf
    # capped to 0.60, sep_factor=min(1, 0.001/0.011)=0.0909..., status stays
    # "identified" (cryptic alone never touches status -- only OPT-2's
    # consensus gate does, and it must be unreachable here).
    assert out["status"] == "identified"
    assert out["confidence_score"] == round(0.60 * (0.6 + 0.4 * (0.001 / 0.011)) * 100, 2)


def test_flag_on_two_rivals_triggers_consensus_but_keeps_identified_species(
        engine, monkeypatch) -> None:
    monkeypatch.setenv("ITS_CONSENSUS_TOPK", "10")
    results = [
        _result("Testus_alpha", "Testus", 0.005),
        _result("Testus_beta", "Testus", 0.006),
        _result("Testus_gamma", "Testus", 0.007),
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert out["identified"] == "Testus_alpha", (
        "consensus gate must never change which species is reported")
    assert any("CONSENSUS(n_rivals=2)" in w for w in out["warnings"])
    assert out["status"] == "uncertain", (
        "consensus violation must demote status, not just cap confidence")
    assert out["confidence_score"] == round(0.60 * (0.6 + 0.4 * (0.001 / 0.011)) * 100, 2)


def test_flag_on_only_one_rival_does_not_add_consensus_on_top_of_cryptic(
        engine, monkeypatch) -> None:
    """Only 1 competitor exists at all (2 results total) -- the pre-existing
    cryptic test may still fire (delta<delta_min), but there cannot be >=2
    rivals with only one candidate in the window, so CONSENSUS must not
    additionally appear."""
    monkeypatch.setenv("ITS_CONSENSUS_TOPK", "10")
    results = [
        _result("Testus_alpha", "Testus", 0.005),
        _result("Testus_beta", "Testus", 0.006),
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert not any("CONSENSUS" in w for w in out["warnings"])


def test_flag_on_window_bounds_rivals_considered(engine, monkeypatch) -> None:
    """ITS_CONSENSUS_TOPK=2 -> window is results[1:2], i.e. only ONE rival
    slot even though a 3rd close species exists further down the list --
    consensus must NOT trigger (need >=2 within the bounded window)."""
    monkeypatch.setenv("ITS_CONSENSUS_TOPK", "2")
    results = [
        _result("Testus_alpha", "Testus", 0.005),
        _result("Testus_beta", "Testus", 0.006),
        _result("Testus_gamma", "Testus", 0.007),
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert not any("CONSENSUS" in w for w in out["warnings"])


def test_flag_on_no_effect_when_rivals_outside_delta_min(engine, monkeypatch) -> None:
    """2 other species exist but both are far outside delta_min (0.011) --
    a clean, undisputed win must stay clean even with the flag on."""
    monkeypatch.setenv("ITS_CONSENSUS_TOPK", "10")
    results = [
        _result("Testus_alpha", "Testus", 0.005),
        _result("Testus_beta", "Testus", 0.100),
        _result("Testus_gamma", "Testus", 0.150),
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert not any("CONSENSUS" in w for w in out["warnings"])
    assert out["confidence_score"] == round(0.95 * 100, 2)


def test_flag_value_zero_is_equivalent_to_unset(engine, monkeypatch) -> None:
    monkeypatch.setenv("ITS_CONSENSUS_TOPK", "0")
    results = [
        _result("Testus_alpha", "Testus", 0.005),
        _result("Testus_beta", "Testus", 0.006),
        _result("Testus_gamma", "Testus", 0.007),
    ]
    out = engine._evaluate_species_level(results, _thresholds(), "Testus")
    assert not any("CONSENSUS" in w for w in out["warnings"])
