"""Guards B2.2 (roadmap 5.1.2): the complex/genus "relaxed"/"probable" band
multipliers (previously hardcoded 1.3 and 1.2) are now configurable via
thresholds["default"], falling back to those same values when absent.
"""
from __future__ import annotations


def _cx_result(d_min: float) -> dict:
    return {"species_key": "Testus_alpha", "genus": "Testus",
            "complex_name": "Testus_cpx", "d_min": d_min, "d_list": [d_min],
            "n_reps": 1, "best_sid": "Testus_alpha|ref",
            "complex_reporting_note": None}


def test_complex_relaxed_multiplier_defaults_to_1_3_when_key_absent(engine) -> None:
    thresholds = {"default": {"tau_complex": 0.05}}
    # cx_tau=0.05, relaxed=0.05*1.3=0.065 -- 0.06 falls in the relaxed band.
    out = engine._evaluate_complex_level([_cx_result(0.06)], thresholds, "Testus")
    assert out["status"] == "identified_relaxed"


def test_complex_relaxed_multiplier_honors_configured_key(engine) -> None:
    thresholds = {"default": {"tau_complex": 0.05, "complex_relaxed_multiplier": 1.0}}
    # relaxed=0.05*1.0=0.05 -- the same 0.06 no longer qualifies.
    out = engine._evaluate_complex_level([_cx_result(0.06)], thresholds, "Testus")
    assert out["status"] == "uncertain"


def _gn_result(d_min: float, genus: str = "Testus") -> dict:
    return {"species_key": f"{genus}_x", "genus": genus, "complex_name": None,
            "d_min": d_min, "d_list": [d_min], "n_reps": 1,
            "best_sid": f"{genus}_x|ref", "complex_reporting_note": None}


def test_genus_probable_multiplier_defaults_to_1_2_when_key_absent(engine) -> None:
    thresholds = {"default": {"tau_out_reject": 0.08}}
    # tau_out=0.08, probable ceiling=0.08*1.2=0.096 -- 0.09 falls in "probable".
    out = engine._evaluate_genus_level([_gn_result(0.09)], "Testus", thresholds)
    assert out["status"] == "probable"


def test_genus_probable_multiplier_honors_configured_key(engine) -> None:
    thresholds = {"default": {"tau_out_reject": 0.08, "genus_probable_multiplier": 1.0}}
    # probable ceiling=0.08*1.0=0.08 -- the same 0.09 no longer qualifies.
    out = engine._evaluate_genus_level([_gn_result(0.09)], "Testus", thresholds)
    assert out["status"] == "uncertain"
