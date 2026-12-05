"""Guards the genus calibration curve against silent degeneracy.

The shipped calibration was fitted only on positives. Under leave-one-out every
reference's nearest species lies in its own genus, so every genus point carried
label 1, and isotonic regression on a single-class sample returns the constant
1.0. That curve reports P(correct) = 100% at ANY distance, which:

  * scores ECE = 0.0000 and Brier = 0.0000 — indistinguishable from perfect
    calibration in the report, and in fact the opposite;
  * makes the abstain gate inert at genus level, because the calibrated
    confidence can never fall below tau_abstain.

Genus level is exactly where the gate matters: a wrong genus call means an
organism absent from the database was confidently assigned to one that is in it.

Two defences are tested here:
  1. calibrate now records a NEGATIVE point per query (nearest out-of-genus
     candidate), so the fit has both classes;
  2. a degenerate curve is detected and excluded from the abstain gate, at build
     time AND at read time — the latter so an artifact calibrated before the flag
     existed (the shipped one) is protected without needing recalibration first.
"""
from __future__ import annotations

import warnings
from typing import Dict, List, Tuple

import pytest


def _artifact(engine, points: List[Tuple[str, str, float, int]]) -> Dict:
    return engine._build_calibration_artifact(points, k_used=9, n_min=50, cv_folds=5)


def _all_positive(n: int = 60) -> List[Tuple[str, str, float, int]]:
    return [("genus", "Candida", 0.001 * i, 1) for i in range(n)]


def _two_class(n: int = 60) -> List[Tuple[str, str, float, int]]:
    pts = [("genus", "Candida", 0.001 * i, 1) for i in range(n)]
    pts += [("genus", "Candida", 0.30 + 0.001 * i, 0) for i in range(n)]
    return pts


# ── 1. the fit itself ────────────────────────────────────────────────────────

def test_single_class_evidence_is_flagged_degenerate(engine) -> None:
    with pytest.warns(UserWarning, match="degenerate"):
        art = _artifact(engine, _all_positive())
    lv = art["levels"]["genus"]
    assert lv.get("degenerate"), "all-positive evidence produced an unflagged curve"
    assert "single-class" in lv["degenerate"]
    assert len({round(y, 9) for y in lv["y"]}) == 1, "sanity: the fit is constant"


def test_degenerate_curve_still_scores_a_perfect_ece(engine) -> None:
    """Documents WHY the flag is needed: the metrics alone cannot reveal this."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        art = _artifact(engine, _all_positive())
    m = art["metrics"]["genus"]
    assert m["ece_cv"] == pytest.approx(0.0), (
        "if a degenerate curve no longer scores ECE=0, re-check this guard's premise")
    assert m["brier_cv"] == pytest.approx(0.0)


def test_two_class_evidence_produces_a_real_curve(engine) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")          # must NOT warn
        art = _artifact(engine, _two_class())
    lv = art["levels"]["genus"]
    assert not lv.get("degenerate")
    assert len({round(y, 9) for y in lv["y"]}) >= 2, "curve did not become informative"
    assert lv["y"][0] > lv["y"][-1], "P(correct) must decrease with distance"


# ── 2. read-time protection ──────────────────────────────────────────────────

def test_degenerate_curve_yields_no_calibrated_confidence(engine) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        art = _artifact(engine, _all_positive())
    thr = {"calibration": art, "default": {"tau_abstain": 0.5}}
    assert engine._calibrated_confidence(thr, "genus", "Candida", 0.05) is None, (
        "a constant curve must report 'not calibrated', not a confident number")


def test_constant_curve_without_the_flag_is_still_rejected(engine) -> None:
    """The shipped artifact predates the flag. Read-time detection must catch it,
    or the fix would require recalibrating before it protects anyone."""
    legacy = {"levels": {"genus": {"x": [0.0, 0.2, 0.5], "y": [1.0, 1.0, 1.0],
                                   "n": 288, "source": "level_pooled"}},
              "per_genus": {}, "metrics": {}}
    thr = {"calibration": legacy, "default": {"tau_abstain": 0.5}}
    assert engine._calibrated_confidence(thr, "genus", None, 0.05) is None


def test_usable_curve_is_unaffected(engine) -> None:
    good = {"levels": {"genus": {"x": [0.0, 0.1, 0.5], "y": [0.99, 0.80, 0.10],
                                 "n": 288, "source": "level_pooled"}},
            "per_genus": {}, "metrics": {}}
    thr = {"calibration": good, "default": {"tau_abstain": 0.5}}
    near = engine._calibrated_confidence(thr, "genus", None, 0.0)
    far = engine._calibrated_confidence(thr, "genus", None, 0.5)
    assert near == pytest.approx(99.0)
    assert far == pytest.approx(10.0)


def test_degenerate_per_genus_curve_falls_back_to_the_pooled_curve(engine) -> None:
    mixed = {
        "levels": {"genus": {"x": [0.0, 0.5], "y": [0.9, 0.2], "n": 288}},
        "per_genus": {"genus:Candida": {"x": [0.0, 0.5], "y": [1.0, 1.0], "n": 73,
                                        "degenerate": "single-class evidence"}},
        "metrics": {},
    }
    thr = {"calibration": mixed, "default": {"tau_abstain": 0.5}}
    assert engine._calibrated_confidence(thr, "genus", "Candida", 0.0) == pytest.approx(90.0)


# ── 3. the abstain gate must not be driven by a dead curve ───────────────────

def test_abstain_gate_skips_a_level_with_no_usable_curve(engine) -> None:
    """cal=None means 'unknown', not 'certain'. The gate must neither demote on it
    nor treat it as passing."""
    cal = {"species": 20.0, "complex": None, "genus": None}
    eligible = {"species": True, "complex": False, "genus": True}
    assert engine._abstain_downgrade("species", cal, eligible, 0.5) == "unknown", (
        "a level whose curve is unusable must not silently rescue a failing call")


def test_abstain_gate_uses_a_real_genus_curve_when_present(engine) -> None:
    cal = {"species": 20.0, "complex": None, "genus": 88.0}
    eligible = {"species": True, "complex": False, "genus": True}
    assert engine._abstain_downgrade("species", cal, eligible, 0.5) == "genus"


# ── 4. the calibrate step actually collects negatives ────────────────────────

def test_calibrate_records_out_of_genus_negatives(engine) -> None:
    """Static guard on the source: the LOO loop must append a label-0 genus point
    for the nearest out-of-genus candidate. Re-running calibrate here would cost
    minutes, so this pins the mechanism rather than the output."""
    import inspect
    src = inspect.getsource(engine.cmd_calibrate)
    assert 'calib_points.append(("genus", _other[1], _other[2], 0))' in src, (
        "the genus negative point is gone — the curve will collapse to a constant "
        "again at the next calibration")


# ── 5. a curve can be non-constant and still uninformative ───────────────────
#
# genus:Candida in the recalibrated artifact was fitted on 73 correct and 4
# incorrect, with all four negatives beyond d = 0.83. It has two distinct y
# values, so a naive "is it constant?" check passes it — yet it returns
# P = 1.0 across the entire range in which a decision is ever made, and it
# OVERRIDES the pooled curve because per-genus curves take precedence.

def _thin_negative_curve() -> Dict:
    """Two distinct y values, but the drop is far outside the decision range."""
    return {"x": [0.0, 0.05, 0.10, 0.83, 0.90], "y": [1.0, 1.0, 1.0, 0.0, 0.0],
            "n": 77, "n_correct": 73, "n_incorrect": 4}


def test_curve_flat_across_the_decision_range_is_rejected(engine) -> None:
    assert not engine._curve_is_usable(_thin_negative_curve()), (
        "a curve that only varies beyond ABSOLUTE_GENUS_MAX cannot inform any "
        "decision the abstain gate makes, yet it has 2 distinct y values")


def test_thin_class_support_is_flagged_at_build_time(engine) -> None:
    pts = [("genus", "Candida", 0.001 * i, 1) for i in range(73)]
    pts += [("genus", "Candida", 0.83 + 0.01 * i, 0) for i in range(4)]
    with pytest.warns(UserWarning, match="degenerate"):
        art = _artifact(engine, pts)
    lv = art["levels"]["genus"]
    assert lv.get("degenerate"), "4 negatives should not support a curve"
    assert "insufficient class support" in lv["degenerate"]
    assert lv["n_correct"] == 73 and lv["n_incorrect"] == 4


def test_thin_per_genus_curve_falls_back_to_a_usable_pooled_curve(engine) -> None:
    """The behaviour that matters: the pooled curve's verdict must win when the
    per-genus curve is uninformative, instead of the per-genus 100%."""
    art = {
        "levels": {"genus": {"x": [0.0, 0.0597, 0.5], "y": [1.0, 0.375, 0.0],
                             "n": 393, "n_correct": 288, "n_incorrect": 105}},
        "per_genus": {"genus:Candida": _thin_negative_curve()},
        "metrics": {},
    }
    thr = {"calibration": art, "default": {"tau_abstain": 0.5}}
    got = engine._calibrated_confidence(thr, "genus", "Candida", 0.0852)
    # Compare against the pooled curve's own interpolated value rather than the
    # step value: _calib_predict interpolates between knots, so the answer at
    # 0.0852 sits between 0.375 and 0.0, not exactly on the step.
    # _calibrated_confidence rounds to 2 dp, so compare at that resolution.
    expected = engine._calib_predict(art["levels"]["genus"], 0.0852) * 100.0
    assert got == pytest.approx(expected, abs=0.01), (
        f"expected the pooled curve's {expected:.2f}%, got {got} — the thin "
        "per-genus curve still wins")
    assert got < 50.0, (
        "the fallback must land below tau_abstain here, or the demotion this "
        "whole fix exists to enable will not fire")


def test_adequate_class_support_is_accepted(engine) -> None:
    """Cryptococcus (56 correct / 40 incorrect, dropping at 0.0597) must survive."""
    good = {"x": [0.0, 0.0597, 0.108, 0.43], "y": [1.0, 0.143, 0.071, 0.0],
            "n": 96, "n_correct": 56, "n_incorrect": 40}
    assert engine._curve_is_usable(good)
