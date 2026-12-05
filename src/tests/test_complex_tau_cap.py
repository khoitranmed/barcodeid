"""Guards the runtime ceiling on tau_complex.

tau_complex is calibrated as the 5th percentile of between-species distances
inside a complex, floored at the genus tau_interspecies. Nothing in that formula
bounds it from above, so a complex that ITS does not actually resolve produces a
large tau and an almost unconditional acceptance gate. The shipped database
contains such a case:

    complex:Candida_rugosa_cpx    tau_complex = 0.1958

That is above ABSOLUTE_GENUS_MAX (0.12), the distance at which a query is
REJECTED at genus level for being too distant. Without a cap, the same query
could be rejected as "not even this genus" and simultaneously accepted as
"this species complex" — a complex is a subset of a genus and can never be the
looser gate.

The cap is applied at read time in the evaluator, not written back into
models/thresholds.json: the calibrated value must stay visible for audit.
"""
from __future__ import annotations

import math
import warnings
from typing import Dict, List

import pytest


def _result(species: str, genus: str, complex_name: str, d_min: float) -> dict:
    """One entry shaped like run_query builds for the level evaluators."""
    return {
        "species_key": species, "genus": genus, "complex_name": complex_name,
        "d_min": d_min, "d_list": [d_min], "n_reps": 1, "best_sid": f"{species}|ref",
    }


def _thresholds(tau_complex: float) -> Dict[str, dict]:
    return {
        "default": {
            "tau_intraspecies": 0.015, "tau_interspecies": 0.026,
            "tau_species_low": 0.015, "tau_species_high": 0.026,
            "tau_complex": 0.05, "tau_out_reject": 0.08, "tau_ood_reject": 0.08,
        },
        "complex:Test_runaway_cpx": {"tau_complex": tau_complex},
    }


# Above ABSOLUTE_GENUS_MAX; mirrors the shipped Candida_rugosa_cpx value.
_RUNAWAY_TAU = 0.1958


def test_shipped_database_still_contains_an_uncapped_tau(thresholds) -> None:
    """Anchors the guard to reality: if no shipped complex exceeds the ceiling
    any more, this suite is testing a situation that no longer occurs and the
    reason for the cap should be re-examined (not the cap silently dropped)."""
    over = {k: v["tau_complex"] for k, v in thresholds.items()
            if k.startswith("complex:") and "tau_complex" in v
            and v["tau_complex"] > 0.12}
    assert over, (
        "no shipped complex has tau_complex > ABSOLUTE_GENUS_MAX any more — "
        "re-check whether this guard is still describing the real database")


def test_tau_above_ceiling_is_capped_and_warns(engine) -> None:
    with pytest.warns(UserWarning, match="Test_runaway_cpx") as rec:
        capped = engine._cap_tau_complex(_RUNAWAY_TAU, "Test_runaway_cpx")
    assert capped == pytest.approx(engine.ABSOLUTE_GENUS_MAX)
    msg = str(rec[0].message)
    assert f"{_RUNAWAY_TAU:.6f}" in msg, (
        "the warning must name the ORIGINAL value; a capped complex has to be "
        f"auditable from the log alone. Got: {msg}")


def test_tau_below_ceiling_is_untouched_and_silent(engine) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")          # any warning fails the test
        assert engine._cap_tau_complex(0.035, "Candida_albicans_cpx") == 0.035
        assert engine._cap_tau_complex(engine.ABSOLUTE_GENUS_MAX,
                                       "Edge_exactly_at_cap_cpx") == engine.ABSOLUTE_GENUS_MAX


def test_nan_tau_passes_through_without_warning(engine) -> None:
    """A complex with no computable pairs yields nan. It must not be 'capped'
    (nan > x is False anyway) and must not emit a spurious audit warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert math.isnan(engine._cap_tau_complex(float("nan"), "Empty_cpx"))


@pytest.mark.parametrize("d", [0.13, 0.15, 0.19])
def test_evaluator_does_not_accept_beyond_the_ceiling(engine, d: float) -> None:
    """The behavioural guarantee: a query beyond the ceiling but inside the
    runaway tau must NOT come back identified at complex level — in either the
    strict or the RELAXED band.

    0.15 is the case that first exposed the incomplete fix: capping tau_complex
    alone left the relaxed band at 0.12 * 1.3 = 0.156, which still accepted it.
    """
    results: List[dict] = [
        _result("Testus_alpha", "Testus", "Test_runaway_cpx", d),
    ]
    with pytest.warns(UserWarning, match="Test_runaway_cpx"):
        out = engine._evaluate_complex_level(results, _thresholds(_RUNAWAY_TAU),
                                             "Testus")
    assert out["status"] == "uncertain", (
        f"complex accepted at K2P={d} despite exceeding ABSOLUTE_GENUS_MAX "
        f"({engine.ABSOLUTE_GENUS_MAX}); status={out['status']}")
    assert out["threshold_used"] == pytest.approx(engine.ABSOLUTE_GENUS_MAX)


def test_relaxed_band_survives_for_ordinary_complexes(engine) -> None:
    """The relaxed band must still exist where it is safe. A normal complex
    (tau=0.035 -> relaxed 0.0455, both far below the ceiling) keeps it."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = engine._evaluate_complex_level(
            [_result("Testus_alpha", "Testus", "Test_runaway_cpx", 0.040)],
            _thresholds(0.035), "Testus")
    assert out["status"] == "identified_relaxed"
    assert out["threshold_used"] == pytest.approx(0.035 * 1.3)


def test_evaluator_still_accepts_inside_the_ceiling(engine) -> None:
    """The cap must not break the normal path: a genuinely close query against
    the same runaway complex is still identified."""
    results = [_result("Testus_alpha", "Testus", "Test_runaway_cpx", 0.01)]
    with pytest.warns(UserWarning):
        out = engine._evaluate_complex_level(results, _thresholds(_RUNAWAY_TAU),
                                             "Testus")
    assert out["status"] == "identified"
    assert out["identified"] == "Test_runaway_cpx"
    assert 0.0 <= out["confidence_score"] <= 100.0


def test_capping_never_raises_or_blocks(engine) -> None:
    """A capped complex degrades the call, it does not fail the run.

    k2p is finite for "identified"/"identified_relaxed" (a real, trusted
    distance) but NaN for "uncertain" -- since the prebuild-audit F2 fix
    (2026-08-25), the evaluator deliberately blanks identified/k2p when
    status is "uncertain" rather than naming a specific complex/distance
    it has already decided not to trust (see test_prebuild_qc8.py for the
    dry-run case this closes: a confidently-called Aspergillus species was
    showing an unrelated Talaromyces complex's K2P=0.33 in the CSV)."""
    for d in (0.0, 0.05, 0.12, 0.1958, 0.5, 2.0):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = engine._evaluate_complex_level(
                [_result("Testus_alpha", "Testus", "Test_runaway_cpx", d)],
                _thresholds(_RUNAWAY_TAU), "Testus")
        assert out["status"] in ("identified", "identified_relaxed", "uncertain")
        if out["status"] == "uncertain":
            assert math.isnan(out["k2p"])
            assert out["identified"] is None
        else:
            assert math.isfinite(out["k2p"])
