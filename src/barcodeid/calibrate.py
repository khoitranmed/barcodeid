"""Threshold calibration machinery: reference partitioning, finite K2P
pairs, PAVA / isotonic fitting, calibration diagnostics, degenerate-curve
guards, and the calibration artifact builder.

Pure move from barcodeid_engine.py (BL-5a): no logic changes. Curve primitives
(_calib_predict, _curve_is_usable) are imported by evaluate at read time —
the dependency runs one way (evaluate -> calibrate), never back.
"""

import math
import random
import warnings
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

import numpy as np

from barcodeid.config import (
    ABSOLUTE_GENUS_MAX, CALIB_MIN_CLASS_SUPPORT, _env_float, _env_int,
)
from barcodeid.align import best_oriented_alignment, k2p_with_coverage

# ═══════════════════════════════════════════════════════════════════════
# [I] CALIBRATION — from v1, kept 100%
# ═══════════════════════════════════════════════════════════════════════

def _partition_references(meta: Dict[str, dict]):
    """Group reference records for calibration.

    Returns (by_species_key, by_genus_species, by_complex_key).

    Complex grouping is keyed by each record's `complex_member_of` — the SAME
    field run_query/_evaluate_complex_level use to decide complex membership.
    The old code keyed it off `report_level`, which build_metadata hard-codes to
    "species" for every record, so the complex bucket was always empty and the
    per-complex tau_complex calibration silently never ran.
    """
    by_species_key: Dict[str, list] = defaultdict(list)
    by_genus_species: Dict[str, list] = defaultdict(list)
    by_complex_key: Dict[str, list] = defaultdict(list)
    for rid, m in meta.items():
        key = m.get("report_key")
        ge = m.get("genus_from_key") or m.get("genus")
        if not key:
            continue
        by_species_key[key].append(rid)
        if ge:
            by_genus_species[ge].append(key)
        cx = m.get("complex_member_of")
        if cx:
            by_complex_key[cx].append(rid)
    return by_species_key, by_genus_species, by_complex_key

def _finite_k2p_pair(a: str, b: str, band: int = 0) -> Optional[float]:
    # `band` is accepted for backward compatibility but unused: the underlying
    # aligner is a full-matrix overlap DP whose end cell is always reachable, so
    # no per-pair band needs to be derived from the length difference.
    sc, xa, yb, _ = best_oriented_alignment(a, b)
    d = k2p_with_coverage(a, b, xa, yb)
    return d if math.isfinite(d) else None

# ═══════════════════════════════════════════════════════════════════════
# [I.1] CONFIDENCE CALIBRATION — isotonic P(correct | K2P distance)
# Turns the leave-one-out evidence into an honest probability instead of the
# hand-tuned base_conf constants. P(correct) is monotone non-increasing in the
# K2P distance, so we fit an isotonic (PAVA) curve per decision level.
# ═══════════════════════════════════════════════════════════════════════

def _pava_nondecreasing(y: List[float], w: List[float]) -> List[float]:
    """Pool-Adjacent-Violators: least-squares non-decreasing fit (weighted)."""
    blocks = []  # each: [w_sum, wy_sum, size]
    for yi, wi in zip(y, w):
        blocks.append([wi, wi * yi, 1])
        while len(blocks) >= 2 and \
                blocks[-2][1] / blocks[-2][0] > blocks[-1][1] / blocks[-1][0]:
            w2, wy2, s2 = blocks.pop()
            w1, wy1, s1 = blocks.pop()
            blocks.append([w1 + w2, wy1 + wy2, s1 + s2])
    fitted: List[float] = []
    for w_sum, wy_sum, size in blocks:
        fitted.extend([wy_sum / w_sum] * size)
    return fitted

def _fit_isotonic_decreasing(xs, ys, ws=None) -> Tuple[List[float], List[float]]:
    """Fit a non-increasing P(correct) vs distance curve.

    Returns (sorted_x, fitted_y) with fitted_y non-increasing in x — ready for
    linear interpolation by _calib_predict.
    """
    if not xs:
        return [], []
    if ws is None:
        ws = [1.0] * len(xs)
    pts = sorted(zip(xs, ys, ws), key=lambda p: p[0])
    sx = [float(p[0]) for p in pts]
    sy = [float(p[1]) for p in pts]
    sw = [float(p[2]) for p in pts]
    # Non-increasing in x == non-decreasing when scanned right-to-left.
    fitted_rev = _pava_nondecreasing(sy[::-1], sw[::-1])
    fitted = fitted_rev[::-1]
    return sx, fitted

def _calib_predict(calib: Dict, d: float) -> Optional[float]:
    """Linear-interpolate the isotonic curve at distance d, clamped at the ends."""
    xs = calib.get("x") or []
    ys = calib.get("y") or []
    if not xs:
        return None
    if d <= xs[0]:
        return ys[0]
    if d >= xs[-1]:
        return ys[-1]
    import bisect
    i = bisect.bisect_right(xs, d)
    x0, x1 = xs[i - 1], xs[i]
    y0, y1 = ys[i - 1], ys[i]
    if x1 == x0:
        return y0
    t = (d - x0) / (x1 - x0)
    return y0 + t * (y1 - y0)

def _expected_calibration_error(pairs: List[Tuple[float, int]], n_bins: int = 10) -> float:
    """ECE: weighted mean |confidence − accuracy| over equal-width prob bins.

    pairs: list of (predicted_probability, correct∈{0,1}).
    """
    if not pairs:
        return float("nan")
    n = len(pairs)
    bin_conf = [0.0] * n_bins
    bin_acc = [0.0] * n_bins
    bin_cnt = [0] * n_bins
    for p, ok in pairs:
        b = min(n_bins - 1, max(0, int(p * n_bins)))
        bin_conf[b] += p
        bin_acc[b] += ok
        bin_cnt[b] += 1
    ece = 0.0
    for b in range(n_bins):
        if bin_cnt[b] == 0:
            continue
        conf = bin_conf[b] / bin_cnt[b]
        acc = bin_acc[b] / bin_cnt[b]
        ece += (bin_cnt[b] / n) * abs(conf - acc)
    return ece

def _calibration_cv_metrics(points: List[Tuple[float, int]], folds: int = 5,
                            seed: int = 0) -> Dict[str, float]:
    """Honest (non-optimistic) ECE/Brier via k-fold CV: fit on train, score on
    held-out test, pooled across folds. points: list of (distance, correct)."""
    n = len(points)
    if n < folds * 2:
        return {"ece_cv": float("nan"), "brier_cv": float("nan"), "n": n}
    rng = random.Random(seed)
    idx = list(range(n))
    rng.shuffle(idx)
    test_pairs: List[Tuple[float, int]] = []
    for f in range(folds):
        test_i = set(idx[f::folds])
        train = [points[i] for i in idx if i not in test_i]
        test = [points[i] for i in idx if i in test_i]
        if not train or not test:
            continue
        sx, sy = _fit_isotonic_decreasing([p[0] for p in train], [p[1] for p in train])
        calib = {"x": sx, "y": sy}
        for d, ok in test:
            p = _calib_predict(calib, d)
            if p is not None:
                test_pairs.append((p, ok))
    if not test_pairs:
        return {"ece_cv": float("nan"), "brier_cv": float("nan"), "n": n}
    ece = _expected_calibration_error(test_pairs, n_bins=10)
    brier = sum((p - ok) ** 2 for p, ok in test_pairs) / len(test_pairs)
    return {"ece_cv": float(ece), "brier_cv": float(brier), "n": n}

def _constant_within_decision_range(xs: List[float], ys: List[float]) -> bool:
    """True if the curve never changes over [0, ABSOLUTE_GENUS_MAX].

    Beyond that distance the genus evaluator rejects outright, so variation that
    only begins further out cannot inform any decision the abstain gate makes. A
    curve flat across the whole decision range is uninformative no matter how
    many distinct values it takes elsewhere.
    """
    vals = [y for x, y in zip(xs, ys) if x <= ABSOLUTE_GENUS_MAX]
    if not vals:
        return True
    vals.append(_calib_predict({"x": xs, "y": ys}, ABSOLUTE_GENUS_MAX))
    return len({round(float(v), 9) for v in vals}) < 2

def _degenerate_reason(pts: List[Tuple[float, int]],
                       ys: List[float],
                       xs: Optional[List[float]] = None) -> Optional[str]:
    """Why a fitted curve carries no information, or None if it is usable.

    Three ways a curve fails to discriminate, all of which produce a confident-
    looking number that no evidence supports:

    1. single-class evidence — isotonic regression on all-positives can only
       return the constant 1.0;
    2. too few examples of one class to locate a boundary at all;
    3. variation that exists only beyond the distance at which the genus is
       rejected anyway, so the curve is flat everywhere a decision is made.

    Feeding any of these to the abstain gate is worse than having no calibration,
    because a constant 1.0 reads as certainty and suppresses every demotion. A
    degenerate fit also scores ECE = 0 and Brier = 0, which looks like a flawless
    result in the report and is in fact the opposite.
    """
    n_pos = sum(1 for _d, ok in pts if ok)
    n_neg = len(pts) - n_pos
    if n_pos == 0 or n_neg == 0:
        kind = "all correct" if n_neg == 0 else "all incorrect"
        return f"single-class evidence ({kind}, n={len(pts)})"
    if min(n_pos, n_neg) < CALIB_MIN_CLASS_SUPPORT:
        return (f"insufficient class support (n_correct={n_pos}, "
                f"n_incorrect={n_neg}, need >={CALIB_MIN_CLASS_SUPPORT} of each)")
    if len({round(float(y), 9) for y in ys}) < 2:
        return f"fitted curve is constant (n={len(pts)})"
    if xs is not None and _constant_within_decision_range(xs, ys):
        return (f"curve is flat over the decision range "
                f"[0, {ABSOLUTE_GENUS_MAX}] (n={len(pts)})")
    return None

def _curve_is_usable(curve: Optional[Dict]) -> bool:
    """Read-time guard. Rejects a curve flagged at build time, and independently
    re-checks the shape — so an artifact calibrated before these criteria existed
    (the shipped one is exactly that) is protected without recalibrating first.

    Class counts are only re-checkable when the build recorded them; shape is
    always re-checkable, and shape is what catches the flat-in-range case.
    """
    if not curve or curve.get("degenerate"):
        return False
    xs = curve.get("x") or []
    ys = curve.get("y") or []
    if len({round(float(y), 9) for y in ys}) < 2:
        return False
    n_pos, n_neg = curve.get("n_correct"), curve.get("n_incorrect")
    if n_pos is not None and n_neg is not None:
        if min(n_pos, n_neg) < CALIB_MIN_CLASS_SUPPORT:
            return False
    return not _constant_within_decision_range(xs, ys)

def _build_calibration_artifact(raw_points: List[Tuple[str, str, float, int]],
                                k_used: int, n_min: int = 50,
                                cv_folds: int = 5) -> Dict:
    """Assemble the calibration artifact from leave-one-out evidence.

    raw_points: list of (level, genus, d_min, correct). Produces a level-pooled
    isotonic curve per decision level, optional per-(level,genus) curves when a
    group has >= n_min points, plus CV-based ECE/Brier per level.
    """
    levels = ("species", "complex", "genus")
    by_level: Dict[str, List[Tuple[float, int]]] = {lv: [] for lv in levels}
    by_lg: Dict[str, List[Tuple[float, int]]] = defaultdict(list)
    for lvl, genus, d, ok in raw_points:
        if lvl not in by_level:
            continue
        by_level[lvl].append((d, ok))
        if genus:
            by_lg[f"{lvl}:{genus}"].append((d, ok))

    art: Dict = {"version": 1, "k_used": int(k_used), "n_min": int(n_min),
                 "levels": {}, "per_genus": {}, "metrics": {}}
    for lv in levels:
        pts = by_level[lv]
        if not pts:
            continue
        sx, sy = _fit_isotonic_decreasing([p[0] for p in pts], [p[1] for p in pts])
        _npos = sum(1 for _d, ok in pts if ok)
        entry = {"x": sx, "y": sy, "n": len(pts), "source": "level_pooled",
                 "n_correct": _npos, "n_incorrect": len(pts) - _npos}
        reason = _degenerate_reason(pts, sy, sx)
        if reason:
            entry["degenerate"] = reason
            warnings.warn(
                f"Calibration curve for level '{lv}' is degenerate: {reason}. "
                f"It will be EXCLUDED from the abstain gate — a curve that returns "
                f"the same probability at every distance cannot support a decision.")
        art["levels"][lv] = entry
        art["metrics"][lv] = _calibration_cv_metrics(pts, folds=cv_folds)
    for key, pts in by_lg.items():
        if len(pts) >= n_min:
            sx, sy = _fit_isotonic_decreasing([p[0] for p in pts], [p[1] for p in pts])
            _npos = sum(1 for _d, ok in pts if ok)
            entry = {"x": sx, "y": sy, "n": len(pts), "source": "genus",
                     "n_correct": _npos, "n_incorrect": len(pts) - _npos}
            reason = _degenerate_reason(pts, sy, sx)
            if reason:
                entry["degenerate"] = reason
                warnings.warn(f"Per-genus calibration curve '{key}' is degenerate: "
                              f"{reason}. Falling back to the level-pooled curve.")
            art["per_genus"][key] = entry
    return art
