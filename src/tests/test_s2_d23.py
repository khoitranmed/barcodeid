"""P-S2 step 1 — red tests for the D23 findings, written to the D48 DRAFT design.

Source of truth: the D48 S2 engine design table (sha256 cde79fc9...), column
`design_recommended`; the `red_test` column is the minimum covered here. Each test
named `test_<code>_...` is expected RED on HEAD 90e85be for the behavioural reason
in its assert message, and GREEN once that D48 item is implemented. Tests marked
"(guard)" or "(characterization)" are expected GREEN on HEAD and must stay green.

Every fixture is synthetic and small, except the two run6 data gates (E3 NATURAL_LONG
guard, E13 legacy-marker gate), which read the S1c run6 staging FASTA from the
companion repo and skip when it is absent. Nothing here reads held-out CBS data.

Functions or constants that do not exist yet are looked up with getattr and the
missing name is asserted explicitly, so a red test fails on behaviour, never on an
ImportError or AttributeError.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import random
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import pytest

from golden_cases import REPO_ROOT
from barcodeid import calibrate_nn as cnn
from barcodeid import evaluate as EV
from barcodeid import io_fasta
from barcodeid.calibrate import _finite_k2p_pair
from barcodeid.config import ABSOLUTE_GENUS_MAX
from barcodeid.kmer_index import KmerIndex
from barcodeid.metadata import _is_type_strain

pytestmark = pytest.mark.s2

ITSX_SUFFIX = " [ITSx_trimmed]"

_BASES = "ACGT"


def _rand_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice(_BASES) for _ in range(n))


def _mutate(rng: random.Random, seq: str, frac: float) -> str:
    """Substitute `frac` of the positions (no indels), deterministic under `rng`."""
    s = list(seq)
    for i in rng.sample(range(len(s)), int(round(frac * len(s)))):
        s[i] = rng.choice([b for b in _BASES if b != s[i]])
    return "".join(s)


# ═══════════════════════════════════════════════════════════════════════════
# Synthetic database for run_query (E2, E3)
# ═══════════════════════════════════════════════════════════════════════════
_G = "Testgenus"
_ALPHA = "Testgenus_alpha"
_GAMMA = "Testgenus_gamma"
_BETA = "Testgenus_beta"
_CPX = "Testgenus_alpha_cpx"


def _syn_db(species_seqs, complex_of=None):
    """{species_key: [seq, ...]} -> (ki, ref_db, meta)."""
    complex_of = complex_of or {}
    ref_db, meta = {}, {}
    for sp, seqs in species_seqs.items():
        for i, s in enumerate(seqs):
            sid = f"SYN{len(ref_db):04d}.1|{sp}|STRAIN_{i}"
            ref_db[sid] = s
            meta[sid] = {"report_key": sp, "genus_from_key": sp.split("_")[0],
                         "genus": sp.split("_")[0],
                         "complex_member_of": complex_of.get(sp),
                         "priority": 0, "strain": f"STRAIN_{i}"}
    ki = KmerIndex(k=9)
    ki.build(list(ref_db.items()))
    return ki, ref_db, meta


def _curve(y0: float, y1: float) -> dict:
    """Isotonic-shaped curve that is usable (non-constant inside [0, ABSOLUTE_GENUS_MAX])."""
    return {"x": [0.0, 0.05, 0.10], "y": [y0, (y0 + y1) / 2.0, y1]}


def _syn_thr(species_curve_y0, complex_curve_y0=0.99, states=None, cx=None):
    thr = {
        "default": {"tau_species_low": 0.005, "tau_species_high": 0.02,
                    "tau_complex": 0.05, "tau_out_reject": 0.10,
                    "tau_ood_reject": 0.10, "tau_abstain": 0.5,
                    "conf_genus_high": 75.0, "conf_genus_low": 60.0},
        f"genus:{_G}": {"tau_species_low": 0.005, "tau_species_high": 0.02,
                        "tau_out_reject": 0.10, "tau_ood_reject": 0.10},
        "method": {"name": "nn"},
        "calibration": {
            "per_genus": {
                f"species:{_G}": _curve(species_curve_y0, 0.10),
                f"complex:{_G}": _curve(complex_curve_y0, 0.10),
                f"genus:{_G}": _curve(0.99, 0.90),
            },
            "levels": {},
        },
    }
    if cx:
        thr[f"complex:{cx}"] = {"tau_complex": 0.05}
    for sp, block in (states or {}).items():
        thr[f"species:{sp}"] = block
    return thr


@pytest.fixture()
def _no_abstain_override(monkeypatch):
    monkeypatch.delenv("ITS_TAU_ABSTAIN", raising=False)
    monkeypatch.delenv("ITS_DECISION_RULE", raising=False)


# ═══════════════════════════════════════════════════════════════════════════
# E1 — species radius = t_lo, clamped to ABSOLUTE_GENUS_MAX
# ═══════════════════════════════════════════════════════════════════════════
def _ev(rid, species, genus, d_con, d_het, d_cx=None, d_gen=0.8, cx=""):
    return {"record_id": rid, "accession": rid, "species": species, "complex": cx,
            "genus": genus, "d_con": d_con, "d_cx": d_cx, "d_het": d_het,
            "d_gen": d_gen}


def _two_species_genus(genus, d_cons, d_het):
    rows = []
    for sp in (f"{genus}_a", f"{genus}_b"):
        for i, d in enumerate(d_cons):
            rows.append(_ev(f"{sp}_{i}", sp, genus, d, d_het))
    return rows


def test_E1_species_radius_is_plateau_edge_not_gap_extension():
    """2 species 0.6 apart, 5 records/species with d_con <= 0.01 -> radius <= 0.01."""
    ev = _two_species_genus("Gapgenus", [0.0, 0.0025, 0.005, 0.0075, 0.01], 0.6)
    out = cnn.fit_hierarchy(ev, {})
    r = out["genus"]["Gapgenus"]["tau_species_high"]
    assert r <= 0.01 + 1e-12, (
        f"E1: tau_species_high={r:.4f} extends into the 0.01-0.6 gap "
        f"(t_lo + gap/(1+lam)); the rule requires t_lo (<= 0.01)")


def test_E1_species_radius_never_exceeds_absolute_genus_max_and_is_flagged():
    """Any fit -> tau_species_high <= ABSOLUTE_GENUS_MAX, and a clamp is flagged."""
    ev = _two_species_genus("Widegenus", [0.05, 0.10, 0.15, 0.20, 0.20], 0.6)
    g = cnn.fit_hierarchy(ev, {})["genus"]["Widegenus"]
    r = g["tau_species_high"]
    assert r <= ABSOLUTE_GENUS_MAX, (
        f"E1: tau_species_high={r:.4f} > ABSOLUTE_GENUS_MAX={ABSOLUTE_GENUS_MAX}")
    assert g.get("species_radius_capped") is True, (
        "E1: genus block lacks species_radius_capped=True after clamping "
        f"(keys: {sorted(g)})")


def _hybrid_thr_with_species_radius(radius):
    return {"default": {"tau_species_low": 0.005, "tau_species_high": radius,
                        "tau_complex": 0.05, "tau_out_reject": 0.10},
            f"genus:{_G}": {"tau_species_low": 0.005, "tau_species_high": radius},
            f"species:{_ALPHA}": {"state": "resolvable"},
            "method": {"name": "nn"}}


def _hit(species, d, cx=None):
    return {"species_key": species, "d_min": d, "genus": _G, "complex_name": cx,
            "complex_reporting_note": None, "best_sid": f"{species}|{d}"}


def test_E1_read_time_clamp_rejects_species_call_beyond_absolute_genus_max():
    """Stored radius 0.25 (Paecilomyces-like, an earlier database build) -> effective 0.12: d=0.20 is not species."""
    thr = _hybrid_thr_with_species_radius(0.25)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = EV._decide_hybrid_fine([_hit(_ALPHA, 0.20)], thr, _G,
                                     {"confidence_score": 90.0},
                                     {"confidence_score": 0.0}, {})
    assert out is None or out["level"] != "species", (
        f"E1: species call at K2P 0.20 accepted by a stored radius 0.25; "
        f"read-time radius must be min(0.25, {ABSOLUTE_GENUS_MAX})")


def test_E1_read_time_clamp_adds_species_radius_capped_rec():
    thr = _hybrid_thr_with_species_radius(0.25)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = EV._decide_hybrid_fine([_hit(_ALPHA, 0.05)], thr, _G,
                                     {"confidence_score": 90.0},
                                     {"confidence_score": 0.0}, {})
    assert out is not None and out["level"] == "species"
    assert "SPECIES_RADIUS_CAPPED" in out["recs"], (
        f"E1: stored radius 0.25 was clamped but recs lack SPECIES_RADIUS_CAPPED: "
        f"{out['recs']}")


def test_E1_read_time_radius_below_cap_unchanged():
    """(guard) radius 0.02 < cap: d=0.01 is still a species call, no CAPPED rec."""
    out = EV._decide_hybrid_fine([_hit(_ALPHA, 0.01)],
                                 _hybrid_thr_with_species_radius(0.02), _G,
                                 {"confidence_score": 90.0}, {"confidence_score": 0.0}, {})
    assert out["level"] == "species"
    assert "SPECIES_RADIUS_CAPPED" not in out["recs"]


# ═══════════════════════════════════════════════════════════════════════════
# E1b — no negative evidence -> inherit the tier median (median over n_pos>0 & n_neg>0)
# ═══════════════════════════════════════════════════════════════════════════
def _solo_genus(genus, n=5):
    return [_ev(f"{genus}_{i}", f"{genus}_x", genus, 0.0, None) for i in range(n)]


def _normal_genera():
    return (_two_species_genus("Normone", [0.0, 0.001, 0.002, 0.003, 0.004], 0.3)
            + _two_species_genus("Normtwo", [0.0, 0.005, 0.010, 0.015, 0.020], 0.3))


def test_E1b_single_species_genus_inherits_tier_median_not_zero():
    ev = _normal_genera() + _solo_genus("Sologenus")
    out = cnn.fit_hierarchy(ev, {})
    g = out["genus"]["Sologenus"]
    med = out["tier_median"]["species"]
    assert g["tau_species_high"] > 0.0 and g["tau_species_high"] == pytest.approx(med), (
        f"E1b: single-species genus (5 identical refs, n_neg=0) got "
        f"tau_species_high={g['tau_species_high']!r}; expected tier median {med!r}")
    assert g.get("species_radius_inherited") is True, (
        f"E1b: inherited radius not flagged species_radius_inherited (keys: {sorted(g)})")


def test_E1b_tier_median_excludes_units_without_negative_evidence():
    ev = (_normal_genera() + _solo_genus("Soloone") + _solo_genus("Solotwo")
          + _solo_genus("Solothree"))
    out = cnn.fit_hierarchy(ev, {})
    normal = [out["genus"][g]["tau_species_high"] for g in ("Normone", "Normtwo")]
    expected = sum(normal) / 2.0
    got = out["tier_median"]["species"]
    assert got == pytest.approx(expected), (
        f"E1b: tier_median species={got!r} is pulled by n_neg==0 units; expected the "
        f"median over units with n_pos>0 and n_neg>0 = {expected!r}")


# Signed D48-E1 (merges DRAFT E1 + E1b): no observed within-species spread
# (n_pos == 0 or t_lo == 0) -> tier median; the median counts only units with
# n_pos > 0, n_neg > 0 and t_lo > 0.
def _identical_pairs_genus(genus, d_het=0.3):
    """Two species, every conspecific distance 0 (t_lo == 0) but negatives present."""
    return _two_species_genus(genus, [0.0, 0.0, 0.0], d_het)


def test_E1_zero_spread_with_negatives_inherits_tier_median():
    ev = _normal_genera() + _identical_pairs_genus("Zerospread")
    out = cnn.fit_hierarchy(ev, {})
    g, f = out["genus"]["Zerospread"], out["fits"]["species"]["Zerospread"]
    assert f["n_neg"] > 0 and f["t_lo"] == 0.0
    assert g["tau_species_high"] > 0.0
    assert g["tau_species_high"] == pytest.approx(out["tier_median"]["species"])
    assert g["species_radius_inherited"] is True


def test_E1_no_positive_evidence_inherits_tier_median_not_nearest_other_species():
    """Magnusiomyces-like genus: two single-record species 0.057 apart, n_pos == 0.
    The pre-E1 fit set the radius to the distance to the other species (0.0572)."""
    ev = _normal_genera() + [_ev("Mag_a_0", "Mag_a", "Mag", None, 0.057),
                             _ev("Mag_b_0", "Mag_b", "Mag", None, 0.057)]
    out = cnn.fit_hierarchy(ev, {})
    g = out["genus"]["Mag"]
    assert out["fits"]["species"]["Mag"]["n_pos"] == 0
    assert g["tau_species_high"] == pytest.approx(out["tier_median"]["species"])
    assert g["tau_species_high"] < 0.057
    assert g["species_radius_inherited"] is True


def test_E1_tier_median_excludes_zero_spread_units():
    ev = (_normal_genera() + _identical_pairs_genus("Zeroone") + _identical_pairs_genus("Zerotwo")
          + _identical_pairs_genus("Zerothree"))
    out = cnn.fit_hierarchy(ev, {})
    t_lo = [out["fits"]["species"][g]["t_lo"] for g in ("Normone", "Normtwo")]
    assert out["tier_median"]["species"] == pytest.approx(sum(t_lo) / 2.0)


# ═══════════════════════════════════════════════════════════════════════════
# E2 — abstain gate applies to hybrid species/complex calls
# ═══════════════════════════════════════════════════════════════════════════
def _e2_db(with_complex: bool):
    rng = random.Random(4802)
    a = _rand_seq(rng, 500)
    g = _mutate(rng, a, 0.01)        # ~K2P 0.01 from alpha: inside the 0.02 radius
    b = _mutate(rng, a, 0.35)        # far
    seqs = {_ALPHA: [a, a, a], _GAMMA: [g, g], _BETA: [b, b]}
    cx = {_ALPHA: _CPX, _GAMMA: _CPX} if with_complex else {}
    return a, _syn_db(seqs, cx)


def test_E2_hybrid_species_call_below_tau_abstain_is_not_species(_no_abstain_override):
    rng = random.Random(4803)
    a = _rand_seq(rng, 500)
    b = _mutate(rng, a, 0.35)
    ki, ref_db, meta = _syn_db({_ALPHA: [a, a, a], _BETA: [b, b]})
    thr = _syn_thr(0.40, states={_ALPHA: {"state": "resolvable"}})
    out = EV.run_query("q", a, ki, ref_db, meta, thr, [])
    assert out["status"] == "success"
    assert out["primary_level"] != "species", (
        f"E2: hybrid species call kept with calibrated "
        f"{out.get('calibrated_confidence')} < tau_abstain 50 "
        f"(reason {out['primary_reason']}); gate_abstain=False on steps 1-3b")


def test_E2_hybrid_complex_call_below_tau_abstain_is_not_complex(_no_abstain_override):
    a, (ki, ref_db, meta) = _e2_db(with_complex=True)
    thr = _syn_thr(0.40, complex_curve_y0=0.40, cx=_CPX,
                   states={_ALPHA: {"state": "unresolvable_in_complex"},
                           _GAMMA: {"state": "unresolvable_in_complex"}})
    out = EV.run_query("q", a, ki, ref_db, meta, thr, [])
    assert out["status"] == "success"
    assert out["primary_level"] != "complex", (
        f"E2: hybrid complex call kept with calibrated "
        f"{out.get('calibrated_confidence')} < tau_abstain 50 "
        f"(reason {out['primary_reason']})")


def test_E2_species_group_call_stays_ungated(_no_abstain_override):
    """(guard) species_group has no curve -> unaffected by the gate (D48-E2)."""
    a, (ki, ref_db, meta) = _e2_db(with_complex=False)
    thr = _syn_thr(0.40, states={_ALPHA: {"state": "unresolvable_uncurated",
                                          "nearest_confusable": _GAMMA}})
    out = EV.run_query("q", a, ki, ref_db, meta, thr, [])
    assert out["status"] == "success"
    assert out["primary_level"] == EV.LEVEL_SPECIES_GROUP, out["primary_reason"]


# ═══════════════════════════════════════════════════════════════════════════
# E3 — K2P coverage floor
# ═══════════════════════════════════════════════════════════════════════════
def _dovetail(seed=4831, flank=360, overlap=40):
    rng = random.Random(seed)
    x, o, y = _rand_seq(rng, flank), _rand_seq(rng, overlap), _rand_seq(rng, flank)
    return x + o, o + y          # a's 3' end overlaps b's 5' end by `overlap` nt


def test_E3_dovetail_40nt_overlap_is_refused():
    a, b = _dovetail()
    d = _finite_k2p_pair(a, b)
    assert d is None, (
        f"E3: 40-nt dovetail of two 400-nt sequences gave K2P {d!r} "
        f"(coverage 40/400 = 0.10, no coverage floor); expected refused (nan/None)")


def test_E3_dovetail_query_gets_no_finite_distance_in_run_query(_no_abstain_override):
    ref, query = _dovetail()
    ki, ref_db, meta = _syn_db({_ALPHA: [ref]})
    thr = _syn_thr(0.99, states={_ALPHA: {"state": "resolvable"}})
    out = EV.run_query("q", query, ki, ref_db, meta, thr, [])
    assert out["status"] != "success", (
        f"E3: query sharing only a 40-nt dovetail with the single reference got "
        f"{out.get('primary_level')} {out.get('primary_name')} at K2P "
        f"{(out.get('barcoding') or {}).get('nearest_k2p')!r}")


def test_E3_unalignable_query_error_names_the_coverage_floor(_no_abstain_override):
    """D48-E-3: when every pair is refused the error says what to check."""
    from barcodeid.config import COVERAGE_MIN_FRAC
    ref, query = _dovetail()
    ki, ref_db, meta = _syn_db({_ALPHA: [ref]})
    out = EV.run_query("q", query, ki, ref_db, meta,
                       _syn_thr(0.99, states={_ALPHA: {"state": "resolvable"}}), [])
    assert out["status"] == "error"
    assert out["message"] == (
        f"No reference aligns over >= {COVERAGE_MIN_FRAC * 100:.0f} % of the shorter "
        f"sequence (coverage floor); check that the query is a fungal "
        f"ITS1-5.8S-ITS2 sequence")
    assert "80 %" in out["message"]


def test_E3_its2_only_query_inside_full_reference_is_finite():
    """(guard) a partial query fully contained in a longer reference: coverage 1.0."""
    rng = random.Random(4832)
    ref = _rand_seq(rng, 600)
    query = _mutate(rng, ref[350:600], 0.01)
    d = _finite_k2p_pair(query, ref)
    assert d is not None and math.isfinite(d) and d < 0.05


def _write_old_layout_pair_cache(tmp_path):
    ref = tmp_path / "ref.fasta"
    ref.write_text(">SYN0001.1|Testgenus_alpha|S\nACGTACGTAC\n", encoding="utf-8")
    (tmp_path / "ref_reporting_map.csv").write_text(
        "accession,binomial,genus\nSYN0001.1,Testgenus alpha,Testgenus\n", encoding="utf-8")
    ref_sha, map_sha = cnn._cache_keys(str(ref))
    with gzip.open(cnn.pair_min_cache_path(str(ref)), "wt", encoding="utf-8") as fh:
        fh.write(cnn.CACHE_HDR_REF_SHA + ref_sha + "\n")
        fh.write(cnn.CACHE_HDR_MAP_SHA + map_sha + "\n")
        fh.write("species_a,species_b,min_k2p\nA,B,0.5\n")
    with gzip.open(cnn.evidence_cache_path(str(ref)), "wt", encoding="utf-8") as fh:
        fh.write(cnn.CACHE_HDR_REF_SHA + ref_sha + "\n")
        fh.write(cnn.CACHE_HDR_MAP_SHA + map_sha + "\n")
        fh.write(",".join(cnn.EVIDENCE_FIELDS) + "\n")
        fh.write("STALE.1,STALE.1,Testgenus_alpha,,Testgenus,0.0,,,\n")
    return ref


def test_E3_cache_without_k2p_semantics_header_misses(tmp_path):
    """A ref_nn_* cache written before the coverage rule (ref+map sha only) must miss."""
    ref = _write_old_layout_pair_cache(tmp_path)
    got = cnn.load_species_pair_minima(str(ref))
    assert got is None, (
        f"E3: species-pair cache with only ref/map sha headers was reused ({got!r}); "
        f"the header must carry K2P_SEMANTICS so pre-coverage caches miss")


def test_E3_evidence_cache_without_k2p_semantics_header_misses(tmp_path):
    ref = _write_old_layout_pair_cache(tmp_path)
    rows = cnn.compute_nn_evidence({}, {}, ref_fasta=str(ref), use_cache=True)
    assert not any(r.get("record_id") == "STALE.1" for r in rows), (
        "E3: nn-evidence cache with only ref/map sha headers was reused "
        "(STALE.1 returned); expected a cache miss")


# ═══════════════════════════════════════════════════════════════════════════
# E7/E8 — app verifies the manifest; cache key carries the manifest sha;
# `import app` has no side effects (D48-E7E8, D48-C1/C2). Behavioural tests:
# the import check runs in a fresh subprocess, the load checks on a copy of
# the shipped DB (src/data is never written).
# ═══════════════════════════════════════════════════════════════════════════
WORKSPACE = REPO_ROOT / "workspace"
DATA = REPO_ROOT / "data"
_DB_FILES = ("ref.fasta", "ref_reporting_map.csv", "ref_thresholds.json",
             "ref_thresholds_quantile.json", "ref_k11_index.barcodeid.npz", "ref_manifest.json",
             "ref_reporting_names.csv")  # S3a: the v1.2 manifest declares reporting_names (D48-N1)


def _tree_state(root: Path) -> dict:
    """Every path under `root` with (is_dir, size, mtime_ns), plus the root mtime."""
    if not root.exists():
        return {}
    out = {".": root.stat().st_mtime_ns}
    for p in sorted(root.rglob("*")):
        st_ = p.stat()
        out[p.relative_to(root).as_posix()] = (p.is_dir(), st_.st_size, st_.st_mtime_ns)
    return out


def test_E7E8_import_app_does_not_write_workspace():
    pytest.importorskip("streamlit")
    before = _tree_state(WORKSPACE)
    reg = WORKSPACE / "registry.json"
    reg_sha = hashlib.sha256(reg.read_bytes()).hexdigest() if reg.exists() else None
    proc = subprocess.run(
        [sys.executable, "-c",
         "import app; print('IMPORTED', hasattr(app, 'load_verified_resources'))"],
        cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "IMPORTED True" in proc.stdout
    assert _tree_state(WORKSPACE) == before, "E7E8: `import app` wrote under src/workspace/"
    if reg_sha is not None:
        assert hashlib.sha256(reg.read_bytes()).hexdigest() == reg_sha


@pytest.fixture(scope="module")
def app_mod():
    pytest.importorskip("streamlit")
    import app  # noqa: PLC0415  (side-effect free since D48-E7E8)
    return app


@pytest.fixture()
def db_copy(tmp_path):
    for fn in _DB_FILES:
        shutil.copy(DATA / fn, tmp_path / fn)
    return {"index": str(tmp_path / "ref_k11_index.barcodeid.npz"),
            "thresholds": str(tmp_path / "ref_thresholds.json"),
            "map": str(tmp_path / "ref_reporting_map.csv"),
            "manifest": tmp_path / "ref_manifest.json", "dir": tmp_path}


def test_E7_intact_database_verifies_and_returns_manifest_sha(app_mod, db_copy):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")      # shipped manifest is engine 2.1.0 (E10 warning)
        sha = app_mod.verify_database(db_copy["index"], db_copy["thresholds"], db_copy["map"])
    assert sha == hashlib.sha256(db_copy["manifest"].read_bytes()).hexdigest()


def test_E7_tampered_map_is_refused_by_app_load(app_mod, db_copy):
    with open(db_copy["map"], "a", encoding="utf-8") as fh:
        fh.write("\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(app_mod.DatabaseVerificationError, match="reporting_map"):
            app_mod.load_verified_resources(db_copy["index"], db_copy["thresholds"],
                                            db_copy["map"])


def test_E7_missing_derived_manifest_blocks_with_its_name(app_mod, db_copy):
    db_copy["manifest"].unlink()
    with pytest.raises(app_mod.DatabaseVerificationError, match="ref_manifest.json"):
        app_mod.verify_database(db_copy["index"], db_copy["thresholds"], db_copy["map"])


def test_E8_load_resources_cache_key_includes_manifest_sha(app_mod, db_copy):
    args = (db_copy["index"], db_copy["thresholds"], db_copy["map"])
    app_mod.load_resources.clear()
    a = app_mod.load_resources(*args, "sha-one")
    assert app_mod.load_resources(*args, "sha-one") is a
    b = app_mod.load_resources(*args, "sha-two")
    assert b is not a, "E8: a changed manifest sha reused the cached database"
    app_mod.load_resources.clear()


# ── D48-C1: imported bundle DB carries the thresholds entry ─────────────────
FIXTURES = REPO_ROOT / "tests" / "fixtures"


@pytest.fixture()
def imported_bundle(tmp_path):
    import contextlib
    import io as _io
    from types import SimpleNamespace
    import db_bundle
    import barcodeid_engine as ENGINE
    zb = db_bundle.pack_bundle(
        {"k": 9, "display_name": "fixture"},
        (FIXTURES / "mini_ref.fasta").read_bytes(),
        (FIXTURES / "mini_ref_reporting_map.csv").read_bytes(),
        json.dumps({"method": {"name": "nn"}}).encode("utf-8"))

    def _bi(ref_path, k):
        with contextlib.redirect_stdout(_io.StringIO()):
            ENGINE.cmd_build_index(SimpleNamespace(ref_fasta=ref_path, k=int(k), stride=1,
                                                   stop=1.0, out=None))
    res = db_bundle.install_bundle(zb, tmp_path / "db", _bi)
    res["index"] = io_fasta.resolve_ref_files(res["ref_fasta"])["index"]
    return res


def test_C1_imported_bundle_manifest_verifies(imported_bundle):
    r = imported_bundle
    man = io_fasta.read_manifest(r["ref_fasta"])
    assert {"ref_fasta", "index", "reporting_map", "thresholds"} <= set(man)
    assert io_fasta.verify_manifest(man, {
        "ref_fasta": r["ref_fasta"], "reporting_map": r["reporting_map"],
        "thresholds": r["thresholds"], "index": r["index"]}) == []


def test_C1_tampered_bundle_thresholds_refused_by_app_and_cli(app_mod, imported_bundle, tmp_path):
    r = imported_bundle
    with open(r["thresholds"], "a", encoding="utf-8") as fh:
        fh.write(" ")
    with pytest.raises(app_mod.DatabaseVerificationError, match="thresholds"):
        app_mod.verify_database(r["index"], r["thresholds"], r["reporting_map"])
    env = {k: v for k, v in os.environ.items() if k != "ITS_DECISION_RULE"}
    proc = subprocess.run(
        [sys.executable, "-m", "barcodeid.cli", "identify", str(FIXTURES / "mini_query.fasta"),
         "--ref", r["ref_fasta"], "--output-dir", str(tmp_path / "res")],
        cwd=str(REPO_ROOT), env=env, capture_output=True, text=True)
    assert proc.returncode != 0
    assert "thresholds" in (proc.stdout + proc.stderr)


# ═══════════════════════════════════════════════════════════════════════════
# E10 — manifest fail-closed, atomic write, version warning
# ═══════════════════════════════════════════════════════════════════════════
def _manifest_db(tmp_path):
    ref = tmp_path / "ref.fasta"
    ref.write_text(">SYN0001.1|Testgenus_alpha|S\nACGTACGTAC\n", encoding="utf-8")
    return ref


def test_E10_corrupt_manifest_raises(tmp_path):
    ref = _manifest_db(tmp_path)
    Path(io_fasta.manifest_path_for(str(ref))).write_text("{not json", encoding="utf-8")
    with pytest.raises(Exception):
        got = io_fasta.read_manifest(str(ref))
        pytest.fail(f"E10: unparsable manifest returned {got!r} (treated as absent)")


def test_E10_absent_manifest_is_still_none(tmp_path):
    """(guard) no manifest file at all keeps the legacy None contract."""
    assert io_fasta.read_manifest(str(_manifest_db(tmp_path))) is None


def test_E10_interrupted_manifest_write_leaves_old_file(tmp_path, monkeypatch):
    ref = _manifest_db(tmp_path)
    io_fasta.write_manifest_entries(str(ref), {"ref_fasta": str(ref)})
    mpath = Path(io_fasta.manifest_path_for(str(ref)))
    before = mpath.read_bytes()
    monkeypatch.setattr(io_fasta, "VERSION", object())   # json cannot serialise it
    with pytest.raises(Exception):
        io_fasta.write_manifest_entries(str(ref), {"ref_fasta": str(ref)})
    after = mpath.read_bytes()
    assert after == before, (
        f"E10: interrupted write_manifest_entries left {len(after)} bytes "
        f"(was {len(before)}); write is not tmp + os.replace")


def test_E10_engine_version_mismatch_warns(tmp_path, caplog):
    ref = _manifest_db(tmp_path)
    Path(io_fasta.manifest_path_for(str(ref))).write_text(
        json.dumps({"engine_version": "0.0.1"}), encoding="utf-8")
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        with caplog.at_level("WARNING"):
            io_fasta.read_manifest(str(ref))
    texts = [str(w.message) for w in rec] + [r.getMessage() for r in caplog.records
                                             if r.levelname == "WARNING"]
    assert any("0.0.1" in t or "engine_version" in t for t in texts), (
        "E10: manifest engine_version 0.0.1 != engine VERSION read without any warning")


# ═══════════════════════════════════════════════════════════════════════════
# E13 — legacy TYPE substring dropped
# ═══════════════════════════════════════════════════════════════════════════
@pytest.mark.parametrize("strain,expected", [
    ("non-type strain", False),
    ("(type_strain)", False),
    ("CBS 123 (T)", True),
    ("CBS 123 (T) [ITSx_trimmed]", True),
])
def test_E13_type_marker_only_suffix_T(strain, expected):
    got = _is_type_strain(strain)
    assert got is expected, (
        f"E13: _is_type_strain({strain!r}) = {got}; type material is only a trailing "
        f"' (T)' (after stripping{ITSX_SUFFIX!r})")


def _strain(header: str) -> str:
    return header.split("|", 2)[2] if header.count("|") >= 2 else ""


# ═══════════════════════════════════════════════════════════════════════════
# E14 — ABSOLUTE_GENUS_MAX constant; BARCODEID_K2P_MAX finite and > 0
# ═══════════════════════════════════════════════════════════════════════════
def _import_config(env_extra):
    env = {k: v for k, v in os.environ.items()
           if k not in ("ITS_TAU_OUT_CAP", "BARCODEID_K2P_MAX")}
    env.update(env_extra)
    return subprocess.run(
        [sys.executable, "-c",
         "import barcodeid.config as c; print(repr(c.ABSOLUTE_GENUS_MAX)); "
         "print(repr(c.K2P_SATURATION_CEILING))"],
        cwd=str(REPO_ROOT), env=env, capture_output=True, text=True)


def test_E14_absolute_genus_max_ignores_its_tau_out_cap():
    """D48-B2: a cap <= 0.12 is accepted and leaves ABSOLUTE_GENUS_MAX at 0.12."""
    proc = _import_config({"ITS_TAU_OUT_CAP": "0.10"})
    assert proc.returncode == 0, proc.stderr
    got = float(proc.stdout.splitlines()[0])
    assert got == 0.12, (
        f"E14: ITS_TAU_OUT_CAP=0.10 moved ABSOLUTE_GENUS_MAX to {got}; it is a "
        f"safety invariant (0.12), not an env knob")


@pytest.mark.parametrize("value", ["nan", "inf", "0"])
def test_E14_barcodeid_k2p_max_must_be_finite_and_positive(value):
    proc = _import_config({"BARCODEID_K2P_MAX": value})
    assert proc.returncode != 0 and "BARCODEID_K2P_MAX" in (proc.stderr + proc.stdout), (
        f"E14: BARCODEID_K2P_MAX={value} accepted (exit {proc.returncode}, "
        f"ceiling {proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else '?'}); "
        f"expected a named config error")


# ═══════════════════════════════════════════════════════════════════════════
# N1 — Display_Name (de Hoog 2023 naming, D26)
# Proposed interface (adjustable at implementation, keep the cases):
#   barcodeid.evaluate.display_name_for(level, name, names) -> str
#   names: {identity_binomial_mycobank: display_name}; None/{} = no table.
# ═══════════════════════════════════════════════════════════════════════════
_NAMES = {
    "Nakaseomyces_glabratus": "Candida glabrata (Nakaseomyces glabratus)",
    "Neocosmospora_solani": "Fusarium solani (Neocosmospora solani)",
}


def _display_name_fn():
    fn = getattr(EV, "display_name_for", None)
    assert fn is not None, "N1: barcodeid.evaluate.display_name_for does not exist"
    return fn


@pytest.mark.parametrize("level,name,names,expected", [
    ("species", "Nakaseomyces_glabratus", _NAMES, "Candida glabrata (Nakaseomyces glabratus)"),
    ("species", "Neocosmospora_solani", _NAMES, "Fusarium solani (Neocosmospora solani)"),
    ("species", "Nakaseomyces_glabratus", None, "Nakaseomyces glabratus"),
    ("complex", "Candida_parapsilosis_cpx", _NAMES, "Candida parapsilosis cpx"),
])
def test_N1_display_name(level, name, names, expected):
    assert _display_name_fn()(level, name, names) == expected


def test_N1_cli_csv_has_display_name_column():
    src = (REPO_ROOT / "barcodeid" / "cli.py").read_text(encoding="utf-8")
    assert '"Display_Name"' in src, "N1: identify CSV header has no Display_Name column"


@pytest.fixture()
def mini_db_built(tmp_path):
    """Mini fixture DB with index + nn thresholds + manifest, in tmp_path."""
    for fn in ("mini_ref.fasta", "mini_ref_reporting_map.csv", "mini_query.fasta"):
        shutil.copy(FIXTURES / fn, tmp_path / fn)
    ref = tmp_path / "mini_ref.fasta"
    for cmd in (["build-index", str(ref), "-k", "9"], ["calibrate", str(ref)]):
        proc = subprocess.run([sys.executable, "-m", "barcodeid.cli", *cmd],
                              cwd=str(REPO_ROOT), capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
    return ref


def _identify_mini(ref):
    out_dir = ref.parent / "res"
    env = {k: v for k, v in os.environ.items() if k != "ITS_DECISION_RULE"}
    proc = subprocess.run(
        [sys.executable, "-m", "barcodeid.cli", "identify", str(ref.parent / "mini_query.fasta"),
         "--ref", str(ref), "--output-dir", str(out_dir)],
        cwd=str(REPO_ROOT), env=env, capture_output=True, text=True)
    rows = []
    csv_path = out_dir / "mini_query_result.csv"
    if csv_path.exists():
        import csv
        with open(csv_path, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh))
    return proc, rows, out_dir


def _declare_names(ref, species):
    path = io_fasta.reporting_names_path_for(str(ref))
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("identity_binomial_mycobank,display_name\n")
        for sp in species:
            fh.write(f"{sp},DISPLAY {sp}\n")
    io_fasta.write_manifest_entries(str(ref), {io_fasta.REPORTING_NAMES_MANIFEST_KEY: path})
    return path


def test_N1_cli_display_name_from_declared_table(mini_db_built):
    species = ["Alphagenus_one", "Alphagenus_two", "Alphagenus_three",
               "Betagenus_one", "Betagenus_two"]
    _declare_names(mini_db_built, species)
    proc, rows, _ = _identify_mini(mini_db_built)
    assert proc.returncode == 0, proc.stderr
    assert io_fasta.NO_REPORTING_NAMES_WARNING not in proc.stderr
    assert any(r["Primary_Level"] == "species" for r in rows)
    for r in rows:
        if r["Primary_Level"] == "species":
            assert r["Display_Name"] == f"DISPLAY {r['Primary_ID']}"
        elif r["Primary_ID"] not in ("", "ERROR", "Unknown", "None"):
            assert r["Display_Name"] == r["Primary_ID"].replace("_", " ")


def test_N1_declared_but_missing_table_fails_closed(mini_db_built):
    path = _declare_names(mini_db_built, ["Alphagenus_one"])
    os.remove(path)
    proc, _, _ = _identify_mini(mini_db_built)
    assert proc.returncode != 0
    assert "reporting_names" in (proc.stdout + proc.stderr)


def test_N1_no_table_plain_name_and_one_run_level_warning(mini_db_built):
    proc, rows, out_dir = _identify_mini(mini_db_built)
    assert proc.returncode == 0, proc.stderr
    assert proc.stderr.count(io_fasta.NO_REPORTING_NAMES_WARNING) == 1
    log = (out_dir / "mini_query_run.log").read_text(encoding="utf-8")
    assert log.count(io_fasta.NO_REPORTING_NAMES_WARNING) == 1
    for r in rows:
        assert io_fasta.NO_REPORTING_NAMES_WARNING not in " ".join(r.values())
        if r["Primary_Level"] == "species":
            assert r["Display_Name"] == r["Primary_ID"].replace("_", " ")


# ═══════════════════════════════════════════════════════════════════════════
# S1 — single_reference species (characterization; expected GREEN on HEAD)
# ═══════════════════════════════════════════════════════════════════════════
def test_S1_single_record_species_is_single_reference_in_resolvability():
    ev = (_two_species_genus("Pairgenus", [0.0, 0.002, 0.004], 0.3)
          + [_ev("lonely_0", "Pairgenus_lonely", "Pairgenus", None, 0.3)])
    thr = cnn.fit_hierarchy(ev, {})
    pair_min = {("Pairgenus_a", "Pairgenus_b"): 0.3,
                ("Pairgenus_a", "Pairgenus_lonely"): 0.3,
                ("Pairgenus_b", "Pairgenus_lonely"): 0.3}
    res = cnn.resolvability(ev, {}, thr, pair_min)
    assert res["Pairgenus_lonely"]["single_reference"] is True
    assert res["Pairgenus_a"]["single_reference"] is False


def test_S1_species_call_on_single_reference_carries_rec():
    thr = _hybrid_thr_with_species_radius(0.02)
    thr[f"species:{_ALPHA}"] = {"state": "resolvable", "single_reference": True}
    out = EV._decide_hybrid_fine([_hit(_ALPHA, 0.001)], thr, _G,
                                 {"confidence_score": 90.0}, {"confidence_score": 0.0}, {})
    assert out["level"] == "species"
    assert "SINGLE_REFERENCE" in out["recs"]
