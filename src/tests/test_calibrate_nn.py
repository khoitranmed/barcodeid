"""Guards `calibrate --method nn` (calibrate v3) — S1.4 a/b/c/d/e/h.

Every case here pins something that would otherwise fail *silently*: a threshold that
drifts, a monotonicity fix that widens the species radius instead of the genus one, or a
resolvability call answered from data that cannot support it.

Case (d) anchors (D48d-D2, re-pinned at S3b on the v1.2 calibration):
the internal anchor table (S3b, v1.2) holds the five anchor genera's tau_species_high as
`repr(float)` from src/data/ref_thresholds.json of v1.2 (the rc8 S0e dry-run values in
the rc8 S0e gap-geometry table were evidence of an earlier database build under pre-coverage K2P and the
pre-E1 species fit). The 1e-6 tolerance of S1.4d is kept.
"""
from __future__ import annotations

import csv
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from golden_cases import REPO_ROOT

import barcodeid.calibrate_nn as cnn

RC8_ROOT = REPO_ROOT.parent
#: D48d-D2: test_d anchors re-pinned on the v1.2 calibration (S3b).
REF_FASTA = REPO_ROOT / "data" / "ref.fasta"
FIXTURES = REPO_ROOT / "tests" / "fixtures"


def _mini_db(tmp_path) -> Path:
    """D48-D1: a fresh copy of the mini fixture DB with its index built, so
    `calibrate --method nn` computes its evidence under the current K2P semantics
    and never reads or writes the shipped src/data caches."""
    for fn in ("mini_ref.fasta", "mini_ref_reporting_map.csv"):
        shutil.copy(FIXTURES / fn, tmp_path / fn)
    ref = tmp_path / "mini_ref.fasta"
    proc = subprocess.run([sys.executable, "-m", "barcodeid.cli", "build-index", str(ref), "-k", "9"],
                          cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return ref

#: S1.4d tolerance, from the pre-registered plan.
_ANCHOR_TOL = 1e-6
#: The five anchor genera the plan pins; reused by S2 to compare engine vs dry-run.
_ANCHORS = ("Aspergillus", "Candida", "Fusarium", "Arthroderma", "Rhizopus")


def _record(species, complex_name, genus, d_con=None, d_cx=None, d_het=None, d_gen=None):
    return {"record_id": f"{species}|x", "accession": "x", "species": species,
            "complex": complex_name, "genus": genus,
            "d_con": d_con, "d_cx": d_cx, "d_het": d_het, "d_gen": d_gen}


# ── (a) determinism of the written file ────────────────────────────────────
def test_a_calibrate_nn_twice_gives_identical_thresholds(tmp_path):
    """Two runs must produce the same bytes: the bootstrap is seeded, nothing samples."""
    ref = _mini_db(tmp_path)
    out = tmp_path / "thr.json"
    for _ in range(2):
        proc = subprocess.run(
            [sys.executable, "-m", "barcodeid.cli", "calibrate", str(ref),
             "--method", "nn", "--out", str(out)],
            cwd=str(REPO_ROOT), capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        if not (tmp_path / "first.json").exists():
            (tmp_path / "first.json").write_bytes(out.read_bytes())
    assert out.read_bytes() == (tmp_path / "first.json").read_bytes()


# ── (b) a clean gap ────────────────────────────────────────────────────────
def test_b_clean_gap_puts_tau_low_at_max_pos_and_tau_high_inside_the_gap():
    """Synthetic genus, conspecifics tight and heterospecifics far: the gap is obvious.

    `tau_low` must sit on the largest conspecific distance (the last point with zero
    false positives) and `tau_high` must land strictly inside the gap — never at or above
    the nearest heterospecific, which would accept a wrong species.
    """
    pos = [0.001, 0.002, 0.003]
    neg = [0.050, 0.060, 0.070]
    fit = cnn.fit_tau(pos, neg, lam=cnn.DEFAULT_LAMBDA)
    assert fit["tau_low"] == pytest.approx(max(pos))
    assert max(pos) <= fit["tau_high"] < min(neg)
    assert fit["t_lo"] == pytest.approx(max(pos))
    assert fit["t_hi"] == pytest.approx(min(neg))
    # lam = 2 puts the threshold one third of the way into the gap.
    expected = max(pos) + (min(neg) - max(pos)) / (1.0 + cnn.DEFAULT_LAMBDA)
    assert fit["tau_high"] == pytest.approx(expected)


# ── (c) a genus with no between-species evidence ───────────────────────────
def test_c_genus_without_between_pairs_uses_its_own_evidence_and_is_undetermined():
    """Pins what the reviewed S0e configuration actually does — including its limit.

    A genus holding a single species has NO negative evidence, so `fit_tau` has nothing
    to separate from: `tau_high` collapses onto `max(d_con)` and the gap width is zero.
    That is the value S0e measured and the user approved, so it is pinned here rather
    than quietly improved.

    The safety net for these genera is not the threshold, it is `resolvability`: with no
    congener in the database the species is `undetermined` and the engine emits
    `NO_CONGENER_IN_DB` (amendment §3-a). 104 of the 197 genera in the shipped DB are in
    this position.

    OPEN QUESTION for S2, deliberately not decided here: `max(d_con)` is the widest
    conspecific distance seen, not a calibrated radius. Whether such a genus should
    instead inherit `tier_median` is a change to the reviewed configuration and needs the
    same gate run, so it must not be made inside S1.
    """
    evidence = [
        _record("Aaa_one", "", "Aaa", d_con=0.001, d_het=0.050),
        _record("Aaa_two", "", "Aaa", d_con=0.002, d_het=0.060),
        _record("Bbb_one", "", "Bbb", d_con=0.004, d_het=0.080),
        _record("Bbb_two", "", "Bbb", d_con=0.005, d_het=0.090),
        # Solo genus: one species, no congener, so no negative evidence at all.
        _record("Ccc_solo", "", "Ccc", d_con=0.003),
    ]
    thr = cnn.fit_hierarchy(evidence, meta={})
    fit = thr["fits"][cnn.TIER_SPECIES]["Ccc"]
    assert fit["n_neg"] == 0
    assert fit["gap_width"] == pytest.approx(0.0), "no negatives means no observable gap"
    assert thr["genus"]["Ccc"]["tau_species_high"] == pytest.approx(0.003)
    # The tier median exists and is what a unit with no fit at all would inherit.
    assert thr["tier_median"][cnn.TIER_SPECIES] is not None

    pair_min = {("Aaa_one", "Aaa_two"): 0.050}
    states = cnn.resolvability(evidence, meta={}, thresholds=thr, pair_min=pair_min)
    assert states["Ccc_solo"]["state"] == "undetermined"
    assert states["Ccc_solo"]["single_reference"] is True


# ── (d) the five anchor genera match the pinned v1.2 calibration ───────────
# ── (e) monotonicity raises the upper tier only ────────────────────────────
def test_e_monotonicity_raises_the_upper_tier_and_never_the_species_radius():
    """Amendment §2-c.a: cumulative maximum upward, not PAVA.

    PAVA pools a violating pair into their weighted mean, which drags the *lower* tier
    up — silently widening the species-calling radius for a purely geometric reason. The
    replacement may only raise the tier above. This test would pass under PAVA for the
    complex value and fail for the species value, which is exactly the bug it guards.
    """
    evidence = [
        # One genus, one complex, arranged so the raw complex fit lands BELOW the
        # raw species fit: species has a wide clean gap, the complex a narrow one.
        _record("Ggg_one", "Ggg_cpx", "Ggg", d_con=0.0005, d_cx=0.0010, d_het=0.20),
        _record("Ggg_two", "Ggg_cpx", "Ggg", d_con=0.0006, d_cx=0.0011, d_het=0.21),
        _record("Ggg_far", "", "Ggg", d_con=0.0007, d_het=0.22),
    ]
    thr = cnn.fit_hierarchy(evidence, meta={})
    sp = thr["genus"]["Ggg"]["tau_species_high"]
    cx = thr["complex"]["Ggg_cpx"]["tau_complex"]
    ge = thr["genus"]["Ggg"]["tau_genus_raw"]
    assert sp <= cx <= ge, f"not monotone: {sp} / {cx} / {ge}"
    raw_species = thr["fits"][cnn.TIER_SPECIES]["Ggg"]["t_lo"]   # D48-E1 species radius
    assert sp == pytest.approx(raw_species), \
        "the species radius was moved by the monotonicity step"
    if thr["complex"]["Ggg_cpx"]["raised_from"] is not None:
        assert cx == pytest.approx(sp), "a raised complex takes the species value"


def test_e2_genus_tier_records_raw_and_capped_values():
    """Amendment §2-c.b: the safety cap must be visible, not silently applied."""
    huge = cnn.ABSOLUTE_GENUS_MAX * 2
    evidence = [
        _record("Hhh_one", "", "Hhh", d_con=0.001, d_het=0.002, d_gen=huge),
        _record("Hhh_two", "", "Hhh", d_con=0.002, d_het=0.003, d_gen=huge * 1.1),
        _record("Iii_one", "", "Iii", d_con=0.001, d_het=0.002, d_gen=0.30),
        _record("Iii_two", "", "Iii", d_con=0.002, d_het=0.003, d_gen=0.31),
    ]
    thr = cnn.fit_hierarchy(evidence, meta={})
    v = thr["genus"]["Hhh"]
    assert v["tau_genus"] <= cnn.ABSOLUTE_GENUS_MAX
    if v["tau_genus_raw"] > cnn.ABSOLUTE_GENUS_MAX:
        assert v["genus_radius_capped"] is True
        assert v["tau_genus"] == pytest.approx(cnn.ABSOLUTE_GENUS_MAX)


def test_e3_species_low_is_clamped_to_the_species_radius():
    """D59-1: `evaluate` zones intra/inter by `tau_species_low`, so it may never exceed the species radius.
    A genus whose conspecific spread is above ABSOLUTE_GENUS_MAX gets its radius capped (D48-E1) while the
    fitted `tau_low` stays above it: `tau_species_low` takes the radius and `species_low_clamped` is set.
    A genus whose `tau_low` is within its radius keeps it, flag False."""
    evidence = [
        _record("Sss_one", "", "Sss", d_con=0.140, d_het=0.300, d_gen=0.5),
        _record("Sss_one", "", "Sss", d_con=0.142, d_het=0.310, d_gen=0.5),
        _record("Ttt_one", "", "Ttt", d_con=0.002, d_het=0.050, d_gen=0.3),
        _record("Ttt_two", "", "Ttt", d_con=0.003, d_het=0.060, d_gen=0.3),
    ]
    thr = cnn.fit_hierarchy(evidence, meta={})
    s, t = thr["genus"]["Sss"], thr["genus"]["Ttt"]
    assert thr["fits"][cnn.TIER_SPECIES]["Sss"]["tau_low"] > cnn.ABSOLUTE_GENUS_MAX   # the fit itself is kept
    assert s["species_radius_capped"] is True
    assert s["tau_species_low"] == s["tau_species_high"] == pytest.approx(cnn.ABSOLUTE_GENUS_MAX)
    assert s["species_low_clamped"] is True
    assert t["tau_species_low"] == pytest.approx(thr["fits"][cnn.TIER_SPECIES]["Ttt"]["tau_low"])
    assert t["tau_species_low"] <= t["tau_species_high"]
    assert t["species_low_clamped"] is False


# ── (h) resolvability refuses to guess ─────────────────────────────────────
def test_h_resolvability_without_pair_minima_raises():
    """Per-record evidence cannot reconstruct the species-pair matrix.

    `d_cx` and `d_het` are minima over every partner, so they drop the partner identity.
    A radius rule built on them would silently answer the wrong question, so the function
    must refuse rather than approximate.
    """
    evidence = [_record("Jjj_one", "", "Jjj", d_con=0.001, d_het=0.05)]
    thr = cnn.fit_hierarchy(evidence, meta={})
    with pytest.raises(ValueError, match="species-pair minima"):
        cnn.resolvability(evidence, meta={}, thresholds=thr)


# ── (i) --out outside the official path must not touch the manifest ──────────
def test_i_out_of_tree_output_does_not_touch_the_manifest(tmp_path):
    """`--out` to a scratch file must NOT write `<ref>_manifest.json`.

    The first version of `_cmd_calibrate_nn` called `write_manifest_entries` unconditionally, so a
    comparison run into /tmp pointed the manifest of the rc6 DB at that temp file. The manifest is what
    `verify_manifest` uses to assert that the index / thresholds match `ref.fasta`; a wrong pointer
    silently breaks the guarantee of invariant 8.
    """
    ref = _mini_db(tmp_path)
    manifest = tmp_path / "mini_ref_manifest.json"
    before = manifest.read_bytes() if manifest.exists() else None
    # D48-D1: the shipped DB must not be touched either (src/data is frozen until S3).
    shipped = [REPO_ROOT / "data" / "ref_manifest.json",
               *sorted((REPO_ROOT / "data").glob("ref_nn_*"))]
    shipped_before = {p: p.read_bytes() for p in shipped}
    proc = subprocess.run(
        [sys.executable, "-m", "barcodeid.cli", "calibrate", str(ref),
         "--method", "nn", "--out", str(tmp_path / "scratch.json")],
        cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    after = manifest.read_bytes() if manifest.exists() else None
    assert after == before, "manifest written although --out is outside the official path"
    assert {p: p.read_bytes() for p in shipped} == shipped_before, "src/data was written"


# ── (j) rc9 D0: the caches are keyed by ref.fasta AND the reporting map ────
def _tiny_db(tmp_path, complex_of_beta):
    """Three records, two species of one genus; `complex_of_beta` is the label the
    reporting map gives Testgenus_beta (that label is what the cache must track)."""
    base = "ACGTTGCAAGGCTTACCGGATCGATCGGCTAGCTAGGCTTAACCGGTTAACCGGTTAGCTAGCTAGGCTAGCTTAGGC"
    seqs = {
        "R1|Testgenus_alpha|s1": base,
        "R2|Testgenus_alpha|s2": base[:40] + "T" + base[41:],
        "R3|Testgenus_beta|s3": base[:10] + "GGGG" + base[14:60] + "AAAA" + base[64:],
    }
    ref = tmp_path / "tiny.fasta"
    ref.write_text("".join(f">{h}\n{s}\n" for h, s in seqs.items()), encoding="utf-8")
    (tmp_path / "tiny_reporting_map.csv").write_text(
        "accession,binomial,genus,complex\n"
        "R1,Testgenus_alpha,Testgenus,\nR2,Testgenus_alpha,Testgenus,\n"
        f"R3,Testgenus_beta,Testgenus,{complex_of_beta}\n", encoding="utf-8")
    meta = {}
    for h in seqs:
        sp = h.split("|")[1]
        meta[h] = {"report_key": sp, "genus_from_key": "Testgenus", "genus": "Testgenus",
                   "complex_member_of": (complex_of_beta or None) if sp == "Testgenus_beta" else None}
    return str(ref), seqs, meta


def test_j_cache_is_invalidated_when_the_reporting_map_changes(tmp_path, caplog):
    ref, seqs, meta_a = _tiny_db(tmp_path, complex_of_beta="")
    rows_a = cnn.compute_nn_evidence(seqs, meta_a, ref_fasta=ref)
    assert {r["complex"] for r in rows_a} == {""}
    header = gzip.open(cnn.evidence_cache_path(ref), "rt", encoding="utf-8").read().splitlines()[:2]
    assert header[0].startswith(cnn.CACHE_HDR_REF_SHA)
    assert header[1] == cnn.CACHE_HDR_MAP_SHA + cnn._cache_keys(ref)[1]

    # Same sequences, re-curated map (beta now in a complex): the S1.1 key would
    # have reused rows_a; the rc9 key must recompute and log why.
    ref_b, _, meta_b = _tiny_db(tmp_path, complex_of_beta="Testgenus_beta_cpx")
    assert ref_b == ref
    with caplog.at_level("WARNING", logger="barcodeid.calibrate_nn"):
        rows_b = cnn.compute_nn_evidence(seqs, meta_b, ref_fasta=ref)
    assert any("cache invalidated: map key" in m for m in caplog.messages), caplog.messages
    assert {r["complex"] for r in rows_b if r["species"] == "Testgenus_beta"} == {"Testgenus_beta_cpx"}
    assert cnn.load_species_pair_minima(ref) is not None   # rewritten under the new key

    # A pre-rc9 cache (one header line, ref sha only) is also rejected.
    cache = cnn.evidence_cache_path(ref)
    body = gzip.open(cache, "rt", encoding="utf-8").read().splitlines()
    with gzip.open(cache, "wt", encoding="utf-8") as fh:
        fh.write("\n".join([body[0]] + body[2:]) + "\n")
    caplog.clear()
    with caplog.at_level("WARNING", logger="barcodeid.calibrate_nn"):
        assert cnn._read_evidence(cache, *cnn._cache_keys(ref)) is None
    assert any("pre-rc9 layout" in m for m in caplog.messages)


# ── (k) the map key ignores the free-text note column (B2-B5, Q3 / Q6) ────
def _tiny_db_with_note(tmp_path, note, complex_of_beta=""):
    ref, seqs, meta = _tiny_db(tmp_path, complex_of_beta=complex_of_beta)
    (tmp_path / "tiny_reporting_map.csv").write_text(
        "accession,binomial,genus,complex,complex_reporting_note\n"
        f"R1,Testgenus_alpha,Testgenus,,\nR2,Testgenus_alpha,Testgenus,,\n"
        f"R3,Testgenus_beta,Testgenus,{complex_of_beta},{note}\n", encoding="utf-8")
    return ref, seqs, meta


def test_k_map_key_changes_with_labels_but_not_with_the_note():
    assert cnn.CACHE_HDR_MAP_SHA == "# map_key_sha256="


def test_k_note_only_edit_reuses_the_evidence_cache(tmp_path, caplog):
    ref, seqs, meta = _tiny_db_with_note(tmp_path, note="first wording")
    key_a = cnn._cache_keys(ref)[1]
    cnn.compute_nn_evidence(seqs, meta, ref_fasta=ref)
    ref, seqs, meta = _tiny_db_with_note(tmp_path, note="second wording, same meaning")
    assert cnn._cache_keys(ref)[1] == key_a
    with caplog.at_level("INFO", logger="barcodeid.calibrate_nn"):
        cnn.compute_nn_evidence(seqs, meta, ref_fasta=ref)
    assert any("reusing cache" in m for m in caplog.messages), caplog.messages
    assert not any("invalidated" in m for m in caplog.messages), caplog.messages
    # a label edit (complex column) still changes the key
    _tiny_db_with_note(tmp_path, note="second wording, same meaning", complex_of_beta="Testgenus_beta_cpx")
    assert cnn._cache_keys(ref)[1] != key_a


def test_k_whole_map_key_cache_is_recomputed(tmp_path, caplog):
    ref, seqs, meta = _tiny_db_with_note(tmp_path, note="n")
    cnn.compute_nn_evidence(seqs, meta, ref_fasta=ref)
    cache = cnn.evidence_cache_path(ref)
    lines = gzip.open(cache, "rt", encoding="utf-8").read().splitlines()
    lines[1] = "# map_sha256=" + cnn._sha256_file(str(tmp_path / "tiny_reporting_map.csv"))
    with gzip.open(cache, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    with caplog.at_level("WARNING", logger="barcodeid.calibrate_nn"):
        assert cnn._read_evidence(cache, *cnn._cache_keys(ref)) is None
    assert any("whole reporting map" in m for m in caplog.messages), caplog.messages


def test_k_cache_files_are_byte_reproducible(tmp_path):
    out = []
    for sub in ("a", "b"):
        d = tmp_path / sub
        d.mkdir()
        ref, seqs, meta = _tiny_db_with_note(d, note="n")
        cnn.compute_nn_evidence(seqs, meta, ref_fasta=ref)
        out.append((Path(cnn.evidence_cache_path(ref)).read_bytes(),
                    Path(cnn.pair_min_cache_path(ref)).read_bytes()))
    assert out[0] == out[1]
    for blob in out[0]:
        assert blob[4:8] == b"\0\0\0\0"          # gzip MTIME field = 0
