"""Guards the rc9 hybrid decision rule (rc9 protocol §2).

Two things must hold at once:

* with `ITS_DECISION_RULE=rc6` the engine is *exactly* rc6 -- `test_golden_rc6.py`
  pins that against `golden_calls_rc6.json`, the pre-rc9 golden file kept
  byte-identical; with the variable unset (the default since v1.0-rc9, T1) or
  `hybrid`, the hybrid rule runs and `test_run_query_golden.py` pins its calls;
* under the hybrid rule, steps 1-3b (rc8 fine tiers: species / complex /
  species_group) and steps 4-5 (rc6 genus tier + abstain gate) must each be
  reachable, or the rule is only half-implemented and nothing would say so.

The step cases drive `_decide_hybrid_fine` / `_rc6_genus_tier` directly with
synthetic candidate lists named after the real DB species they stand for
(A. amstelodami / pseudoglaucus in `Aspergillus_glaucus_cpx`; A. microperforatus
with no complex; T. marneffei with a complex_reporting_note next to the
T. pinophilus complex). Routing hand-built scenarios through `run_query` would pin
the retrieval stack too, so a retrieval change would fail this file for a reason
that has nothing to do with the decision rule. The real-sequence check is the
default golden file (`golden_calls.json`, hybrid on the shipped nn thresholds).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from golden_cases import REPO_ROOT
from barcodeid.config import decision_rule
from barcodeid.evaluate import (
    DECISION_RULE_HYBRID, DECISION_RULE_RC6, LEVEL_SPECIES_GROUP, SPECIES_GROUP_LABEL,
    SPECIES_GROUP_MAX_NAMED, STATE_UNRESOLVABLE_IN_COMPLEX,
    STATE_UNRESOLVABLE_UNCURATED, _decide_hybrid_fine, _decision_rule_is_hybrid,
    _rc6_genus_tier, _sanitize_tau_out, _species_group_name,
)

_ASP = "Aspergillus"
_AMST = "Aspergillus_amstelodami"
_PSEUDO = "Aspergillus_pseudoglaucus"
_MICRO = "Aspergillus_microperforatus"
_GLAUCUS_CPX = "Aspergillus_glaucus_cpx"
_TAL = "Talaromyces"
_MARN = "Talaromyces_marneffei"
_PINO = "Talaromyces_pinophilus"
_PINO_CPX = "Talaromyces_pinophilus_cpx"
_MARN_NOTE = "ITS does not separate T. marneffei from the species of the Talaromyces pinophilus complex"
_PINO_NOTE = "Yilmaz et al. 2014, Studies in Mycology 78"

#: Radii chosen so each step is reached by distance alone, far from any boundary:
#: the tests pin the branch taken, not floating-point luck.
_TAU_LOW = 0.005
_TAU_HIGH = 0.020
_TAU_CX = 0.050
_TAU_GENUS = 0.100


def _thr(genus=_ASP, cx=_GLAUCUS_CPX, species_states=None):
    thr = {
        "default": {"tau_species_low": _TAU_LOW, "tau_species_high": _TAU_HIGH,
                    "tau_complex": _TAU_CX, "tau_out_reject": _TAU_GENUS,
                    "tau_ood_reject": _TAU_GENUS, "conf_genus_high": 75.0,
                    "conf_genus_low": 60.0},
        f"genus:{genus}": {"tau_species_low": _TAU_LOW, "tau_species_high": _TAU_HIGH,
                           "tau_out_reject": _TAU_GENUS, "tau_ood_reject": _TAU_GENUS},
        f"complex:{cx}": {"tau_complex": _TAU_CX},
        "method": {"name": "nn"},
    }
    for sp, block in (species_states or {}).items():
        thr[f"species:{sp}"] = block
    return thr


def _hit(species, d, complex_name=None, genus=_ASP, note=None, sid=None):
    return {"species_key": species, "d_min": d, "genus": genus,
            "complex_name": complex_name, "complex_reporting_note": note,
            "best_sid": sid or f"{species}|{d}"}


_EMPTY = {"confidence_score": 0.0}


def _fine(results, thr, pivot=_ASP, ref_db=None):
    return _decide_hybrid_fine(results, thr, pivot, {"confidence_score": 88.0},
                               {"confidence_score": 77.0}, ref_db or {})


# ── the flag ────────────────────────────────────────────────────────────────
def test_flag_defaults_to_hybrid_rc6_by_name_and_rejects_anything_else(monkeypatch):
    """T1 (v1.0-rc9): unset / "" / "hybrid" (any case, padded) -> hybrid; "rc6" ->
    the pre-rc9 cascade; any other value exits naming the variable, like every
    other env knob, instead of silently picking a rule."""
    monkeypatch.delenv("ITS_DECISION_RULE", raising=False)
    assert decision_rule() == DECISION_RULE_HYBRID
    assert _decision_rule_is_hybrid() is True
    for value in ("", "  ", DECISION_RULE_HYBRID, DECISION_RULE_HYBRID.upper(), " Hybrid "):
        monkeypatch.setenv("ITS_DECISION_RULE", value)
        assert _decision_rule_is_hybrid() is True, f"{value!r} must select hybrid"
    for value in (DECISION_RULE_RC6, "RC6", " rc6 "):
        monkeypatch.setenv("ITS_DECISION_RULE", value)
        assert decision_rule() == DECISION_RULE_RC6
        assert _decision_rule_is_hybrid() is False, f"{value!r} must select rc6"
    for value in ("acm", "HYBRID_NOT_QUITE", "rc8", "0", "off"):
        monkeypatch.setenv("ITS_DECISION_RULE", value)
        with pytest.raises(SystemExit, match="ITS_DECISION_RULE"):
            decision_rule()
        with pytest.raises(SystemExit):
            _decision_rule_is_hybrid()


def test_thresholds_file_follows_the_rule(monkeypatch, tmp_path):
    """resolve_ref_files: hybrid -> <ref>_thresholds.json (nn); rc6 ->
    <ref>_thresholds_quantile.json, with the manifest key that hashes each."""
    from barcodeid.io_fasta import resolve_ref_files
    ref = str(tmp_path / "ref.fasta")
    monkeypatch.delenv("ITS_DECISION_RULE", raising=False)
    files = resolve_ref_files(ref)
    assert files["thresholds"] == str(tmp_path / "ref_thresholds.json")
    assert files["thresholds_manifest_key"] == "thresholds"
    monkeypatch.setenv("ITS_DECISION_RULE", DECISION_RULE_RC6)
    files = resolve_ref_files(ref)
    assert files["thresholds"] == str(tmp_path / "ref_thresholds_quantile.json")
    assert files["thresholds_manifest_key"] == "thresholds_quantile"
    # The shipped database carries both files, so either rule can run on it.
    assert (REPO_ROOT / "data" / "ref_thresholds.json").exists()
    assert (REPO_ROOT / "data" / "ref_thresholds_quantile.json").exists()


# ── step 2: species ─────────────────────────────────────────────────────────
def test_species_when_radius_holds_one_resolvable_species():
    thr = _thr(species_states={_AMST: {"state": "resolvable"}})
    results = [_hit(_AMST, 0.001, _GLAUCUS_CPX), _hit(_PSEUDO, 0.30, _GLAUCUS_CPX)]
    out = _fine(results, thr)
    assert (out["level"], out["name"], out["reason"]) == ("species", _AMST, "HYBRID_SPECIES_INTRA")
    assert out["conf"] == 88.0
    out = _fine([_hit(_AMST, 0.012, _GLAUCUS_CPX)], thr)
    assert out["reason"] == "HYBRID_SPECIES_INTER"


def test_species_without_a_species_block_or_undetermined_is_still_callable():
    """rc6 thresholds files carry no species:<s> block; single-record species with
    no congener are `undetermined`. Both call to species, as under rc8 step 2."""
    assert _fine([_hit(_AMST, 0.001)], _thr())["level"] == "species"
    out = _fine([_hit(_AMST, 0.001)],
                _thr(species_states={_AMST: {"state": "undetermined", "single_reference": True}}))
    assert out["level"] == "species"
    assert {"SINGLE_REFERENCE", "NO_CONGENER_IN_DB"} <= set(out["recs"])


# ── step 3: the curated complex wins (P0 Q3) ────────────────────────────────
def test_complex_wins_when_every_close_match_shares_the_curated_complex():
    """A. amstelodami / A. pseudoglaucus (K2P 0.0107) both in Aspergillus_glaucus_cpx
    => 'A. glaucus complex', not a group name."""
    thr = _thr(species_states={_AMST: {"state": STATE_UNRESOLVABLE_IN_COMPLEX,
                                       "nearest_confusable": _PSEUDO}})
    results = [_hit(_AMST, 0.004, _GLAUCUS_CPX), _hit(_PSEUDO, 0.0107, _GLAUCUS_CPX),
               _hit(_MICRO, 0.25)]
    out = _fine(results, thr)
    assert (out["level"], out["name"], out["reason"]) == ("complex", _GLAUCUS_CPX, "HYBRID_COMPLEX")
    assert out["conf"] == 77.0


def test_complex_when_only_s_is_retrieved_but_s_is_unresolvable_in_its_complex():
    thr = _thr(species_states={_AMST: {"state": STATE_UNRESOLVABLE_IN_COMPLEX,
                                       "nearest_confusable": _PSEUDO}})
    out = _fine([_hit(_AMST, 0.004, _GLAUCUS_CPX)], thr)
    assert (out["level"], out["name"]) == ("complex", _GLAUCUS_CPX)


# ── step 3b: ITS species group ──────────────────────────────────────────────
def test_species_group_of_two_when_one_member_has_no_complex():
    """A. amstelodami (glaucus_cpx) / A. microperforatus (no complex, K2P 0.0172):
    no curated complex covers both => 'Aspergillus amstelodami/microperforatus'."""
    thr = _thr(species_states={_AMST: {"state": STATE_UNRESOLVABLE_UNCURATED,
                                       "nearest_confusable": _MICRO}})
    results = [_hit(_AMST, 0.003, _GLAUCUS_CPX, note="nomenclature: amstelodami"),
               _hit(_MICRO, 0.0172, None, note="insufficient section-level source")]
    out = _fine(results, thr)
    assert out["level"] == LEVEL_SPECIES_GROUP
    assert out["name"] == "Aspergillus amstelodami/microperforatus"
    assert out["reason"] == "HYBRID_SPECIES_GROUP"
    sg = out["species_group"]
    assert sg["members"] == [_AMST, _MICRO]
    assert sg["label"] == SPECIES_GROUP_LABEL
    assert sg["note"] == "nomenclature: amstelodami; insufficient section-level source"
    assert any(SPECIES_GROUP_LABEL in r for r in out["recs"])


def test_species_group_uses_the_recorded_partner_when_only_s_was_retrieved():
    thr = _thr(species_states={_AMST: {"state": STATE_UNRESOLVABLE_UNCURATED,
                                       "nearest_confusable": _MICRO}})
    out = _fine([_hit(_AMST, 0.003, _GLAUCUS_CPX)], thr)
    assert out["level"] == LEVEL_SPECIES_GROUP
    assert out["species_group"]["members"] == [_AMST, _MICRO]
    assert out["species_group"]["min_k2p_members"] is None   # partner record not aligned


def test_species_group_note_merges_member_notes_without_duplicates():
    """T. marneffei (no complex, clinical note) next to T. pinophilus complex members:
    the group note carries marneffei's note and each distinct member note once."""
    thr = _thr(genus=_TAL, cx=_PINO_CPX,
               species_states={_MARN: {"state": STATE_UNRESOLVABLE_UNCURATED,
                                       "nearest_confusable": _PINO}})
    results = [_hit(_MARN, 0.002, None, genus=_TAL, note=_MARN_NOTE),
               _hit(_PINO, 0.006, _PINO_CPX, genus=_TAL, note=_PINO_NOTE),
               _hit("Talaromyces_ruber", 0.009, _PINO_CPX, genus=_TAL, note=_PINO_NOTE)]
    out = _fine(results, thr, pivot=_TAL)
    assert out["level"] == LEVEL_SPECIES_GROUP
    assert out["name"] == "Talaromyces marneffei/pinophilus/ruber"
    assert out["species_group"]["note"] == f"{_MARN_NOTE}; {_PINO_NOTE}"
    assert out["species_group"]["members"] == [_MARN, _PINO, "Talaromyces_ruber"]


def test_species_group_of_more_than_three_is_named_by_count():
    thr = _thr(genus=_TAL, cx=_PINO_CPX)
    results = [_hit(_MARN, 0.002, None, genus=_TAL)] + [
        _hit(f"Talaromyces_{e}", 0.004 + i * 0.001, _PINO_CPX, genus=_TAL)
        for i, e in enumerate(("pinophilus", "ruber", "funiculosus", "cnidii"))]
    out = _fine(results, thr, pivot=_TAL)
    assert out["level"] == LEVEL_SPECIES_GROUP
    assert out["name"] == "Talaromyces (ITS group, n=5)"
    assert len(out["species_group"]["members"]) == 5 > SPECIES_GROUP_MAX_NAMED


def test_min_k2p_members_is_computed_from_the_matched_records():
    """Two identical member records => min K2P 0; the figure is real, not a placeholder."""
    seq = "ACGT" * 60
    ref_db = {"A1": seq, "B1": seq}
    thr = _thr()
    results = [_hit(_AMST, 0.001, _GLAUCUS_CPX, sid="A1"), _hit(_MICRO, 0.002, None, sid="B1")]
    out = _fine(results, thr, ref_db=ref_db)
    assert out["level"] == LEVEL_SPECIES_GROUP
    assert out["species_group"]["min_k2p_members"] == pytest.approx(0.0)


# ── naming (P0 Q2) ──────────────────────────────────────────────────────────
def test_group_name_is_alphabetical_and_capped_at_three_epithets():
    assert _species_group_name([_MICRO, _AMST]) == "Aspergillus amstelodami/microperforatus"
    assert _species_group_name(["Aspergillus_c", "Aspergillus_a", "Aspergillus_b"]) == "Aspergillus a/b/c"
    assert _species_group_name([f"Aspergillus_{e}" for e in "dcba"]) == "Aspergillus (ITS group, n=4)"
    # Members in two genera: no genus is factored out, so the name cannot imply one.
    assert _species_group_name(["Debaryomyces_hansenii", "Schwanniomyces_etchellsii"]) == \
        "Debaryomyces hansenii/Schwanniomyces etchellsii"


# ── steps 4-5: the rc6 genus tier, unchanged ────────────────────────────────
def test_falls_through_to_rc6_genus_tier_when_nothing_is_inside_the_species_radius():
    thr = _thr()
    assert _fine([_hit(_AMST, 0.060), _hit(_PSEUDO, 0.070)], thr) is None
    dt = {"conf_genus_high": 75.0, "conf_genus_low": 60.0}
    level, name, conf, reason, recs = _rc6_genus_tier(
        {"status": "confirmed", "confidence_score": 90.0, "identified": _ASP}, dt)
    assert (level, name, conf, reason) == ("genus", _ASP, 90.0, "OOD_GENUS_HIGH_CONFIDENCE")
    assert recs == ["Out-of-distribution", "Consider: LSU D1/D2, BenA, IGS, TEF1a"]
    level, name, conf, reason, recs = _rc6_genus_tier(
        {"status": "probable", "confidence_score": 65.0, "identified": _ASP}, dt)
    assert (level, reason) == ("genus", "OOD_GENUS_LOW_CONFIDENCE")
    level, name, conf, reason, recs = _rc6_genus_tier(
        {"status": "uncertain", "confidence_score": 50.0, "identified": _ASP}, dt)
    assert (level, name, conf, reason) == ("unknown", None, 0.0, "ALL_LEVELS_FAILED")
    assert recs == ["No reliable identification at any level", "BLAST/Check quality sequence"]


# ── env knobs are not read under hybrid + nn ───────────────────────────────
def test_sanitize_tau_out_is_a_no_op_for_nn_thresholds_under_hybrid(monkeypatch):
    monkeypatch.setenv("ITS_DECISION_RULE", DECISION_RULE_HYBRID)
    monkeypatch.setenv("ITS_TAU_OUT_FLOOR", "0.09")   # would raise 0.03 -> 0.09 under rc6
    thr = {"default": {"tau_out_reject": 0.08}, "method": {"name": "nn"},
           "genus:X": {"tau_species_high": 0.01, "tau_out_reject": 0.03}}
    assert _sanitize_tau_out(json.loads(json.dumps(thr))) == thr
    # rc6 file (no method block): the floor still applies, exactly as before.
    rc6 = {"default": {"tau_out_reject": 0.08},
           "genus:X": {"tau_species_high": 0.01, "tau_out_reject": 0.03}}
    assert _sanitize_tau_out(json.loads(json.dumps(rc6)))["genus:X"]["tau_out_reject"] == 0.09


# ── identify --thresholds ───────────────────────────────────────────────────
def test_identify_thresholds_flag_defaults_to_the_resolved_file_and_can_be_overridden(tmp_path):
    """No flag => the manifest-chain file (`ref_thresholds.json`, the nn file the
    default hybrid rule reads; golden pins the calls). With the flag, only the
    thresholds path changes and the run says it is not verified."""
    from barcodeid.cli import DEFAULT_THRESHOLDS_PATH
    assert DEFAULT_THRESHOLDS_PATH is None
    ref = REPO_ROOT / "data" / "ref.fasta"
    canonical = REPO_ROOT / "data" / "ref_thresholds.json"
    alt = tmp_path / "alt_thresholds.json"
    alt.write_bytes(canonical.read_bytes())
    query = tmp_path / "q.fasta"
    header, seq = next((h, s) for h, s in _read_fasta(ref) if "NR_103671.2" in h)  # T. marneffei T
    query.write_text(f">q1\n{seq}\n", encoding="utf-8")
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)

    def run(extra):
        proc = subprocess.run(
            [sys.executable, "-m", "barcodeid.cli", "identify", str(query), "--ref", str(ref),
             "--output-dir", str(tmp_path / "out")] + extra,
            cwd=str(REPO_ROOT), capture_output=True, text=True, env=env)
        assert proc.returncode == 0, proc.stderr + proc.stdout
        return proc.stdout, (tmp_path / "out" / "q_result.csv").read_text(encoding="utf-8-sig")

    out_default, csv_default = run([])
    assert f"Thresholds : {canonical}" in out_default or "ref_thresholds.json" in out_default
    assert "--thresholds override" not in out_default
    out_alt, csv_alt = run(["--thresholds", str(alt)])
    assert str(alt) in out_alt and "--thresholds override" in out_alt
    assert csv_alt == csv_default   # same content => same calls
    assert "Rule       : hybrid" in out_default
    assert "WARNING" not in out_default   # manifest present and verified

    # ITS_DECISION_RULE=rc6: the quantile file, verified through its own manifest
    # entry (thresholds_quantile), and the pre-rc9 call (no HYBRID_ reason).
    env["ITS_DECISION_RULE"] = DECISION_RULE_RC6
    out_rc6, csv_rc6 = run([])
    assert "ref_thresholds_quantile.json" in out_rc6 and "Rule       : rc6" in out_rc6
    assert "WARNING" not in out_rc6
    assert "HYBRID_" in csv_default and "HYBRID_" not in csv_rc6


def _read_fasta(path):
    header, chunks = None, []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line[1:], []
        else:
            chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


# ── T3: a database without nn thresholds runs the rc6 cascade, and says so ──
def test_quantile_only_database_falls_back_to_rc6_and_warns(tmp_path):
    """A user-built / older database whose <ref>_thresholds.json was written by
    `--method quantile` (no `method: nn` block, no species:<s>.state) must not
    be pushed through the hybrid fine tiers: under the DEFAULT rule the engine
    takes the rc6 cascade for that database, prefixes primary_reason with
    RC6_FALLBACK_ and appends the warning. The shipped nn database is untouched
    (golden), and an explicit ITS_DECISION_RULE=rc6 is a choice, not a fallback
    (no prefix)."""
    import shutil
    from barcodeid.evaluate import RC6_FALLBACK_PREFIX, RC6_FALLBACK_WARNING
    fixtures = REPO_ROOT / "tests" / "fixtures"
    for fn in ("mini_ref.fasta", "mini_ref_reporting_map.csv", "mini_query.fasta"):
        shutil.copy(fixtures / fn, tmp_path / fn)
    env = dict(os.environ)
    env.pop("ITS_DECISION_RULE", None)

    def cli(args, extra_env=None):
        e = dict(env); e.update(extra_env or {})
        e["PYTHONPATH"] = str(REPO_ROOT) + os.pathsep + e.get("PYTHONPATH", "")
        proc = subprocess.run([sys.executable, "-m", "barcodeid.cli"] + args, cwd=str(tmp_path),
                              capture_output=True, text=True, env=e)
        assert proc.returncode == 0, proc.stderr + proc.stdout
        return proc.stdout

    cli(["build-index", "mini_ref.fasta", "-k", "9"])
    cli(["calibrate", "mini_ref.fasta", "--method", "quantile"])
    # An older layout / pre-T2 database: the quantile file sits under the nn name.
    shutil.copy(tmp_path / "mini_ref_thresholds_quantile.json", tmp_path / "mini_ref_thresholds.json")
    assert "method" not in json.loads((tmp_path / "mini_ref_thresholds.json").read_text(encoding="utf-8"))

    out = cli(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta", "--output-dir", "res",
               "--jsonl", "--no-verify"])
    assert "Rule       : hybrid" in out
    rows = [json.loads(l) for l in (tmp_path / "res" / "mini_query_result.jsonl").read_text(encoding="utf-8").splitlines()]
    ok = [r for r in rows if r.get("status") == "success"]
    assert ok
    for r in ok:
        assert r["primary_reason"].startswith(RC6_FALLBACK_PREFIX), r["primary_reason"]
        assert not r["primary_reason"].startswith(RC6_FALLBACK_PREFIX + "HYBRID_")
        assert RC6_FALLBACK_WARNING in r["warnings"]
        assert r["primary_level"] != LEVEL_SPECIES_GROUP
    csv_text = (tmp_path / "res" / "mini_query_result.csv").read_text(encoding="utf-8-sig")
    assert RC6_FALLBACK_PREFIX in csv_text

    # Same database, rule chosen by name: identical calls, no fallback marker.
    out6 = cli(["identify", "mini_query.fasta", "--ref", "mini_ref.fasta", "--output-dir", "res6",
                "--jsonl", "--no-verify"], {"ITS_DECISION_RULE": "rc6"})
    assert "Rule       : rc6" in out6
    rows6 = [json.loads(l) for l in (tmp_path / "res6" / "mini_query_result.jsonl").read_text(encoding="utf-8").splitlines()]
    for r, r6 in zip(ok, [x for x in rows6 if x.get("status") == "success"]):
        assert r["primary_reason"] == RC6_FALLBACK_PREFIX + r6["primary_reason"]
        assert (r["primary_level"], r["primary_name"]) == (r6["primary_level"], r6["primary_name"])
        assert RC6_FALLBACK_WARNING not in r6["warnings"]
