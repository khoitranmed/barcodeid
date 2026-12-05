"""Guards B1.2 (roadmap 2.2): `candidates` on genus/unknown calls only.

run_query already computes `results` (every retrieved species, sorted by
d_min) to make its species/complex/genus decision, then discarded it once a
level was chosen. This surfaces the top few instead, but only when the call
did not reach species or complex -- a candidates list on a clean species hit
would just be noise on the common path.

Distinct from `ambiguous_candidates` (a genuine K2P tie inside the barcoding
gap at species level, see test_complex_reporting_note.py): both can be
present on the same response, neither one replaces the other.
"""
from __future__ import annotations

from golden_cases import CASES, build_case_queries


def _case(name: str):
    return next(c for c in CASES if c["name"] == name)


def test_unknown_call_gets_ordered_candidates(
        engine, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> None:
    case = _case("synthetic_ood")
    qid, qseq = build_case_queries(ref_db, case)
    out = engine.run_query(qid, qseq, kmer_index, ref_db, metadata, thresholds,
                           reporting_rows, top_k=case["top_k"], reps=3)
    assert out["primary_level"] == "unknown"
    cands = out.get("candidates")
    assert cands, "expected a non-empty candidates list on an unknown call"
    assert len(cands) <= 5
    d_mins = [c["d_min"] for c in cands]
    assert d_mins == sorted(d_mins), "candidates must be ordered by d_min ascending"
    for c in cands:
        assert set(c.keys()) == {"species", "d_min", "genus", "is_type", "accession"}
        assert isinstance(c["species"], str) and c["species"]
        assert isinstance(c["genus"], str) and c["genus"]
        assert isinstance(c["is_type"], bool)


def test_genus_call_gets_candidates_too(
        engine, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> None:
    # T1: under the hybrid rule the costiformis self-hit is a species_group (its
    # four tied congeners are named, not hidden behind the genus), so the genus
    # path is reached by the 3 %-mutated Trichophyton case instead.
    case = _case("trichophyton_benhamiae_mut_3pct_genus")
    qid, qseq = build_case_queries(ref_db, case)
    out = engine.run_query(qid, qseq, kmer_index, ref_db, metadata, thresholds,
                           reporting_rows, top_k=case["top_k"], reps=3)
    assert out["primary_level"] == "genus"
    assert out.get("candidates")


def test_species_call_has_no_candidates_field(
        engine, kmer_index, ref_db, metadata, thresholds, reporting_rows) -> None:
    """A clean species/complex call must not carry the field at all (kept
    None, not an empty list, and not populated) -- no noise on the happy path."""
    case = _case("aspergillus_type_balanced")
    qid, qseq = build_case_queries(ref_db, case)
    out = engine.run_query(qid, qseq, kmer_index, ref_db, metadata, thresholds,
                           reporting_rows, top_k=case["top_k"], reps=3)
    assert out["primary_level"] == "species"
    assert out.get("candidates") is None


def test_ambiguous_candidates_unaffected_by_new_field(engine) -> None:
    """The pre-existing species-level tie mechanism (ambiguous_candidates)
    must be untouched -- B1.2 is a separate, additive field."""

    def _result(species, genus, complex_name, d_min):
        return {"species_key": species, "genus": genus, "complex_name": complex_name,
                "d_min": d_min, "d_list": [d_min], "n_reps": 1,
                "best_sid": f"{species}|ref", "complex_reporting_note": None}

    thresholds = {"default": {"tau_intraspecies": 0.015, "tau_interspecies": 0.026,
                              "tau_species_low": 0.015, "tau_species_high": 0.026}}
    results = [
        _result("Testus_alpha", "Testus", None, 0.010),
        _result("Testus_beta", "Testus", None, 0.011),  # delta=0.001 < gap(0.011)
    ]
    out = engine._evaluate_species_level(results, thresholds, "Testus")
    assert "CRYPTIC" in out["reason"]
    names = {c["species"] for c in out.get("ambiguous_candidates", [])}
    assert names == {"Testus_alpha", "Testus_beta"}
    # This unit-level helper doesn't set `candidates` (that's run_query's
    # job, not _evaluate_species_level's) -- confirms the two are unrelated
    # code paths, not one overwriting the other.
    assert "candidates" not in out
