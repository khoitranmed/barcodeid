"""Covers the once-per-query strand probe in run_query.

The probe fixes a query's strand from a single alignment against the best
retrieved reference, then reuses that verdict for every other reference — the
work halves because the verdict is the same each time.

The failure mode is severe and quiet: a wrong verdict aligns the whole query on
the wrong strand, and every K2P for it comes back saturated, which reads as
"nothing in the reference set is close" rather than as an error. Hence the
margin gate, and hence these tests.
"""
from __future__ import annotations

import math

import pytest

# NR165186/NR130661 (C. metapsilosis/orthopsilosis) were the shipped 288-record
# demo DB's type strains; the Phase 0.1 rebuild (3090-record release DB) does
# not carry either species (a real, documented DB gap — see
# decision D15), so `find_ref` on those
# accessions now fails. Swapped for two distinct, real type strains that ARE
# in the shipped DB — the probe only needs two unrelated real ITS sequences,
# not this specific species pair.
_ACC_A = "NR_111041.1"   # Aspergillus_flavus (T)
_ACC_B = "NR_111355.1"   # Saccharomyces_kudriavzevii (T)


def test_probe_detects_forward_strand(engine, find_ref) -> None:
    _h, seq = find_ref(_ACC_A)
    assert engine.probe_orientation(seq, seq) is False


def test_probe_detects_reverse_strand(engine, find_ref) -> None:
    _h, seq = find_ref(_ACC_A)
    assert engine.probe_orientation(engine.rc(seq), seq) is True


def test_probe_abstains_on_an_unrelated_sequence(engine, find_ref) -> None:
    """Both strands are noise for a random query, so the winner is arbitrary.
    The probe must say "I don't know" (None) and let the caller test both."""
    import random
    rng = random.Random(20260715)
    noise = "".join(rng.choice("ACGT") for _ in range(520))
    _h, seq = find_ref(_ACC_A)
    assert engine.probe_orientation(noise, seq) is None


def test_probe_margin_separates_real_queries_from_noise(engine, find_ref) -> None:
    """The gate's premise: real and noise margins live in different populations.

    Measured on the shipped set — real ~0.95-0.97, noise ~0.22. If these ever
    overlap, ORIENTATION_PROBE_MIN_MARGIN is no longer a safe discriminator.
    """
    import random
    _h, seq = find_ref(_ACC_A)

    def margin(q: str, r: str) -> float:
        s1, _, _ = engine.align_semiglobal_banded(q, r)
        s2, _, _ = engine.align_semiglobal_banded(q, engine.rc(r))
        win, lose = max(s1, s2), min(s1, s2)
        return (win - lose) / abs(win) if win > 0 else 0.0

    rng = random.Random(20260715)
    noise = "".join(rng.choice("ACGT") for _ in range(520))
    real_margin = margin(seq, seq)
    noise_margin = margin(noise, seq)
    gate = engine.ORIENTATION_PROBE_MIN_MARGIN
    assert noise_margin < gate < real_margin, (
        f"probe gate {gate} no longer separates noise ({noise_margin:.2f}) from "
        f"real ({real_margin:.2f})")


def test_explicit_orientation_matches_probing_both_strands(engine, find_ref) -> None:
    """Passing a known orientation must return exactly what the both-strand
    search would have returned — that equality is the whole basis of the
    shortcut."""
    _h, target = find_ref(_ACC_A)
    _h2, other = find_ref(_ACC_B)

    for query in (target, engine.rc(target)):
        both = engine.best_oriented_alignment(query, other)
        forced = engine.best_oriented_alignment(query, other, orientation=both[3])
        assert forced[0] == both[0], "score differs"
        assert forced[1] == both[1] and forced[2] == both[2], "alignment differs"
        assert engine.k2p_from_pairwise(*forced[1:3]) == pytest.approx(
            engine.k2p_from_pairwise(*both[1:3]), abs=1e-9)


def test_orientation_none_preserves_original_behaviour(engine, find_ref) -> None:
    """The default must stay the both-strand search, so any caller that has not
    opted in is untouched."""
    _h, a = find_ref(_ACC_A)
    _h2, b = find_ref(_ACC_B)
    explicit = engine.best_oriented_alignment(a, b, orientation=None)
    default = engine.best_oriented_alignment(a, b)
    assert explicit == default


def test_wrong_strand_would_destroy_the_distance(engine, find_ref) -> None:
    """Shows what the margin gate is protecting against: forcing the wrong strand
    turns a 0.0 self-distance into a saturated one."""
    _h, seq = find_ref(_ACC_A)
    _s, xa, yb, _r = engine.best_oriented_alignment(seq, seq, orientation=True)
    d_wrong = engine.k2p_from_pairwise(xa, yb)
    _s2, xa2, yb2, _r2 = engine.best_oriented_alignment(seq, seq, orientation=False)
    assert engine.k2p_from_pairwise(xa2, yb2) == pytest.approx(0.0, abs=1e-9)
    assert math.isnan(d_wrong) or d_wrong > 0.3, (
        "aligning the wrong strand still produced a plausible distance; this "
        "test can no longer detect a strand mistake")


def test_probe_makes_run_query_measurably_cheaper(
    engine, kmer_index, ref_db, metadata, thresholds, reporting_rows, find_ref
) -> None:
    """The point of the change. Counts alignments instead of timing, so the
    assertion does not flake on a loaded machine."""
    calls = {"n": 0}
    original = engine.align_semiglobal_banded

    def counting(*a, **kw):
        calls["n"] += 1
        return original(*a, **kw)

    _h, qseq = find_ref(_ACC_A)
    engine.align_semiglobal_banded = counting
    try:
        calls["n"] = 0
        engine.run_query("q", qseq, kmer_index, ref_db, metadata, thresholds,
                         reporting_rows, top_k=50, reps=3)
        with_probe = calls["n"]

        saved = engine.ORIENTATION_PROBE_MIN_MARGIN
        engine.ORIENTATION_PROBE_MIN_MARGIN = 2.0   # gate never passes -> old path
        calls["n"] = 0
        engine.run_query("q", qseq, kmer_index, ref_db, metadata, thresholds,
                         reporting_rows, top_k=50, reps=3)
        without_probe = calls["n"]
        engine.ORIENTATION_PROBE_MIN_MARGIN = saved
    finally:
        engine.align_semiglobal_banded = original

    assert with_probe < without_probe * 0.6, (
        f"probe saved little: {with_probe} vs {without_probe} alignments")
